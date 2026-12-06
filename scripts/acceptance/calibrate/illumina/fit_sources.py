#!/usr/bin/env python3
"""Compare where real and generated reads come from (#36 item 5).

The measurement (illumina_stats.py sources) gives, per set, the shares of
satellite (HSat2/HSat3), telomeric and mitochondrial reads, the reads
aligned to each contig and the 4-mer counts of the reads that are not
satellite. Here the real runs are compared with reads generated from two
references, GRCh38's primary chromosomes (generated-grch38) and
T2T-CHM13v2.0 (generated-chm13), both aligned to GRCh38.

Usage:
  fit_sources.py compare RESULTS RUN...
  fit_sources.py classifiers RESULTS RUN=GRCH38.json,CHM13.json...

compare writes RESULTS/sources_compare.tsv: per set and mate, the shares
of satellite, telomeric and mitochondrial reads; the depth of chrX and of
chrY relative to the autosomes, over generated-grch38's (which samples
every contig by its length, so that the contigs' mappability cancels: 1
for X and Y at the autosomes' depth, 0.5 for one copy of two); and the
total variation distance of the 4-mer frequencies of the reads that are
not satellite from each generated set's. And RESULTS/sources_kmers.tsv:
per mate and 4-mer, the frequency in the runs (their mean) and in each
generated set, and log2 of the runs' over each. classifiers writes
RESULTS/classifier_sources.tsv from run_e2e_tests reports of
novaseq6000-pooled generating from each reference.
"""

import json
import math
import os
import sys

GENERATED = ("generated-grch38", "generated-chm13")
AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))


def read_rows(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def g6(x):
    return f"{x + 0.0:.6g}"


def set_dir(results, name):
    return os.path.join(results, "sets", name)


def reads(results, name):
    return {int(r["mate"]): {k: int(v) for k, v in r.items() if k != "mate"}
            for r in read_rows(os.path.join(set_dir(results, name), "sources_reads.tsv"))}


def chroms(results, name):
    return {r["contig"]: int(r["reads"]) for r in read_rows(os.path.join(set_dir(results, name), "sources_chroms.tsv"))}


def kmers(results, name):
    """Per mate, the 4-mer frequencies of the reads that are not satellite."""
    out = {1: {}, 2: {}}
    for r in read_rows(os.path.join(set_dir(results, name), "sources_kmers.tsv")):
        out[int(r["mate"])][r["kmer"]] = int(r["count"])
    for m, c in out.items():
        t = sum(c.values())
        out[m] = {k: v / t for k, v in c.items()}
    return out


def depth(results, name, base):
    """chrX and chrY reads over the autosomes', over base's."""
    c, b = chroms(results, name), chroms(results, base)
    a, ab = sum(c.get(k, 0) for k in AUTOSOMES), sum(b.get(k, 0) for k in AUTOSOMES)
    return {k: (c.get(k, 0) / a) / (b[k] / ab) for k in ("chrX", "chrY")}


def tv(p, q):
    return 0.5 * sum(abs(p[k] - q[k]) for k in p)


def compare(results, runs):
    sets = [(r, "real") for r in runs] + [(g, "generated") for g in GENERATED]
    gen_k = {g: kmers(results, g) for g in GENERATED}
    rows = []
    for name, kind in sets:
        rd, km = reads(results, name), kmers(results, name)
        for m in (1, 2):
            n = rd[m]["reads"]
            for stat in ("satellite", "telomeric", "mitochondrial"):
                rows.append([name, kind, m, stat, g6(rd[m][stat] / n)])
            for g in GENERATED:
                rows.append([name, kind, m, f"kmer_tv_{g.split('-')[1]}", g6(tv(km[m], gen_k[g][m]))])
        for k, v in depth(results, name, GENERATED[0]).items():
            rows.append([name, kind, "both", f"depth_{k}", g6(v)])
    with open(os.path.join(results, "sources_compare.tsv"), "w", encoding="ascii") as f:
        f.write("set\tkind\tmate\tstatistic\tvalue\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    real_k = [kmers(results, r) for r in runs]
    krows = []
    for m in (1, 2):
        for k in sorted(gen_k[GENERATED[0]][m]):
            rm = sum(x[m][k] for x in real_k) / len(real_k)
            krows.append([m, k, g6(rm)] + [g6(gen_k[g][m][k]) for g in GENERATED] +
                         [g6(math.log2(rm / gen_k[g][m][k])) for g in GENERATED])
    with open(os.path.join(results, "sources_kmers.tsv"), "w", encoding="ascii") as f:
        f.write("mate\tkmer\truns\tgrch38\tchm13\tlog2_runs_over_grch38\tlog2_runs_over_chm13\n")
        for r in krows:
            f.write("\t".join(str(x) for x in r) + "\n")
    for name, kind in sets:
        v = {(r[2], r[3]): r[4] for r in rows if r[0] == name}
        print(f"{name}: satellite {v[(1, 'satellite')]}, mitochondrial {v[(1, 'mitochondrial')]}, "
              f"X {v[('both', 'depth_chrX')]}, Y {v[('both', 'depth_chrY')]}, 4-mer TV read 1 "
              f"{v[(1, 'kmer_tv_grch38')]} (GRCh38), {v[(1, 'kmer_tv_chm13')]} (CHM13)", file=sys.stderr)


def accuracies(path):
    """{(read, features): accuracy} of a run_e2e_tests report."""
    with open(path, encoding="utf-8") as f:
        realism = json.load(f)["platforms"][0]["realism"]
    out = {}
    for read, rs in (("1", realism.get("real_vs_generated", [])), ("2", realism.get("read2", {}).get("real_vs_generated", [])),
                     ("pair", realism.get("pair", {}).get("real_vs_generated", []))):
        for c in rs:
            out[(read, c["feature_set"])] = c["accuracy"]
    return out


def classifiers(results, reports):
    rows = []
    for spec in reports:
        run, paths = spec.split("=", 1)
        a, b = (accuracies(p) for p in paths.split(","))
        for k in a:
            if k in b:
                rows.append([run, k[0], k[1], g6(a[k]), g6(b[k]), g6(b[k] - a[k])])
    with open(os.path.join(results, "classifier_sources.tsv"), "w", encoding="ascii") as f:
        f.write("run\tread\tfeatures\taccuracy_grch38\taccuracy_chm13\tchange\n")
        for r in rows:
            f.write("\t".join(r) + "\n")


def main(argv):
    if len(argv) >= 4 and argv[1] == "compare":
        compare(argv[2], argv[3:])
    elif len(argv) >= 4 and argv[1] == "classifiers":
        classifiers(argv[2], argv[3:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
