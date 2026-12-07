#!/usr/bin/env python3
"""Sample composition (#48): the default mtDNA copy number, and generated
samples' chrX, chrY and mitochondrial reads against the runs'.

Usage:
  fit_composition.py fit RESULTS SOURCES REFERENCE.fa
  fit_composition.py compare RESULTS SOURCES

fit takes the share of mitochondrial reads (reads with 3 or more of their
25-mers, every 10th, in chrM; illumina_stats.py sources) of the default
profile's three runs (novaseq6000-pooled: DRR276626, DRR394916,
ERR15600747) from SOURCES/sources_compare.tsv, less the share of reads
generated from REFERENCE (no chrM) that match, and gives the copies per
cell c with that share at the runs' sex (all three are male: their chrY
depth is 0.55-0.75 of the autosomes'):

  share = c * M / (c * M + 2 * A + X + Y)

with A, X and Y REFERENCE's A/C/G/T on the autosomes, chrX and chrY, and M
the built-in rCRS's (16,568: it has one N). It writes
RESULTS/composition_fit.tsv.

compare writes RESULTS/composition_compare.tsv: for the runs (from SOURCES)
and the generated sets generated-grch38-none, -female and -male (RESULTS/
sets), per mate the share of mitochondrial reads, and the depth of chrX and
of chrY relative to the autosomes, over the none set's (for the runs: over
SOURCES' generated-grch38, the same reads); and whether the none set has
generated-grch38's reads (its read-source counts, which do not depend on
alignment), and how many of its aligned reads (MAPQ 30 or more) per contig
differ (the read names of #46 change minimap2's choice between equal hits).
"""

import os
import sys

PROFILE_RUNS = ("DRR276626", "DRR394916", "ERR15600747")
RUNS = PROFILE_RUNS + ("DRR260182", "SRR30646135", "ERR12737258")
GENERATED = ("generated-grch38-none", "generated-grch38-female", "generated-grch38-male")
AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
MITO_ACGT = 16568


def read_rows(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def g6(x):
    return f"{x + 0.0:.6g}"


def compare_table(sources):
    out = {}
    for r in read_rows(os.path.join(sources, "sources_compare.tsv")):
        out[(r["set"], r["mate"], r["statistic"])] = float(r["value"])
    return out


def mito(table, name):
    return (table[(name, "1", "mitochondrial")] + table[(name, "2", "mitochondrial")]) / 2


def acgt(path):
    counts, name = {}, None
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                counts[name] = 0
                continue
            u = line.upper()
            counts[name] += u.count(b"A") + u.count(b"C") + u.count(b"G") + u.count(b"T")
    return counts


def fit(results, sources, ref):
    t = compare_table(sources)
    shares = [mito(t, r) for r in PROFILE_RUNS]
    background = mito(t, "generated-grch38")
    share = sum(shares) / len(shares) - background
    c = acgt(ref)
    a = sum(c[k] for k in AUTOSOMES)
    male = 2 * a + c["chrX"] + c["chrY"]
    female = 2 * (a + c["chrX"])
    copies = share / (1 - share) * male / MITO_ACGT
    rows = [("runs", ",".join(PROFILE_RUNS))]
    rows += [(f"mitochondrial_{r}", g6(s)) for r, s in zip(PROFILE_RUNS, shares)]
    rows += [("mitochondrial_generated_none", g6(background)), ("mitochondrial_target", g6(share)),
             ("acgt_autosomes", a), ("acgt_chrX", c["chrX"]), ("acgt_chrY", c["chrY"]), ("acgt_chrM", MITO_ACGT),
             ("nuclear_male", male), ("nuclear_female", female),
             ("mito_copies", g6(copies)), ("mito_copies_rounded", round(copies))]
    os.makedirs(results, exist_ok=True)
    with open(os.path.join(results, "composition_fit.tsv"), "w", encoding="ascii") as f:
        f.write("statistic\tvalue\n")
        for k, v in rows:
            f.write(f"{k}\t{v}\n")
    print(f"mtDNA: share {share:.6f} of reads, {copies:.1f} copies per cell", file=sys.stderr)


def set_rows(results, name):
    d = os.path.join(results, "sets", name)
    reads = {int(r["mate"]): r for r in read_rows(os.path.join(d, "sources_reads.tsv"))}
    chroms = {r["contig"]: int(r["reads"]) for r in read_rows(os.path.join(d, "sources_chroms.tsv"))}
    return reads, chroms


def compare(results, sources):
    t = compare_table(sources)
    rows = []
    for r in RUNS:
        for m in ("1", "2"):
            rows.append([r, "real", m, "mitochondrial", g6(t[(r, m, "mitochondrial")])])
        for k in ("chrX", "chrY"):
            rows.append([r, "real", "both", f"depth_{k}", g6(t[(r, "both", f"depth_{k}")])])
    _, base = set_rows(results, GENERATED[0])
    ab = sum(base.get(k, 0) for k in AUTOSOMES)
    for name in GENERATED:
        reads, chroms = set_rows(results, name)
        for m in (1, 2):
            rows.append([name, "generated", str(m), "mitochondrial",
                         g6(int(reads[m]["mitochondrial"]) / int(reads[m]["reads"]))])
        a = sum(chroms.get(k, 0) for k in AUTOSOMES)
        for k in ("chrX", "chrY"):
            rows.append([name, "generated", "both", f"depth_{k}", g6((chroms.get(k, 0) / a) / (base[k] / ab))])
    # The none set is SOURCES' generated-grch38 again: the same bases (the
    # k-mer counts of sources_reads.tsv, which do not depend on alignment),
    # under the read names of #46, which minimap2 breaks ties between equal
    # hits with, so that a few reads align elsewhere.
    d = os.path.join(results, "sets", GENERATED[0], "sources_reads.tsv")
    p = os.path.join(sources, "sets", "generated-grch38", "sources_reads.tsv")
    with open(d, encoding="ascii") as f, open(p, encoding="ascii") as g:
        rows.append([GENERATED[0], "generated", "both", "reads_as_sources_generated_grch38", int(f.read() == g.read())])
    prior = {r["contig"]: int(r["reads"]) for r in
             read_rows(os.path.join(sources, "sets", "generated-grch38", "sources_chroms.tsv"))}
    moved = sum(abs(base.get(k, 0) - prior.get(k, 0)) for k in set(base) | set(prior))
    rows.append([GENERATED[0], "generated", "both", "aligned_reads_moved_from_sources_generated_grch38", moved])
    with open(os.path.join(results, "composition_compare.tsv"), "w", encoding="ascii") as f:
        f.write("set\tkind\tmate\tstatistic\tvalue\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row) + "\n")
    for row in rows:
        if row[1] == "generated":
            print("\t".join(str(x) for x in row), file=sys.stderr)


def main(argv):
    if len(argv) == 5 and argv[1] == "fit":
        fit(argv[2], argv[3], argv[4])
    elif len(argv) == 4 and argv[1] == "compare":
        compare(argv[2], argv[3])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
