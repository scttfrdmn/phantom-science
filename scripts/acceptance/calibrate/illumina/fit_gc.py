"""Fit the library GC bias of internal/genomics/illumina (GCBias, #36) to
the fragment-GC tables of `illumina_stats.py gc`.

Run with `python3 -I fit_gc.py fit RESULTS GO_FILE NAME=RUN[+RUN...]:NULL... [ship=NAME,...]`:
RESULTS/sets holds the measured read sets (one subdirectory each, with
fragment_gc.tsv), each NAME is a profile, RUN the sets of the run (or
runs, pooled with equal numbers of pairs) it is fitted to and NULL the set
of reads generated with the profile without GC bias (illumina.gc_bias
none) from the same reference, aligned and measured the same way. Writes
RESULTS/gc_fit.tsv (every profile's fit, and whether it is shipped) and
GO_FILE (the GCBias of the profiles in ship=, all without it; gofmt'd by
the caller).

`python3 -I fit_gc.py classifiers RESULTS HELDOUT_MATRIX PROFILE@RUN=JSON...`
writes RESULTS/classifier_own_run.tsv: the classifier accuracies of each
run_e2e_tests report JSON (PROFILE's reads, generated with the bias,
against RUN) next to the generated_vs_own_run rows of HELDOUT_MATRIX
(illumina_heldout.sh's classifier_matrix.tsv, generated without it).

`python3 -I fit_gc.py reads RESULTS NAME=FASTQ...` writes
RESULTS/read_cpg.tsv: for the reads of each FASTQ (read 1 of a set), the
share of G+C among their bases, the share of their dinucleotides that are
CG and CpG observed/expected (that share over the product of the C and G
shares). The fragment GC bias moves read GC; CpG observed/expected shows
what it leaves of the CpG content of real reads.

`python3 -I fit_gc.py compare RESULTS "RUN..." "HELDOUT..." NAME=RUN[+RUN...]...`
compares the sets: RESULTS/gc_compare.tsv has each set's fragments, mean
and SD of fragment GC and its total variation distance (half the summed
absolute differences of the two GC distributions, by percent) to every
run; RESULTS/gc_spread.tsv, for each profile without the bias
(nobias-NAME) and with it (generated-NAME), the distance to its own runs
(together) and to the runs it was not fitted to (min, median, max), and
the distance between real runs; RESULTS/gc_heldout.tsv, for each run no
profile is fitted to, the distance of the reads generated at its insert
sizes without the bias (matched-RUN-nobias) and with the bias of each
HELDOUT profile (matched-RUN-PROFILE). Two samples of 160,000 fragments of one
distribution are about 0.009 apart (their expected distance for the GC
distribution of these runs).

Model: the relative frequency of a fragment of GC k percent in the
library is the ratio of the run's share of fragments at k to the null's,
rho_k. Its logarithm is smoothed by local-linear regression on k with a
Gaussian kernel, each percent weighted by the inverse of the variance of
its log ratio (1/R_k + 1/G_k, Poisson counts), with the bandwidth chosen
from BANDWIDTHS by leave-one-out cross-validation of that weighted squared
error. Percents with fewer than MIN_COUNT fragments in the run or in the
null are left out of the fit; outside the range of fitted percents the
value at its nearer end is kept. Keep is the smoothed ratio over its
largest value, at least MIN_KEEP (illumina.MinGCKeep).
"""

import math
import os
import statistics
import sys

BANDWIDTHS = (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0)
MIN_COUNT = 20
MIN_KEEP = 0.01
PERCENTS = 101


def read_hist(path):
    h = [0] * PERCENTS
    with open(path, encoding="ascii") as f:
        f.readline()
        for line in f:
            k, v = line.split("\t")
            h[int(k)] = int(v)
    return h


def local_linear(xs, ys, ws, x0, h, skip=None):
    """Weighted local-linear estimate at x0 (Gaussian kernel, bandwidth h),
    leaving out point skip."""
    s0 = s1 = s2 = t0 = t1 = 0.0
    for i, (x, y, w) in enumerate(zip(xs, ys, ws)):
        if i == skip:
            continue
        k = w * math.exp(-0.5 * ((x - x0) / h) ** 2)
        d = x - x0
        s0 += k
        s1 += k * d
        s2 += k * d * d
        t0 += k * y
        t1 += k * d * y
    det = s0 * s2 - s1 * s1
    if s0 <= 0:
        return None
    if abs(det) < 1e-12 * max(s0 * s2, 1e-300):
        return t0 / s0
    return (s2 * t0 - s1 * t1) / det


def fit(real, null):
    R, G = sum(real), sum(null)
    xs, ys, ws = [], [], []
    for k in range(PERCENTS):
        if real[k] >= MIN_COUNT and null[k] >= MIN_COUNT:
            xs.append(k)
            ys.append(math.log((real[k] / R) / (null[k] / G)))
            ws.append(1 / (1 / real[k] + 1 / null[k]))
    if len(xs) < 5:
        raise SystemExit(f"fit_gc.py: only {len(xs)} GC percents with {MIN_COUNT} or more fragments")
    cv = {}
    for h in BANDWIDTHS:
        err = 0.0
        for i, (x, y, w) in enumerate(zip(xs, ys, ws)):
            e = local_linear(xs, ys, ws, x, h, skip=i)
            err += w * (y - e) ** 2
        cv[h] = err / sum(ws)
    h = min(BANDWIDTHS, key=lambda b: cv[b])
    lo, hi = xs[0], xs[-1]
    smooth = [local_linear(xs, ys, ws, min(max(k, lo), hi), h) for k in range(PERCENTS)]
    top = max(smooth)
    keep = [max(MIN_KEEP, math.exp(s - top)) for s in smooth]
    raw = {x: y for x, y in zip(xs, ys)}
    return h, cv, (lo, hi), keep, smooth, raw


def g(x):
    return f"{x:.6g}"


def tvd(a, b):
    A, B = sum(a), sum(b)
    return 0.5 * sum(abs(x / A - y / B) for x, y in zip(a, b))


def moments(h):
    n = sum(h)
    m = sum(k * v for k, v in enumerate(h)) / n
    return n, m, math.sqrt(sum(v * (k - m) ** 2 for k, v in enumerate(h)) / n)


def read_summary(path):
    with open(path, encoding="ascii") as f:
        f.readline()
        return dict(line.rstrip("\n").split("\t", 1) for line in f)


def compare(results, runs, heldout, specs):
    sets = os.path.join(results, "sets")
    hist = {name: read_hist(os.path.join(sets, name, "fragment_gc.tsv"))
            for name in sorted(os.listdir(sets)) if os.path.exists(os.path.join(sets, name, "fragment_gc.tsv"))}
    for r in runs:
        if r not in hist:
            raise SystemExit(f"fit_gc.py: no fragment_gc.tsv for run {r}")
    with open(os.path.join(results, "gc_compare.tsv"), "w", encoding="ascii") as f:
        f.write("set\tfragments\tmean_gc\tsd_gc\t" + "\t".join(f"tvd_{r}" for r in runs) + "\n")
        for name, h in hist.items():
            n, m, sd = moments(h)
            f.write(f"{name}\t{n}\t{g(m)}\t{g(sd)}\t" + "\t".join(g(tvd(h, hist[r])) for r in runs) + "\n")

    def spread(xs):
        xs = sorted(xs)
        if not xs:
            return ["", "", "", 0]
        return [g(xs[0]), g(statistics.median(xs)), g(xs[-1]), len(xs)]

    rows = []
    for spec in specs:
        name, own = spec.split("=", 1)
        own = own.split("+")
        pool = [sum(c) for c in zip(*(hist[r] for r in own))]
        others = [r for r in runs if r not in own]
        for kind in ("nobias", "generated"):
            s = f"{kind}-{name}"
            if s in hist:
                rows.append([name, kind, g(tvd(hist[s], pool))] + spread([tvd(hist[s], hist[r]) for r in others]))
    fitted = {r for spec in specs for r in spec.split("=", 1)[1].split("+")}
    with open(os.path.join(results, "gc_heldout.tsv"), "w", encoding="ascii") as f:
        f.write("run\tfragment_length_mean\tfragment_length_sd\tset\tbias\tmean_gc\tsd_gc\ttvd\n")
        for r in runs:
            if r in fitted:
                continue
            summary = read_summary(os.path.join(sets, r, "gc_summary.tsv"))
            _, m, sd = moments(hist[r])
            f.write(f"{r}\t{summary['mean_length']}\t{summary['sd_length']}\t{r}\treal\t{g(m)}\t{g(sd)}\t\n")
            for bias in ["nobias"] + heldout:
                s = f"matched-{r}-{bias}"
                if s not in hist:
                    continue
                _, m, sd = moments(hist[s])
                f.write(f"{r}\t{summary['mean_length']}\t{summary['sd_length']}\t{s}\t{bias}\t{g(m)}\t{g(sd)}\t{g(tvd(hist[s], hist[r]))}\n")
    real = [tvd(hist[a], hist[b]) for i, a in enumerate(runs) for b in runs[i + 1:]]
    rows.append(["real runs", "real", ""] + spread(real))
    with open(os.path.join(results, "gc_spread.tsv"), "w", encoding="ascii") as f:
        f.write("profile\tset\ttvd_own_runs\ttvd_other_min\ttvd_other_median\ttvd_other_max\tother_runs\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def classifiers(results, before_path, reports):
    """classifier_own_run.tsv: the accuracies of the run_e2e_tests reports
    (PROFILE@RUN=e2e_results.json) against the generated_vs_own_run rows of
    before_path (illumina_heldout.sh's classifier_matrix.tsv)."""
    import json

    before = {}
    with open(before_path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            if r["comparison"] == "generated_vs_own_run":
                before[(r["a"], r["b"], r["read"], r["features"])] = r["accuracy"]
    rows = []
    for spec in reports:
        key, path = spec.split("=", 1)
        prof, run = key.split("@", 1)
        with open(path, encoding="utf-8") as f:
            rep = json.load(f)
        realism = rep["platforms"][0]["realism"]
        sets = [("1", realism.get("real_vs_generated", [])), ("2", realism.get("read2", {}).get("real_vs_generated", [])),
                ("pair", realism.get("pair", {}).get("real_vs_generated", []))]
        for read, results_ in sets:
            for c in results_:
                feat = c["feature_set"]
                b = before.get((prof, run, read, feat), "")
                rows.append([prof, run, read, feat, b, g(c["accuracy"]),
                             g(c["accuracy"] - float(b)) if b else ""])
    with open(os.path.join(results, "classifier_own_run.tsv"), "w", encoding="ascii") as f:
        f.write("profile\trun\tread\tfeatures\taccuracy_without_bias\taccuracy_with_bias\tchange\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def reads(results, specs):
    """read_cpg.tsv: GC and CpG of the reads of each NAME=FASTQ."""
    rows = []
    for spec in specs:
        name, path = spec.split("=", 1)
        n = bases = c = gg = cg = di = 0
        with open(path, "rb") as f:
            for i, line in enumerate(f):
                if i % 4 != 1:
                    continue
                s = line.strip().upper()
                n += 1
                bases += len(s)
                c += s.count(b"C")
                gg += s.count(b"G")
                cg += s.count(b"CG")
                di += len(s) - 1
        fc, fg, fcg = c / bases, gg / bases, cg / di
        rows.append([name, n, g(fc + fg), g(fcg), g(fcg / (fc * fg))])
    with open(os.path.join(results, "read_cpg.tsv"), "w", encoding="ascii") as f:
        f.write("set\treads\tgc\tcpg_per_dinucleotide\tcpg_observed_expected\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def main(argv):
    if len(argv) >= 4 and argv[1] == "reads":
        reads(argv[2], argv[3:])
        return
    if len(argv) >= 5 and argv[1] == "classifiers":
        classifiers(argv[2], argv[3], argv[4:])
        return
    if len(argv) >= 5 and argv[1] == "compare":
        compare(argv[2], argv[3].split(), argv[4].split(), argv[5:])
        return
    if len(argv) < 5 or argv[1] != "fit":
        raise SystemExit(__doc__)
    results, go_file = argv[2], argv[3]
    specs = [a for a in argv[4:] if not a.startswith("ship=")]
    ship = None
    for a in argv[4:]:
        if a.startswith("ship="):
            ship = set(filter(None, a[len("ship="):].split(",")))
    rows, go = [], []
    for spec in specs:
        name, rest = spec.split("=", 1)
        runs, null_dir = rest.split(":", 1)
        runs = runs.split("+")
        real = [0] * PERCENTS
        for r in runs:
            for k, v in enumerate(read_hist(os.path.join(results, "sets", r, "fragment_gc.tsv"))):
                real[k] += v
        null = read_hist(os.path.join(results, "sets", null_dir, "fragment_gc.tsv"))
        h, cv, (lo, hi), keep, smooth, raw = fit(real, null)
        R, G = sum(real), sum(null)
        shipped = ship is None or name in ship
        for k in range(PERCENTS):
            rows.append([name, k, real[k], null[k], g(raw[k]) if k in raw else "", g(smooth[k]), g(keep[k]),
                         "yes" if shipped else "no"])
        mean_keep = sum(n * p for n, p in zip(null, keep)) / G
        cvs = ", ".join(f"{b:g}: {cv[b]:.4g}" for b in BANDWIDTHS)
        print(f"{name}: {R} fragments of {'+'.join(runs)}, {G} of {null_dir}; bandwidth {h:g} "
              f"(CV {cvs}); fitted {lo}-{hi} % GC; keep {min(keep):.3f}-1, mean {mean_keep:.3f}", file=sys.stderr)
        if not shipped:
            continue
        var = "profile" + name.split("-", 1)[1].upper()
        go.append(f"\t// {name}: {'+'.join(runs)} ({R} fragments) over {null_dir} ({G}), bandwidth {h:g} %,\n"
                  f"\t// fitted {lo}-{hi} % GC; a uniform fragment is kept with probability {mean_keep:.3f}.\n"
                  f"\t{var}.GCBias = GCBias{{Keep: []float64{{{', '.join(g(p) for p in keep)}}}}}\n")
    with open(os.path.join(results, "gc_fit.tsv"), "w", encoding="ascii") as f:
        f.write("profile\tgc_percent\treal\tnull\tlog_ratio\tlog_ratio_smoothed\tkeep\tshipped\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    with open(go_file, "w", encoding="ascii") as f:
        f.write("// Code generated by scripts/acceptance/calibrate/illumina/fit_gc.py from\n"
                "// scripts/acceptance/calibrate/illumina/results/gcbias; DO NOT EDIT.\n\n"
                "package illumina\n\n"
                "// The library GC bias of the profiles (#36): each profile's run's\n"
                "// fragment GC over that of reads generated without the bias\n"
                "// (results/gcbias/gc_fit.tsv). Profiles not listed have none.\n"
                "func init() {\n" + "".join(go) + "}\n")


if __name__ == "__main__":
    main(sys.argv)
