#!/usr/bin/env python3
"""Fit each run profile's GC quality effect (#36, illumina.GCQuality).

Real reads that are GC-rich or GC-poor are poorer: more of them fall in the
poorer read classes. The measurement (illumina_stats.py gcquality) takes
each read's true GC from the reference over its span of the fragment of a
proper pair, so that the G calls of failing reads and the adapter of short
inserts do not raise it, and gives, per mate and GC bin, the mean calls
below the top value of the reads without a run of A or T of 8 or more
(gcquality_bins.tsv). The statistic is that curve relative to the bin of GC
0.40 to 0.45: the alignment keeps the real reads' poor artefacts out
(clipped, unmapped reads), which generated reads lack, so the aligned real
reads are better than the generated ones at every GC, and the effect is how
they differ with GC.

The effect weights the homopolymer effect's classes of reads without a run
(HomopolymerEffect.Weight and Mult, results/homopolymer/homopolymer_fit.tsv)
by an exponential tilt in the classes' levels: in GC bin g, W[g][k] ∝
Weight[k] exp(beta[g] L[k]), L[k] the mean calls of class k in the lower
bins (its multipliers times the run-free reads' mean calls,
results/homopolymer/sets/SET/homopolymer_free.tsv), so a GC-rich bin has
more of the poor classes, most of the poorest (the real reads' poor classes
rise most, results/class_reads.tsv). W is then raked so that over the GC
distribution of the reads without a run (gcquality_share.tsv of the reads
generated without the effect) it averages to Weight: reads of human
composition keep the profile's per-cycle fractions; a common change of beta
is the raking's, so beta of the reference bin is 0.

The classes' context factors already make the GC-rich reads of the model a
little better, so the fit is by indirect inference: beta[g] moves by
log(R[g] / M[g]) over a slope of log M in beta, R the run's curve (a
profile of several runs: the mean of their curves, so that one run's
library GC bias does not tilt it) and M that of reads generated without
the effect (fit, from beta 0) or with the current fit (refine). The fit's
slope is the tilt's d log(mean)/d beta (the variance of L over its mean
under W[g]); but generated reads respond 1.5 to 2.5 times as much (the
tilt is convex in beta, and in a pair the mates' joint class weights carry
each mate's tilt to the other), so refine takes the secant of the last two
measurements (the fit's from beta 0 and reads generated without the
effect), bounded to SECANT_BOUNDS times the tilt's slope, where beta moved
by MIN_SECANT or more. A bin with fewer than
MIN_FIT_READS reads in a set takes the beta of the nearest bin with them.

Usage:
  fit_gcquality.py fit RESULTS HP_RESULTS GO_FILE NAME=SET...
  fit_gcquality.py refine RESULTS HP_RESULTS GO_FILE NAME=SET...
  fit_gcquality.py compare RESULTS HELDOUT NAME=SET...
  fit_gcquality.py classifiers RESULTS +RUN+...+ PROFILE@RUN=A.json,B.json...

SET is RUN[+RUN...]; RESULTS/sets/RUN holds the measurement of each run.
fit and refine write RESULTS/gcquality_fit.tsv and GO_FILE (Go source).
compare writes RESULTS/gcquality_compare.tsv: by profile, kind (real, none,
profile, heldout), set, mate and GC bin, the run-free reads and their mean
calls below the top value, also relative to the bin of GC 0.40 to 0.45;
and RESULTS/gcquality_reads_compare.tsv: by set and mate, the mean
quality, the largest difference of the CDF of calls below the top value per
read from the run's (the pooled runs' for a profile of several), and the
correlation of the mates' calls below Q30. classifiers writes
RESULTS/classifier_gcquality.tsv from run_e2e_tests reports without (A)
and with (B) the effect; RUN in +RUN+...+ is a profile's own run.
"""

import json
import math
import os
import sys

# illumina_stats.py GQ_EDGES (illumina.GCQuality.Edges).
EDGES = (0.0, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75)
REF_BIN = 6  # GC 0.40 to 0.45: the bin the compare curves are relative to
RAKE_ITERS = 500
MIN_FIT_READS = 100  # a bin of fewer reads in a set takes the nearest bin's beta
MAX_STEP = 0.5  # bound on beta's change in one step (per call of the class's level)
MIN_SECANT = 0.002  # refine's secant needs beta to have moved this much
SECANT_BOUNDS = (0.5, 4.0)  # the secant's slope over the tilt's
MIN_READS = 200  # a bin of fewer reads is left out of the compare distances


def read_rows(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def g6(x):
    return f"{x + 0.0:.6g}"  # + 0.0: no -0


def runs_of(setname):
    return setname.split("+")


def hp_classes(hp_results, name, setname):
    """Per mate (Weight, Mult, lam): the homopolymer effect's classes of
    reads without a run and those reads' mean calls of each lower bin."""
    w, mult = {1: {}, 2: {}}, {1: {}, 2: {}}
    for r in read_rows(os.path.join(hp_results, "homopolymer_fit.tsv")):
        if r["profile"] == name and r["kind"] == "class":
            m, k = int(r["mate"]), int(r["length"])
            w[m][k] = float(r["value"])
            mult[m][k] = [float(r[c]) for c in r if c.startswith("q") and r[c] not in ("", "-")]
    rows = read_rows(os.path.join(hp_results, "sets", setname, "homopolymer_free.tsv"))
    qs = [c for c in rows[0] if c.startswith("n_q")]
    out = {}
    for m in (1, 2):
        if not w[m]:
            raise SystemExit(f"no homopolymer classes of {name} mate {m} in {hp_results}")
        rr = [r for r in rows if int(r["mate"]) == m]
        tot = sum(int(r["reads"]) for r in rr)
        lam = [sum(int(r[c]) * int(r["reads"]) for r in rr) / tot for c in qs]
        ks = sorted(w[m])
        out[m] = ([w[m][k] for k in ks], [mult[m][k] for k in ks], lam)
    return out


def levels(cls):
    """Per mate, the classes' mean calls in the lower bins."""
    return {m: [sum(x * l for x, l in zip(mk, lam)) for mk in mult] for m, (_, mult, lam) in cls.items()}


def curve_rel(results, setnames):
    """Per mate, the mean over setnames of each set's curve of mean calls
    below the top value of its run-free reads by GC bin, relative to
    REF_BIN; None for a bin with fewer than MIN_FIT_READS reads in a set."""
    out = {}
    for m in (1, 2):
        per = []
        for s in setnames:
            cv = curve(results, s)
            ref = cv[(m, REF_BIN)][1]
            per.append([cv[(m, g)][1] / ref if (m, g) in cv and cv[(m, g)][0] >= MIN_FIT_READS else None
                        for g in range(len(EDGES))])
        out[m] = [None if any(p[g] is None for p in per) else sum(p[g] for p in per) / len(per) for g in range(len(EDGES))]
    return out


def tilt(beta, weight, L, share):
    """The raked class weights of each GC bin for tilts beta."""
    W = []
    for b in beta:
        row = [w * math.exp(b * l) for w, l in zip(weight, L)]
        t = sum(row)
        W.append([x / t for x in row])
    return rake(W, share, weight)


def shares(results, setname):
    """Per mate, the GC distribution of the run-free reads of a set."""
    out = {1: [0.0] * len(EDGES), 2: [0.0] * len(EDGES)}
    for r in read_rows(os.path.join(results, "sets", setname, "gcquality_share.tsv")):
        out[int(r["mate"])][int(r["gc_bin"])] += int(r["reads"])
    for m in out:
        t = sum(out[m])
        out[m] = [x / t for x in out[m]]
    return out


def rake(W, share, weight):
    """W[g] scaled so that sum_g share[g] W[g] = weight and each W[g] sums
    to 1 (iterative proportional fitting of share[g] W[g][k])."""
    G, K = len(W), len(weight)
    T = [[share[g] * W[g][k] for k in range(K)] for g in range(G)]
    for _ in range(RAKE_ITERS):
        for k in range(K):
            c = sum(T[g][k] for g in range(G))
            if c > 0:
                for g in range(G):
                    T[g][k] *= weight[k] / c
        for g in range(G):
            r = sum(T[g])
            if r > 0:
                T[g] = [x * share[g] / r for x in T[g]]
    return [[T[g][k] / share[g] for k in range(K)] if share[g] > 0 else list(weight) for g in range(G)]


FIT_HEAD = ["profile", "set", "mate", "kind", "gc_bin", "gc_from", "class", "value"]


def write_fit(results, fits):
    rows = []
    for (name, setname), fit in fits:
        for m in (1, 2):
            for g, row in enumerate(fit["weight"][m]):
                rows += [[name, setname, m, "weight", g, EDGES[g], k, g6(v)] for k, v in enumerate(row)]
            for kind in ("beta", "at", "real", "model", "share"):
                rows += [[name, setname, m, kind, g, EDGES[g], "-", "-" if v is None else g6(v)]
                         for g, v in enumerate(fit[kind][m])]
            rows += [[name, setname, m, "base", "-", "-", k, g6(v)] for k, v in enumerate(fit["base"][m])]
            rows += [[name, setname, m, "level", "-", "-", k, g6(v)] for k, v in enumerate(fit["level"][m])]
    with open(os.path.join(results, "gcquality_fit.tsv"), "w", encoding="ascii") as f:
        f.write("\t".join(FIT_HEAD) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def read_fit(results):
    """{(profile, set): {kind: {mate: values by GC bin}}} of the kinds beta,
    at and model: the fit's tilts, and those the curve model was measured
    at."""
    out = {}
    for r in read_rows(os.path.join(results, "gcquality_fit.tsv")):
        if r["kind"] in ("beta", "at", "model"):
            d = out.setdefault((r["profile"], r["set"]), {}).setdefault(r["kind"], {1: {}, 2: {}})[int(r["mate"])]
            d[int(r["gc_bin"])] = None if r["value"] == "-" else float(r["value"])
    return {key: {kind: {m: [v[g] for g in sorted(v)] for m, v in d.items()} for kind, d in fit.items()}
            for key, fit in out.items()}


def fit_profile(results, hp_results, name, setname, old=None):
    """The fit of a profile (old None) or its refinement of the fit old."""
    cls = hp_classes(hp_results, name, setname)
    L = levels(cls)
    real = curve_rel(results, runs_of(setname))
    model = curve_rel(results, [f"nobias-{name}" if old is None else f"generated-{name}"])
    share = shares(results, f"nobias-{name}")
    fit = {"weight": {}, "beta": {}, "at": {}, "real": real, "model": model, "share": share, "base": {}, "level": L}
    for m in (1, 2):
        weight = cls[m][0]
        beta = list(old["beta"][m]) if old is not None else [0.0] * len(EDGES)
        fit["at"][m] = list(beta)
        W = tilt(beta, weight, L[m], share[m])
        ok = [real[m][g] is not None and model[m][g] is not None for g in range(len(EDGES))]
        for g in range(len(EDGES)):
            if g == REF_BIN or not ok[g]:
                continue
            mean = sum(w * l for w, l in zip(W[g], L[m]))
            slope = sum(w * (l - mean) ** 2 for w, l in zip(W[g], L[m])) / mean
            if old is not None:
                b0, m0 = old["at"][m][g], old["model"][m][g]
                if m0 is not None and abs(beta[g] - b0) >= MIN_SECANT:
                    sec = (math.log(model[m][g]) - math.log(m0)) / (beta[g] - b0)
                    slope = min(max(sec, SECANT_BOUNDS[0] * slope), SECANT_BOUNDS[1] * slope)
            d = math.log(real[m][g] / model[m][g]) / slope
            beta[g] += max(-MAX_STEP, min(MAX_STEP, d))
        for g in range(len(EDGES)):
            if not ok[g]:
                near = min((h for h in range(len(EDGES)) if ok[h]), key=lambda h: (abs(h - g), h))
                beta[g] = beta[near]
        fit["beta"][m] = beta
        fit["base"][m] = weight
        fit["weight"][m] = tilt(beta, weight, L[m], share[m])
    return fit


def go_source(fits):
    body = []
    for (name, setname), fit in fits:
        var = "profile" + name.split("-", 1)[1].upper()
        body.append(f"\t// {name}: {setname}.")
        for m in (1, 2):
            rows = "".join("\t\t\t{" + ", ".join(g6(x) for x in row) + "}, // GC from " + g6(EDGES[g]) + "\n"
                           for g, row in enumerate(fit["weight"][m]))
            body.append(f"\t{var}.Read{m}.GCQuality = &GCQuality{{\n\t\tEdges: gqEdges,\n"
                        f"\t\tWeight: [][]float64{{\n{rows}\t\t}},\n\t}}")
    return ("// Code generated by scripts/acceptance/calibrate/illumina/fit_gcquality.py from\n"
            "// scripts/acceptance/calibrate/illumina/results/gcquality; DO NOT EDIT.\n\n"
            "package illumina\n\n"
            f"var gqEdges = []float64{{{', '.join(g6(x) for x in EDGES)}}}\n\n"
            "// The GC quality effects of the profiles (#36): the class weights of\n"
            "// reads without a run of A or T by their true GC, fitted to each\n"
            "// profile's run(s) against reads generated without the effect and\n"
            "// refined against reads generated with it, raked to the homopolymer\n"
            "// effect's Weight (results/gcquality/gcquality_fit.tsv). Profiles not\n"
            "// listed have none.\n"
            "func init() {\n" + "\n".join(body) + "\n}\n")


def specs(argv):
    return [tuple(a.split("=", 1)) for a in argv]


def curve(results, setname):
    """{(mate, bin): (reads, mean calls below the top value)} of the
    run-free reads of a set."""
    out = {}
    for r in read_rows(os.path.join(results, "sets", setname, "gcquality_bins.tsv")):
        if r["run"] == "0":
            out[(int(r["mate"]), int(r["gc_bin"]))] = (int(r["reads"]), float(r["mean_below_top"]))
    return out


def summary(results, setname):
    return {r["key"]: r["value"] for r in read_rows(os.path.join(results, "sets", setname, "gcquality_summary.tsv"))}


def lowcounts(results, setnames):
    """Per mate, the CDF of calls below the top value per read over sets."""
    h = {1: {}, 2: {}}
    for s in setnames:
        for r in read_rows(os.path.join(results, "sets", s, "gcquality_lowcounts.tsv")):
            d = h[int(r["mate"])]
            d[int(r["below_top"])] = d.get(int(r["below_top"]), 0) + int(r["reads"])
    out = {}
    for m, d in h.items():
        tot, acc, cdf = sum(d.values()), 0, {}
        for c in range(max(d) + 1):
            acc += d.get(c, 0)
            cdf[c] = acc / tot
        out[m] = cdf
    return out


def cdf_gap(a, b):
    return max(abs(a.get(c, 1.0) - b.get(c, 1.0)) for c in set(a) | set(b))


def compare(results, heldout, sp):
    rows, rrows = [], []
    sets = []
    for name, setname in sp:
        sets += [(name, "real", s) for s in runs_of(setname)]
        sets += [(name, "none", f"nobias-{name}"), (name, "profile", f"generated-{name}")]
    for run in filter(None, heldout.split(",")):
        sets.append(("", "heldout", run))
    for name, kind, setname in sets:
        cv = curve(results, setname)
        for (m, g), (n, v) in sorted(cv.items()):
            ref = cv.get((m, REF_BIN))
            rel = v / ref[1] if ref and ref[1] > 0 else float("nan")
            rows.append([name, kind, setname, m, g, EDGES[g], n, g6(v), g6(rel)])
    real_low = {name: lowcounts(results, runs_of(setname)) for name, setname in sp}
    for name, kind, setname in sets:
        sm = summary(results, setname)
        lc = lowcounts(results, [setname])
        for m in (1, 2):
            rrows.append([name, kind, setname, m, "mean_q", "", sm[f"mean_q_r{m}"]])
            if name:
                rrows.append([name, kind, setname, m, "lowcount_cdf", "", g6(cdf_gap(lc[m], real_low[name][m]))])
        rrows.append([name, kind, setname, "pair", "mate_corr", "Q30_all", sm["mate_corr_below_q30"]])
    for fname, head, body in (
            ("gcquality_compare.tsv", ["profile", "kind", "set", "mate", "gc_bin", "gc_from", "reads", "mean_below_top", "relative"], rows),
            ("gcquality_reads_compare.tsv", ["profile", "kind", "set", "mate", "statistic", "key", "value"], rrows)):
        with open(os.path.join(results, fname), "w", encoding="ascii") as f:
            f.write("\t".join(head) + "\n")
            for r in body:
                f.write("\t".join(str(x) for x in r) + "\n")
    # the distances of the curves, for the log
    for name, setname in sp:
        for kind in ("none", "profile"):
            d = distance(rows, name, runs_of(setname), f"{'nobias' if kind == 'none' else 'generated'}-{name}")
            print(f"{name} {kind}: mean |relative - run's| {d[1]:.3f} (read 1), {d[2]:.3f} (read 2)", file=sys.stderr)


def distance(rows, name, real_sets, model_set):
    """Per mate, the mean over GC bins (each with MIN_READS or more in
    every set) of |model's relative curve − the mean of real_sets'|."""
    rel = {}
    for r in rows:
        if r[2] in real_sets or r[2] == model_set:
            rel[(r[2], r[3], r[4])] = (r[6], float(r[8]))
    out = {}
    for m in (1, 2):
        ds = []
        for g in range(len(EDGES)):
            keys = [(s, m, g) for s in real_sets] + [(model_set, m, g)]
            if all(k in rel and rel[k][0] >= MIN_READS for k in keys):
                real = sum(rel[(s, m, g)][1] for s in real_sets) / len(real_sets)
                ds.append(abs(rel[(model_set, m, g)][1] - real))
        out[m] = sum(ds) / len(ds) if ds else float("nan")
    return out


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


def classifiers(results, own, reports):
    rows = []
    for spec in reports:
        key, paths = spec.split("=", 1)
        prof, run = key.split("@", 1)
        a, b = (accuracies(p) for p in paths.split(","))
        for k in a:
            if k in b:
                rows.append([prof, run, "no" if f"+{run}+" in own else "yes", k[0], k[1], g6(a[k]), g6(b[k]), g6(b[k] - a[k])])
    with open(os.path.join(results, "classifier_gcquality.tsv"), "w", encoding="ascii") as f:
        f.write("profile\trun\theld_out\tread\tfeatures\taccuracy_without\taccuracy_with\tchange\n")
        for r in rows:
            f.write("\t".join(r) + "\n")


def main(argv):
    if len(argv) >= 5 and argv[1] == "compare":
        compare(argv[2], argv[3], specs(argv[4:]))
        return
    if len(argv) >= 5 and argv[1] == "classifiers":
        classifiers(argv[2], argv[3], argv[4:])
        return
    if len(argv) < 6 or argv[1] not in ("fit", "refine"):
        raise SystemExit(__doc__)
    results, hp_results, go_file, sp = argv[2], argv[3], argv[4], specs(argv[5:])
    old = read_fit(results) if argv[1] == "refine" else {}
    fits = [((n, s), fit_profile(results, hp_results, n, s, old.get((n, s)))) for n, s in sp]
    for (n, s), fit in fits:
        for m in (1, 2):
            w = fit["weight"][m]
            print(f"{n} read {m}: beta by GC bin " + " ".join(f"{b:.4f}" for b in fit["beta"][m])
                  + "; poorest class weight " + " ".join(f"{row[-1]:.4f}" for row in w), file=sys.stderr)
    write_fit(results, fits)
    with open(go_file, "w", encoding="ascii") as fh:
        fh.write(go_source(fits))


if __name__ == "__main__":
    main(sys.argv)
