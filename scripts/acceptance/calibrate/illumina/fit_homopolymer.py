#!/usr/bin/env python3
"""Fit each run profile's homopolymer effect (#36, illumina.HomopolymerEffect).

After a run of A or T the cycles' low calls rise, by an amount that is
nearly the same in every NovaSeq 6000 run measured, so the model adds it to
a cycle's lower-bin probabilities: Add[l][o][b] for run length bin l, offset
bin o and lower bin b. The measurement (illumina_stats.py homopolymer) gives
per cell the low calls and those expected at the same cycles of reads
without a run; their difference per cycle is the addition. Reads generated
without the effect show none (0.87–1.06 of the expected calls), so the first
fit is the run's differences; the refinements correct it by what reads
generated with it show (Add += run − generated, at least 0). Rate, the runs
per read position by length, gives the expected addition by cycle, which
the model takes from the cycle's mean fractions; it is measured in the
reads generated without the effect (RESULTS/sets/nobias-NAME), whose runs
are the reference's, as those of the reads the model is given.

Reads differ in how much they lose after a run, the more so the shorter
the run, so each read draws a strength that multiplies its additions
(Strength[l], STRENGTHS equally likely values of mean 1 per length bin l,
from one draw per read): the conditional means of the STRENGTHS equally
likely parts of a gamma distribution of mean 1 and variance V[l]. V[l] is
first the excess variance of the run's low calls in a window after a run
(homopolymer_dispersion.tsv) over that of reads without a run at the same
cycles and the addition's own (binomial), per squared addition; the
refinements add the run's estimate less the generated reads'. The effect
changes how often a lower bin repeats at the next cycle, so the effect
has its own stickiness (Stick), first that of the channel effects
(results/channels/channel_fit.tsv), refined by the run's repeat rates less
the generated reads' (homopolymer_same.tsv).

The profile's read classes were fitted to all its run's reads, which
include the loss of the reads with runs; with the effect adding it again,
the classes' spread would be counted twice. So reads with the effect take
classes refitted to the run's reads without a run of A or T of 8 or more
(Weight, Mult), by the Poisson-mixture EM of fit_illumina.py started from
the profile's classes and kept in their order, and the mates' joint class
weights (Pairs.HomopolymerJoint) are those of the pairs neither mate of
which has a run, by the EM of illumina_stats.py pairs with those classes,
raked to the new weights (illumina_stats.py homopolymer ... classes,
homopolymer_free_classes.tsv). The pairs with a run would understate the
mates' coupling: the effect adds their loss to each mate on its own. Reads
with a run are poorer as a whole, not only near it, so they take their own
class weights (RunWeight), fitted by the same EM, weights only, to the
calls of their cycles more than 20 before their first run; the joint class
weights of pairs with a run are a mixture (run_joints): with some
probability the mate with a run takes its class apart from its mate's.

Usage:
  fit_homopolymer.py fit RESULTS GO_FILE NAME=SET...
  fit_homopolymer.py refine RESULTS GO_FILE NAME=SET...
  fit_homopolymer.py compare RESULTS HELDOUT NAME=SET...
  fit_homopolymer.py classifiers RESULTS +RUN+...+ PROFILE@RUN=A.json,B.json...

RESULTS/sets/SET holds the measurement of a profile's run(s),
RESULTS/sets/generated-NAME that of reads generated with the current fit,
RESULTS/sets/nobias-NAME that of reads generated without the effect. fit
and refine write RESULTS/homopolymer_fit.tsv and GO_FILE (Go source).
compare writes RESULTS/homopolymer_compare.tsv: each cell's addition per
cycle (and its cycles) in the run, without and with the effect, and in the
never-fitted runs of HELDOUT (RUN,RUN...); and
RESULTS/homopolymer_reads_compare.tsv: by set and mate, the mean quality,
each lower bin's mean |difference| of the per-cycle fractions from the
run's (or, for a never-fitted run, from the pooled runs') and repeat rate,
the largest difference of the CDF of lower-bin calls per read from the
run's, and the strength variance of each length bin. classifiers writes
RESULTS/classifier_homopolymer.tsv from run_e2e_tests reports without (A)
and with (B) the effect; RUN in +RUN+...+ is a profile's own run.
"""

import json
import math
import os
import sys

# illumina.HomopolymerEffect bins; the measurement's labels of each offset bin.
LENGTHS = (8, 10, 12, 14, 16, 20)
LENGTH_LABELS = ("8-9", "10-11", "12-13", "14-15", "16-19", "20+")
OFFSETS = (-20, -5, 0, 1, 2, 3, 6, 11, 21, 41, 81)
OFFSET_LABELS = (("before", "6-20"), ("before", "1-5"), ("in", "-"), ("after", "1"), ("after", "2"),
                 ("after", "3-5"), ("after", "6-10"), ("after", "11-20"), ("after", "21-40"),
                 ("after", "41-80"), ("after", "81+"))
CAP = 40  # illumina_stats.py HPE_CAP
MIN_CYCLES = 100  # a cell with fewer cycles takes the next shorter length bin's addition
STRENGTHS = 32  # equally likely strengths per length bin
MIN_DISP_READS = 200  # a length bin of fewer reads, or a mean addition under MIN_DISP_ADD calls, takes the next longer bin's variance
MIN_DISP_ADD = 0.3
MAX_VAR = 30.0
MAX_STICK = 0.9


def read_rows(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def g6(x):
    return f"{x + 0.0:.6g}"  # + 0.0: no -0


def lower_bins(rows):
    return sorted(int(c[len("obs_q"):]) for c in rows[0] if c.startswith("obs_q"))


def deltas(results, setname):
    """{(mate, l, o): (cycles, [addition per cycle of each lower bin])} of
    the A/T cells of a set, and its lower bins."""
    rows = read_rows(os.path.join(results, "sets", setname, "homopolymer.tsv"))
    qs = lower_bins(rows)
    out = {}
    for r in rows:
        if r["base"] != "AT" or r["length"] not in LENGTH_LABELS or (r["region"], r["offset"]) not in OFFSET_LABELS:
            continue
        n = int(r["cycles"])
        d = [(float(r[f"obs_q{q}"]) - float(r[f"exp_q{q}"])) / n for q in qs]
        out[(int(r["mate"]), LENGTH_LABELS.index(r["length"]), OFFSET_LABELS.index((r["region"], r["offset"])))] = (n, d)
    return out, qs


def run_rates(results, setname):
    """{mate: [AT runs per read position of length 8 .. CAP (CAP: or more)]}."""
    out = {1: [0.0] * (CAP - LENGTHS[0] + 1), 2: [0.0] * (CAP - LENGTHS[0] + 1)}
    for r in read_rows(os.path.join(results, "sets", setname, "homopolymer_runs.tsv")):
        L = int(r["length"])
        if r["base"] == "AT" and L >= LENGTHS[0]:
            out[int(r["mate"])][L - LENGTHS[0]] += int(r["runs"]) / int(r["positions"])
    return out


def strength_vars(results, setname):
    """{mate: [the strength variance of each length bin]}: the excess
    variance of the low calls in the window after a run over that of reads
    without a run and the addition's own, per squared mean addition; a bin
    of too few reads or too small an addition takes the next longer bin's
    (the longest: 0)."""
    rows = read_rows(os.path.join(results, "sets", setname, "homopolymer_dispersion.tsv"))
    out = {}
    for m in (1, 2):
        v = [None] * len(LENGTHS)
        for r in rows:
            if int(r["mate"]) != m or r["length"] not in LENGTH_LABELS:
                continue
            w = int(r["window"])
            a = float(r["mean_k"]) - float(r["free_mean_k"])
            if int(r["reads"]) < MIN_DISP_READS or a < MIN_DISP_ADD:
                continue
            ex = float(r["var_k"]) - float(r["free_var_k"]) - a + a * a / w
            v[LENGTH_LABELS.index(r["length"])] = ex / (a * a * (1 - 1 / w))
        for l in reversed(range(len(LENGTHS))):
            if v[l] is None:
                v[l] = v[l + 1] if l + 1 < len(LENGTHS) else 0.0
        out[m] = v
    return out


def same_rates(results, setname):
    """{mate: {lower bin: the share of its calls followed by the same bin}}."""
    out = {1: {}, 2: {}}
    for r in read_rows(os.path.join(results, "sets", setname, "homopolymer_same.tsv")):
        out[int(r["mate"])][int(r["quality"])] = int(r["same"]) / int(r["from"])
    return out


def channel_stick(results, name, qs):
    """{mate: [the channel effects' stickiness of each lower bin]} of
    profile name (results/channels/channel_fit.tsv)."""
    path = os.path.join(os.path.dirname(os.path.normpath(results)), "channels", "channel_fit.tsv")
    out = {1: [0.0] * len(qs), 2: [0.0] * len(qs)}
    for r in read_rows(path):
        if r["profile"] == name and r["class"].startswith("stick_Q"):
            out[int(r["mate"])][qs.index(int(r["class"][len("stick_Q"):]))] = float(r["value"])
    return out


RAKE_ITERS = 200


def rake(joint, w1, w2):
    """joint raked to the margins w1 (rows) and w2 (columns)."""
    W = [list(r) for r in joint]
    for _ in range(RAKE_ITERS):
        for i in range(len(W)):
            s = sum(W[i])
            W[i] = [v * w1[i] / s for v in W[i]]
        for j in range(len(W[0])):
            s = sum(W[i][j] for i in range(len(W)))
            for i in range(len(W)):
                W[i][j] *= w2[j] / s
    return W


JOINT_RUNS = ("none", "read1", "read2", "both")  # illumina.PairParams.HomopolymerJoint


def refit_classes(results, setname, qs):
    """The read classes of the set's reads without a run, per mate, with
    the class weights of its reads with one, and the joint class weights of
    its pairs without one raked to the mates' weights by which mates have a
    run (homopolymer_free_classes.tsv)."""
    rows = read_rows(os.path.join(results, "sets", setname, "homopolymer_free_classes.tsv"))
    classes = {}
    for m in (1, 2):
        cs = sorted((int(r["class"]), r) for r in rows if r["kind"] == "class" and r["mate"] == str(m))
        rw = sorted((int(r["class"]), float(r["weight"])) for r in rows if r["kind"] == "run_class" and r["mate"] == str(m))
        classes[m] = ([float(r["weight"]) for _, r in cs], [[float(r[f"mult_q{q}"]) for q in qs] for _, r in cs],
                      [w for _, w in rw])
        print(f"read {m}: classes of the reads without a run: weights {' '.join(f'{x:.4f}' for x in classes[m][0])}; "
              f"with one {' '.join(f'{x:.4f}' for x in classes[m][2])}", file=sys.stderr)
    joint = [[0.0] * len(classes[2][0]) for _ in classes[1][0]]
    for r in rows:
        if r["kind"] == "joint":
            joint[int(r["class"])][int(r["class_r2"])] = float(r["weight"])
    return classes, run_joints(rake(joint, classes[1][0], classes[2][0]), classes)


def run_joints(W, classes):
    """The joint class weights by which mates have a run (JOINT_RUNS), from
    those of pairs without one, W: a mate with a run takes, with
    probability beta, its class from a component X of its own, apart from
    its mate's; else its class jointly with its mate's as in W. beta is the
    least that keeps X at 0 or more, (1 - beta) W's margin + beta X being
    the mate's RunWeight: the real reads' loss with a run is the read's,
    not its mate's (the mates of pairs with a run correlate less)."""
    w = {m: classes[m][0] for m in (1, 2)}
    mix = {}
    for m in (1, 2):
        rw = classes[m][2]
        keep = min(r / x for r, x in zip(rw, w[m]) if x > 0)
        beta = 1 - min(1.0, keep)
        X = [(r - (1 - beta) * x) / beta if beta > 0 else r for r, x in zip(rw, w[m])]
        X = [max(0.0, v) for v in X]
        z = sum(X)
        mix[m] = (beta, [v / z for v in X])
        print(f"read {m}: share of reads with a run apart from their mate's class {beta:.4f}", file=sys.stderr)
    K1, K2 = len(w[1]), len(w[2])
    out = []
    for x in range(4):
        b1 = mix[1][0] if x & 1 else 0.0
        b2 = mix[2][0] if x & 2 else 0.0
        X1, X2 = mix[1][1], mix[2][1]
        out.append([[(1 - b1) * (1 - b2) * W[i][j] + b1 * (1 - b2) * X1[i] * w[2][j]
                     + (1 - b1) * b2 * w[1][i] * X2[j] + b1 * b2 * X1[i] * X2[j]
                     for j in range(K2)] for i in range(K1)])
    return out


def gamma_p(a, x):
    """The regularised lower incomplete gamma function P(a, x)."""
    if x <= 0:
        return 0.0
    lg = a * math.log(x) - x - math.lgamma(a)
    if x < a + 1:  # series
        t = s = 1.0 / a
        n = a
        for _ in range(100000):
            n += 1
            t *= x / n
            s += t
            if t < s * 1e-16:
                break
        return min(1.0, s * math.exp(lg))
    # continued fraction (modified Lentz)
    tiny = 1e-300
    b = x + 1 - a
    c = 1 / tiny
    d = 1 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-16:
            break
    return max(0.0, 1.0 - math.exp(lg) * h)


def gamma_q(a, p):
    """The p quantile of the gamma distribution of shape a and scale 1."""
    lo, hi = 0.0, max(1.0, a)
    while gamma_p(a, hi) < p:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if gamma_p(a, mid) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def strengths(var):
    """STRENGTHS equally likely values of mean 1 and variance about var: the
    conditional means of the equally likely parts of the gamma distribution
    of mean 1 and variance var (all 1 for var 0)."""
    if var <= 1e-6:
        return [1.0] * STRENGTHS
    a = 1 / var  # shape; scale var
    edges = [0.0] + [gamma_q(a, i / STRENGTHS) for i in range(1, STRENGTHS)] + [math.inf]
    # E[u; u < x] = P(a + 1, x / scale) for mean 1
    cum = [0.0] + [gamma_p(a + 1, e) for e in edges[1:-1]] + [1.0]
    vals = [(cum[i + 1] - cum[i]) * STRENGTHS for i in range(STRENGTHS)]
    vals = [v if v >= 1e-6 else 0.0 for v in vals]
    mean = sum(vals) / STRENGTHS
    return [float(f"{v / mean:.7g}") for v in vals]


def table(cells, nl, mate):
    """The additions [l][o][b] of mate from cells, at least 0; a cell with
    fewer than MIN_CYCLES cycles takes the shorter length bin's."""
    t = []
    for l in range(len(LENGTHS)):
        row = []
        for o in range(len(OFFSETS)):
            n, d = cells.get((mate, l, o), (0, [0.0] * nl))
            if n < MIN_CYCLES and l > 0:
                d = t[l - 1][o]
            row.append([max(0.0, x) for x in d])
        t.append(row)
    return t


def first_fit(results, name, setname):
    cells, qs = deltas(results, setname)
    rates = run_rates(results, f"nobias-{name}")
    var = strength_vars(results, setname)
    classes, joint = refit_classes(results, setname, qs)
    return {"lower": qs, "add": {m: table(cells, len(qs), m) for m in (1, 2)}, "rate": rates,
            "var": {m: [min(MAX_VAR, max(0.0, v)) for v in var[m]] for m in (1, 2)},
            "stick": channel_stick(results, name, qs), "classes": classes, "joint": joint}


def refine_fit(results, name, setname, fit):
    real, qs = deltas(results, setname)
    gen, _ = deltas(results, f"generated-{name}")
    nl = len(qs)
    for m in (1, 2):
        for l in range(len(LENGTHS)):
            for o in range(len(OFFSETS)):
                nr, dr = real.get((m, l, o), (0, None))
                ng, dg = gen.get((m, l, o), (0, None))
                if nr < MIN_CYCLES or ng < MIN_CYCLES:
                    if l > 0 and nr < MIN_CYCLES:
                        fit["add"][m][l][o] = list(fit["add"][m][l - 1][o])
                    continue
                fit["add"][m][l][o] = [max(0.0, fit["add"][m][l][o][b] + dr[b] - dg[b]) for b in range(nl)]
    vr, vg = strength_vars(results, setname), strength_vars(results, f"generated-{name}")
    sr, sg = same_rates(results, setname), same_rates(results, f"generated-{name}")
    for m in (1, 2):
        fit["var"][m] = [min(MAX_VAR, max(0.0, v + a - b)) for v, a, b in zip(fit["var"][m], vr[m], vg[m])]
        fit["stick"][m] = [min(MAX_STICK, max(0.0, x + sr[m][q] - sg[m][q])) for x, q in zip(fit["stick"][m], qs)]
    return fit


FIT_HEAD = ["profile", "set", "mate", "kind", "length", "region", "offset"]


def write_fit(results, fits):
    qs = fits[0][1]["lower"]
    with open(os.path.join(results, "homopolymer_fit.tsv"), "w", encoding="ascii") as f:
        f.write("\t".join(FIT_HEAD + [f"q{q}" for q in qs] + ["value"]) + "\n")
        for (name, setname), fit in fits:
            for m in (1, 2):
                for l, ll in enumerate(LENGTH_LABELS):
                    for o, (region, off) in enumerate(OFFSET_LABELS):
                        f.write("\t".join([name, setname, str(m), "add", ll, region, off]
                                          + [g6(x) for x in fit["add"][m][l][o]] + [""]) + "\n")
                for i, v in enumerate(fit["rate"][m]):
                    L = LENGTHS[0] + i
                    f.write("\t".join([name, setname, str(m), "rate", f"{L}+" if L == CAP else str(L), "", ""]
                                      + [""] * len(qs) + [g6(v)]) + "\n")
                for l, ll in enumerate(LENGTH_LABELS):
                    f.write("\t".join([name, setname, str(m), "strength_var", ll, "", ""]
                                      + [""] * len(qs) + [g6(fit["var"][m][l])]) + "\n")
                    for i, v in enumerate(strengths(fit["var"][m][l])):
                        f.write("\t".join([name, setname, str(m), "strength", ll, "", str(i)]
                                          + [""] * len(qs) + [repr(v)]) + "\n")
                f.write("\t".join([name, setname, str(m), "stick", "", "", ""]
                                  + [g6(x) for x in fit["stick"][m]] + [""]) + "\n")
                w, mult, rw = fit["classes"][m]
                for k, (wk, mk) in enumerate(zip(w, mult)):
                    f.write("\t".join([name, setname, str(m), "class", str(k), "", ""]
                                      + [g6(x) for x in mk] + [g6(wk)]) + "\n")
                for k, wk in enumerate(rw):
                    f.write("\t".join([name, setname, str(m), "run_class", str(k), "", ""]
                                      + [""] * len(qs) + [g6(wk)]) + "\n")
            for x, joint in enumerate(fit["joint"]):
                for i, row in enumerate(joint):
                    for j, v in enumerate(row):
                        f.write("\t".join([name, setname, "pair", "joint", str(i), JOINT_RUNS[x], str(j)]
                                          + [""] * len(qs) + [g6(v)]) + "\n")


def read_fit(results):
    fits = {}
    for r in read_rows(os.path.join(results, "homopolymer_fit.tsv")):
        key = (r["profile"], r["set"])
        qs = sorted(int(c[1:]) for c in r if c.startswith("q") and c[1:].isdigit())
        fit = fits.setdefault(key, {"lower": qs, "add": {1: None, 2: None}, "rate": {1: [], 2: []},
                                    "var": {1: [0.0] * len(LENGTHS), 2: [0.0] * len(LENGTHS)}, "stick": {1: None, 2: None},
                                    "classes": {1: ([], [], []), 2: ([], [], [])}, "joint": [[] for _ in JOINT_RUNS]})
        if r["kind"] == "joint":
            joint = fit["joint"][JOINT_RUNS.index(r["region"])]
            i, j = int(r["length"]), int(r["offset"])
            while len(joint) <= i:
                joint.append([])
            joint[i].append(float(r["value"]))
            assert len(joint[i]) == j + 1
            continue
        m = int(r["mate"])
        if r["kind"] == "class":
            fit["classes"][m][0].append(float(r["value"]))
            fit["classes"][m][1].append([float(r[f"q{q}"]) for q in qs])
            continue
        if r["kind"] == "run_class":
            fit["classes"][m][2].append(float(r["value"]))
            continue
        if r["kind"] == "rate":
            fit["rate"][m].append(float(r["value"]))
            continue
        if r["kind"] == "strength_var":
            fit["var"][m][LENGTH_LABELS.index(r["length"])] = float(r["value"])
            continue
        if r["kind"] == "stick":
            fit["stick"][m] = [float(r[f"q{q}"]) for q in qs]
            continue
        if r["kind"] == "strength":  # from strength_var
            continue
        if fit["add"][m] is None:
            fit["add"][m] = [[None] * len(OFFSETS) for _ in LENGTHS]
        l, o = LENGTH_LABELS.index(r["length"]), OFFSET_LABELS.index((r["region"], r["offset"]))
        fit["add"][m][l][o] = [float(r[f"q{q}"]) for q in qs]
    return fits


def go_source(fits):
    body = []
    for (name, setname), fit in fits:
        var = "profile" + name.split("-", 1)[1].upper()
        body.append(f"\t// {name}: {setname}.")
        for m in (1, 2):
            rows = ",\n".join("\t\t\t{" + ", ".join("{" + ", ".join(g6(x) for x in v) + "}" for v in row) + "}"
                              for row in fit["add"][m])
            st = ",\n".join("\t\t\t{" + ", ".join(repr(x) for x in strengths(v)) + "}" for v in fit["var"][m])
            body.append(f"\t{var}.Read{m}.Homopolymer = &HomopolymerEffect{{\n"
                        f"\t\tLengths: hpLengths, Offsets: hpOffsets,\n"
                        f"\t\tAdd: [][][]float64{{\n{rows},\n\t\t}},\n"
                        f"\t\tRate: []float64{{{', '.join(g6(v) for v in fit['rate'][m])}}},\n"
                        f"\t\t// gamma strength variances {', '.join(g6(v) for v in fit['var'][m])}\n"
                        f"\t\tStrength: [][]float64{{\n{st},\n\t\t}},\n"
                        f"\t\tStick: []float64{{{', '.join(g6(x) for x in fit['stick'][m])}}},\n"
                        f"\t\tWeight: []float64{{{', '.join(g6(x) for x in fit['classes'][m][0])}}},\n"
                        f"\t\tMult: [][]float64{{{', '.join('{' + ', '.join(g6(x) for x in mk) + '}' for mk in fit['classes'][m][1])}}},\n"
                        f"\t\tRunWeight: []float64{{{', '.join(g6(x) for x in fit['classes'][m][2])}}},\n\t}}")
        body.append(f"\t{var}.Pairs.HomopolymerJoint = [4][][]float64{{\n"
                    + "".join(f"\t\t{{ // {('neither mate', 'read 1', 'read 2', 'both mates')[x]} with a run\n"
                              + "".join("\t\t\t{" + ", ".join(g6(v) for v in row) + "},\n" for row in joint) + "\t\t},\n"
                              for x, joint in enumerate(fit["joint"])) + "\t}")
    return ("// Code generated by scripts/acceptance/calibrate/illumina/fit_homopolymer.py from\n"
            "// scripts/acceptance/calibrate/illumina/results/homopolymer; DO NOT EDIT.\n\n"
            "package illumina\n\n"
            f"var (\n\thpLengths = []int{{{', '.join(map(str, LENGTHS))}}}\n"
            f"\thpOffsets = []int{{{', '.join(map(str, OFFSETS))}}}\n)\n\n"
            "// The homopolymer effects of the profiles (#36): each profile's run's\n"
            "// low calls around runs of A or T against reads without such a run,\n"
            "// their spread between reads, the repeat rates of the lower bins and\n"
            "// the read classes of reads without and with a run,\n"
            "// refined against reads generated with them\n"
            "// (results/homopolymer/homopolymer_fit.tsv). Profiles not listed have\n"
            "// none.\n"
            "func init() {\n" + "\n".join(body) + "\n}\n")


def specs(argv):
    return [tuple(a.split("=", 1)) for a in argv]


def compare(results, heldout, sp):
    rows = []
    sets = []
    for name, setname in sp:
        sets += [(name, "real", setname), (name, "none", f"nobias-{name}"), (name, "profile", f"generated-{name}")]
    for run in filter(None, heldout.split(",")):
        sets.append(("", "heldout", run))
    for name, kind, setname in sets:
        cells, qs = deltas(results, setname)
        for (m, l, o), (n, d) in sorted(cells.items()):
            rows.append([name, kind, setname, str(m), LENGTH_LABELS[l], *OFFSET_LABELS[o], str(n)] + [g6(x) for x in d])
    with open(os.path.join(results, "homopolymer_compare.tsv"), "w", encoding="ascii") as f:
        f.write("\t".join(["profile", "kind", "set", "mate", "length", "region", "offset", "cycles"]
                          + [f"add_q{q}" for q in qs]) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    reads_compare(results, sets, qs, sp[0][1])


def read_stats(results, setname, qs):
    """{mate: (mean Q, [per-cycle fractions of each lower bin], CDF of the
    lower-bin calls per read)} of a set."""
    cyc = {1: {}, 2: {}}
    sq = {1: [0, 0], 2: [0, 0]}
    for r in read_rows(os.path.join(results, "sets", setname, "homopolymer_cycles.tsv")):
        m, n = int(r["mate"]), int(r["reads"])
        cyc[m][int(r["cycle"])] = [int(r[f"n_q{q}"]) / n for q in qs]
        sq[m][0] += int(r["sum_q"])
        sq[m][1] += n
    low = {1: {}, 2: {}}
    for r in read_rows(os.path.join(results, "sets", setname, "homopolymer_lowcounts.tsv")):
        low[int(r["mate"])][int(r["low_calls"])] = int(r["reads"])
    out = {}
    for m in (1, 2):
        tot = sum(low[m].values())
        cdf, acc = [], 0
        for k in range(max(low[m]) + 1):
            acc += low[m].get(k, 0)
            cdf.append(acc / tot)
        out[m] = (sq[m][0] / sq[m][1], [cyc[m][c] for c in sorted(cyc[m])], cdf)
    return out


def reads_compare(results, sets, qs, pooled):
    """homopolymer_reads_compare.tsv: per set and mate, the mean quality,
    the per-cycle fractions' and the per-read CDF's differences from the
    profile's run (a never-fitted run: from the first profile's runs,
    pooled), the repeat rates and the strength variances; per set (mate
    pair), the correlation of the mates' calls below Q30 and below Q20 over
    all pairs and over those without a run of A or T (mate_corr)."""
    rows = []
    ref = {name: setname for name, kind, setname in sets if kind == "real"}
    for name, kind, setname in sets:
        st = read_stats(results, setname, qs)
        rs = read_stats(results, ref.get(name, pooled), qs)
        same = same_rates(results, setname)
        var = strength_vars(results, setname)
        for m in (1, 2):
            mq, frac, cdf = st[m]
            _, rfrac, rcdf = rs[m]
            n = min(len(frac), len(rfrac))
            stats = [("mean_q", "", mq)]
            for b, q in enumerate(qs):
                stats.append(("cycle_mad", f"Q{q}", sum(abs(frac[c][b] - rfrac[c][b]) for c in range(n)) / n))
                stats.append(("same", f"Q{q}", same[m][q]))
            K = max(len(cdf), len(rcdf))
            at = lambda c, k: c[min(k, len(c) - 1)]
            d, k = max((abs(at(cdf, k) - at(rcdf, k)), k) for k in range(K))
            stats.append(("lowcount_cdf", str(k), d))
            for l, ll in enumerate(LENGTH_LABELS):
                stats.append(("strength_var", ll, var[m][l]))
            for stat, key, v in stats:
                rows.append([name, kind, setname, str(m), stat, key, g6(v)])
        for r in read_rows(os.path.join(results, "sets", setname, "homopolymer_pairs.tsv")):
            for q in ("30", "20"):
                rows.append([name, kind, setname, "pair", "mate_corr", f"Q{q}_{r['pairs']}", r[f"lowq{q}_count_correlation"]])
    with open(os.path.join(results, "homopolymer_reads_compare.tsv"), "w", encoding="ascii") as f:
        f.write("profile\tkind\tset\tmate\tstatistic\tkey\tvalue\n")
        for r in rows:
            f.write("\t".join(r) + "\n")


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
    with open(os.path.join(results, "classifier_homopolymer.tsv"), "w", encoding="ascii") as f:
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
    if len(argv) < 5 or argv[1] not in ("fit", "refine"):
        raise SystemExit(__doc__)
    results, go_file, sp = argv[2], argv[3], specs(argv[4:])
    if argv[1] == "fit":
        fits = [((n, s), first_fit(results, n, s)) for n, s in sp]
    else:
        old = read_fit(results)
        fits = [((n, s), refine_fit(results, n, s, old[(n, s)])) for n, s in sp]
    for (n, s), fit in fits:
        a = fit["add"]
        print(f"{n}: Q{fit['lower'][0]} added 11-20 cycles after a run of 12-13 / 20+: read 1 "
              f"{a[1][2][7][0]:.3f} / {a[1][5][7][0]:.3f}, read 2 {a[2][2][7][0]:.3f} / {a[2][5][7][0]:.3f}",
              file=sys.stderr)
    write_fit(results, fits)
    with open(go_file, "w", encoding="ascii") as fh:
        fh.write(go_source(fits))


if __name__ == "__main__":
    main(sys.argv)
