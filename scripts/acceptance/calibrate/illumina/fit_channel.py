"""Fit the channel strengths of internal/genomics/illumina (ChannelEffect,
#36) to the tables of `illumina_stats.py channel`, and compare read sets.

RESULTS/sets/SET holds a set's channel.tsv, channel_pairs.tsv,
channel_transitions.tsv and channel_summary.tsv. Each NAME=SET names a
profile and the set of its run's reads (a pooled profile's set holds its
runs' reads together); the reads generated with the profile without channel
effects are RESULTS/sets/nobias-NAME, and with the current fit
RESULTS/sets/generated-NAME.

`python3 -I fit_channel.py fit RESULTS GO_FILE NAME=SET:FIT...` writes the
first fit, from the run against nobias-NAME, to RESULTS/channel_fit.tsv and
GO_FILE (gofmt'd by the caller); FIT is the profile's fit.tsv
(fit_illumina.py), whose stickiness is the first.

`python3 -I fit_channel.py refine RESULTS GO_FILE NAME=SET...` corrects
RESULTS/channel_fit.tsv by what generated-NAME achieved (see Model) and
writes both files again.

`python3 -I fit_channel.py classifiers RESULTS +RUN+...+ PROFILE@RUN=A,B...`
writes RESULTS/classifier_channels.tsv: the accuracies of the run_e2e_tests
reports A (without channel effects) and B (with them) of each profile on a
run, the run held out when not among +RUN+...+.

`python3 -I fit_channel.py compare RESULTS NAME=SET...` writes
RESULTS/channel_compare.tsv: for each profile, its run (real), nobias-NAME
(none) and generated-NAME (profile), by mate and stratum of low calls, the
mean chi-square of the reads' low calls over their bases, the variance of
their share on C and G less the read's GC over its binomial value, and the
mean of that share; and the correlation of the mates' d; and
RESULTS/channel_rates.tsv: the same sets' share of low calls at each base,
by mate, and of the adjacent cycles from a call in each lower bin that stay
in it.

Model (internal/genomics/illumina, ChannelEffect). A read's calls in lower
bin b at C are exp(o_bC + s_b g), at G exp(o_bG + s_b (g + r)) and at T
exp(o_bT + s_b r) times as likely as at A, with (g, r) bivariate normal per
read: mean Slope (GC - CHANNEL_GC), covariance S. A read's d = (l_C - l_A,
l_T - l_A, l_G - l_A) of its low calls (channel.tsv) then varies by
M (g, r), M = [[1, 0], [0, 1], [1, 1]], on top of the counting noise and
the context effects that the reads generated without channels have as
well. So, for each mate and read class:
  * S is the least-squares fit of M S M^T to the covariance of the run's d
    less that of nobias-NAME's (the excess), the covariances of d pooled
    within read GC bins, its variances at least 0 and its correlation
    within +-MAX_CORR;
  * the offsets and Slope keep the pooled rates: the weighted least-squares
    fit of o_bX + s_b (Slope green, Slope red) . (X's row of M) x to the
    excess of log(o_X / n_X) - log(o_A / n_A) of all the calls of each
    lower bin b and GC bin (X = C, G, T; x the GC bin's GC less
    CHANNEL_GC), so that each bin keeps the class's mean preference for
    each base, which its context factors (fitted to all classes' calls
    together) do not quite give;
  * a class with fewer than MIN_READS reads in either set has none.
s_b is 1 at first (each bin's calls alone show less than all lower-bin
calls together, but by counting: fewer calls shrink more). The mates'
values have correlation rho, the excess trace of the mates' d products over
the geometric mean of their own (channel_pairs.tsv), at least 0 and at most
1. Moving low calls between a read's bases changes how often a cycle's
lower bin repeats at the next (the stickiness was fitted without them), so
the stickiness is refitted too.
The log ratios d are shrunk by counting (a read with few low calls cannot
show a large factor), so the d of generated-NAME show less than the fit
put in. refine estimates the shrinkage k^2 of each class as the excess
trace generated-NAME achieved over the trace of the fitted S, and moves the
fit by the remaining difference: S + (S_run - S_gen) / k^2 and the offsets
and slopes + (fit_run - fit_gen), S_run, S_gen, fit_run and fit_gen being
the fits of the two excesses (a pooled rate ratio to A does not depend on
the read's normalisation, and is not shrunk by counting), except that the
classes' offsets move only by their gap less the classes' mean gap (weighted
by their calls) and a shift shared by the mate's classes moves by the gap of
all the bin's calls: real GC-rich reads are poorer than the model's (its
classes do not depend on the read's GC), so the classes cannot all match
their run's and the mate's rates too, and the mate's rates are kept; s_b by
the ratio
of the run's and generated-NAME's square root of the excess trace of the
bin's calls alone over that of all lower-bin calls; each bin's Stick by the
run's less generated-NAME's share of adjacent cycles that stay in it; and
rho by the difference of the two estimates.

channel_fit.tsv has a row per mate and class (S, the slopes, the shrinkage
k^2 of the last refine and each bin's offsets, the shift included), and rows
with a value: each mate's scale_Qb, stick_Qb and shift_Qb_x, and the pair's
rho.
"""

import math
import os
import sys

CHANNEL_GC = 0.4  # illumina.ChannelGC
MIN_READS = 200
MAX_CORR = 0.95
NAMES = ("cg", "tg", "gg")
M = ((1.0, 0.0), (0.0, 1.0), (1.0, 1.0))


def read_rows(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def g6(x):
    return f"{x + 0.0:.6g}"  # + 0.0: no -0


def sym(p):
    """3x3 matrix from the 6 upper-triangle products (cg cg, cg tg, cg gg, tg tg, tg gg, gg gg)."""
    a, b, c, d, e, f = p
    return [[a, b, c], [b, d, e], [c, e, f]]


def load(results, name):
    """{(mate, class, selection): [(GC bin, reads with d, sums of d, products
    3x3, their GC sum, low calls of A C G T, bases of A C G T)] by GC bin}."""
    out = {}
    for r in read_rows(os.path.join(results, "sets", name, "channel.tsv")):
        key = (int(r["mate"]), int(r["class"]), r["selection"])
        n = int(r["n"])
        s = [float(r[f"s_{x}"]) for x in NAMES]
        p = sym([float(r[f"p_{a}_{b}"]) for a, b in (("cg", "cg"), ("cg", "tg"), ("cg", "gg"), ("tg", "tg"), ("tg", "gg"), ("gg", "gg"))])
        o = [int(r[f"o_{b}"]) for b in "ACGT"]
        nb = [int(r[f"n_{b}"]) for b in "ACGT"]
        out.setdefault(key, []).append((int(r["gc_bin"]), n, s, p, float(r["s_read_gc"]), o, nb))
    return out


def within_cov(bins):
    """The covariance of d pooled within GC bins, and the reads."""
    n = sum(b[1] for b in bins)
    c = [[0.0] * 3 for _ in range(3)]
    k = 0
    for _, nb, s, p, *_ in bins:
        if nb < 2:
            continue
        k += 1
        for i in range(3):
            for j in range(3):
                c[i][j] += p[i][j] - s[i] * s[j] / nb
    den = max(n - k, 1)
    return [[v / den for v in row] for row in c], n


def fit_s(e):
    """Least-squares (vg, vr, c) of M S M^T to the symmetric 3x3 e."""
    rows, rhs = [], []
    for i in range(3):
        for j in range(3):
            mi, mj = M[i], M[j]
            rows.append([mi[0] * mj[0], mi[1] * mj[1], mi[0] * mj[1] + mi[1] * mj[0]])
            rhs.append(e[i][j])
    return solve_ls(rows, rhs, [1.0] * len(rows))


def solve_ls(rows, rhs, w):
    k = len(rows[0])
    a = [[sum(w[t] * rows[t][i] * rows[t][j] for t in range(len(rows))) for j in range(k)] for i in range(k)]
    b = [sum(w[t] * rows[t][i] * rhs[t] for t in range(len(rows))) for i in range(k)]
    return solve(a, b)


def solve(a, b):
    n = len(b)
    a = [row[:] + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        a[c], a[p] = a[p], a[c]
        if abs(a[c][c]) < 1e-300:
            raise SystemExit("singular system")
        for r in range(n):
            if r != c:
                f = a[r][c] / a[c][c]
                for j in range(c, n + 1):
                    a[r][j] -= f * a[c][j]
    return [a[i][n] / a[i][i] for i in range(n)]


def clip_s(v):
    vg, vr, c = max(v[0], 0.0), max(v[1], 0.0), v[2]
    lim = MAX_CORR * math.sqrt(vg * vr)
    return [vg, vr, max(-lim, min(lim, c))]


def chol(v):
    vg, vr, c = v
    l11 = math.sqrt(vg)
    l21 = c / l11 if l11 > 0 else 0.0
    return [l11, l21, math.sqrt(max(vr - l21 * l21, 0.0))]


def excess(run, base, key):
    """The excess covariance (run less base) of d, its fit S and the reads."""
    if key not in run or key not in base:
        return None
    cr, nr = within_cov(run[key])
    cb, nb = within_cov(base[key])
    if nr < MIN_READS or nb < MIN_READS:
        return None
    e = [[cr[i][j] - cb[i][j] for j in range(3)] for i in range(3)]
    return e, fit_s(e), min(nr, nb)


# The offsets' bases (ChannelEffect.Offset) as indices into A C G T, and
# each one's row of the slopes (green, red): C lacks green, G both, T red.
OFFSET_BASE = (1, 2, 3)
SLOPE_ROW = ((1.0, 0.0), (1.0, 1.0), (0.0, 1.0))


def rate_fit(run, base, mate, k, scale):
    """({bin: (o_C, o_G, o_T)}, (Slope green, Slope red)) of class k: the
    weighted least-squares fit of o_{b,X} + s_b SLOPE_ROW[X] . Slope x to
    the excess (run less base) of log(o_X / n_X) - log(o_A / n_A) of the
    pooled calls of each lower bin b (scale s_b) and GC bin (X = C, G, T),
    x the GC bin's GC less CHANNEL_GC, weighted by the inverse of its
    counting variance; None without enough calls."""
    sels = list(scale)
    rows, rhs, w = [], [], []
    for j, sel in enumerate(sels):
        key = (mate, k, sel)
        if key not in run or key not in base:
            continue
        bb = {b[0]: b for b in base[key]}
        for gbin, *_, o, nn in run[key]:
            if gbin not in bb:
                continue
            o2, nn2 = bb[gbin][5], bb[gbin][6]
            if min(o) < 20 or min(o2) < 20:
                continue
            x = (nn[1] + nn[2]) / sum(nn) - CHANNEL_GC
            for i, b in enumerate(OFFSET_BASE):
                lr = math.log(o[b] / nn[b]) - math.log(o[0] / nn[0])
                lb = math.log(o2[b] / nn2[b]) - math.log(o2[0] / nn2[0])
                one = [0.0] * (3 * len(sels))
                one[3 * j + i] = 1.0
                rows.append(one + [scale[sel] * SLOPE_ROW[i][0] * x, scale[sel] * SLOPE_ROW[i][1] * x])
                rhs.append(lr - lb)
                w.append(1 / (1 / o[b] + 1 / o[0] + 1 / o2[b] + 1 / o2[0]))
    # each bin's offsets need a GC bin, the slopes three more
    for j in range(len(sels)):
        if sum(1 for r in rows if r[3 * j] == 1.0) < 3:
            return None
    a = solve_ls(rows, rhs, w)
    return {sel: a[3 * j:3 * j + 3] for j, sel in enumerate(sels)}, a[-2:]


def overall(cells, mate, sel):
    """(log(o_X / n_X) - log(o_A / n_A) for X = C, G, T) of all the calls of
    a mate's lower bin, and the bin's calls of each class {k: calls}."""
    o, nn, calls = [0] * 4, [0] * 4, {}
    for (m, k, s_), bins in cells.items():
        if m != mate or s_ != sel:
            continue
        for *_, ob, nb in bins:
            for b in range(4):
                o[b] += ob[b]
                nn[b] += nb[b]
            calls[k] = calls.get(k, 0) + sum(ob)
    return [math.log(o[b] / nn[b]) - math.log(o[0] / nn[0]) for b in OFFSET_BASE], calls


def trace(e):
    return e[0][0] + e[1][1] + e[2][2]


def pair_rho(results, name, base_name):
    """rho of a set against nobias: the excess trace of the mates' cross products over that of their own."""
    def tab(n):
        out = {}
        for r in read_rows(os.path.join(results, "sets", n, "channel_pairs.tsv")):
            k = int(r["class1"])
            cnt = int(r["n"])
            s1 = [float(r[f"s1_{x}"]) for x in NAMES]
            s2 = [float(r[f"s2_{x}"]) for x in NAMES]
            mats = {}
            for pre, a, b in (("x", s1, s2), ("p1", s1, s1), ("p2", s2, s2)):
                mats[pre] = sum(float(r[f"{pre}_{x}_{x}"]) / cnt - a[i] * b[i] / cnt / cnt for i, x in enumerate(NAMES))
            out[k] = (cnt, mats)
        return out
    run, base = tab(name), tab(base_name)
    num = den1 = den2 = 0.0
    for k, (n, m) in run.items():
        if k not in base or n < MIN_READS or base[k][0] < MIN_READS:
            continue
        b = base[k][1]
        w = n
        num += w * (m["x"] - b["x"])
        den1 += w * (m["p1"] - b["p1"])
        den2 += w * (m["p2"] - b["p2"])
    if den1 <= 0 or den2 <= 0:
        return 0.0
    return num / math.sqrt(den1 * den2)


def raw_mate_corr(results, name):
    """The correlation of the mates' d (trace of the cross over own), pooled over classes."""
    num = d1 = d2 = 0.0
    for r in read_rows(os.path.join(results, "sets", name, "channel_pairs.tsv")):
        cnt = int(r["n"])
        s1 = [float(r[f"s1_{x}"]) for x in NAMES]
        s2 = [float(r[f"s2_{x}"]) for x in NAMES]
        for i, x in enumerate(NAMES):
            num += float(r[f"x_{x}_{x}"]) - s1[i] * s2[i] / cnt
            d1 += float(r[f"p1_{x}_{x}"]) - s1[i] * s1[i] / cnt
            d2 += float(r[f"p2_{x}_{x}"]) - s2[i] * s2[i] / cnt
    return num / math.sqrt(d1 * d2) if d1 > 0 and d2 > 0 else float("nan")


def classes_of(run):
    return sorted({(m, k) for (m, k, sel) in run if sel == "low"})


def lower_sels(run):
    return sorted({sel for (_, _, sel) in run if sel != "low"}, key=lambda s: int(s[1:]))


def bin_scales(run, base, mate):
    """sqrt(excess trace of each lower bin alone / that of all lower bins), pooled over classes."""
    def pooled(sel):
        tot, n = 0.0, 0
        for (m, k, s_), _ in run.items():
            if m != mate or s_ != sel:
                continue
            ex = excess(run, base, (m, k, sel))
            if ex is None:
                continue
            tot += ex[2] * trace(ex[0])
            n += ex[2]
        return tot / n if n else 0.0
    low = pooled("low")
    return {sel: math.sqrt(max(pooled(sel), 0.0) / low) if low > 0 else 1.0 for sel in lower_sels(run)}


def transitions(results, name):
    """{mate: {bin: P(the next cycle's call is in the bin | this one's is)}}."""
    out = {}
    for r in read_rows(os.path.join(results, "sets", name, "channel_transitions.tsv")):
        out.setdefault(int(r["mate"]), {})[f"Q{r['quality']}"] = int(r["same"]) / max(int(r["from"]), 1)
    return out


def profile_stick(fit_path):
    """{mate: {bin: Stick}} of fit_illumina.py's fit.tsv."""
    out = {}
    for r in read_rows(fit_path):
        if r["param"].startswith("stick_q"):
            out.setdefault(int(r["mate"]), {})["Q" + r["param"][len("stick_q"):]] = float(r["value"])
    return out


def first_fit(results, name, setname, fit_path):
    run, base = load(results, setname), load(results, f"nobias-{name}")
    sels = lower_sels(run)
    fit = {"classes": {}, "scales": {m: {sel: 1.0 for sel in sels} for m in (1, 2)},
           "shift": {m: {sel: [0.0] * 3 for sel in sels} for m in (1, 2)},
           "stick": profile_stick(fit_path), "rho": max(0.0, min(1.0, pair_rho(results, setname, f"nobias-{name}")))}
    for mate, k in classes_of(run):
        ex, rf = excess(run, base, (mate, k, "low")), rate_fit(run, base, mate, k, fit["scales"][mate])
        if ex is None or rf is None:
            continue
        fit["classes"][(mate, k)] = {"s": clip_s(ex[1]), "offsets": rf[0], "slope": rf[1], "reads": ex[2]}
    return fit


def refine_fit(results, name, setname, fit):
    run, base, gen = load(results, setname), load(results, f"nobias-{name}"), load(results, f"generated-{name}")
    gaps = {}  # (mate, k) -> {bin: the class's remaining gap of each offset}
    for (mate, k), c in fit["classes"].items():
        er, eg = excess(run, base, (mate, k, "low")), excess(gen, base, (mate, k, "low"))
        rr, rg = rate_fit(run, base, mate, k, fit["scales"][mate]), rate_fit(gen, base, mate, k, fit["scales"][mate])
        if er is None or eg is None or rr is None or rg is None:
            continue
        cur = sum(c["s"][:2])
        k2 = sum(eg[1][:2]) / cur if cur > 1e-3 and sum(eg[1][:2]) > 1e-3 else 1.0
        k2 = max(k2, 0.2)
        c["s"] = clip_s([c["s"][i] + (er[1][i] - eg[1][i]) / k2 for i in range(3)])
        gaps[(mate, k)] = {sel: [rr[0][sel][i] - rg[0][sel][i] for i in range(3)] for sel in c["offsets"]}
        c["slope"] = [c["slope"][i] + rr[1][i] - rg[1][i] for i in range(2)]
        c["shrink"] = k2
    # Each class's offsets move by its gap less the classes' mean gap (their
    # differences); the shared shift moves by the gap of all the calls of the
    # bin, so that the mate's rates match the run's.
    for mate, shift in fit["shift"].items():
        for sel in shift:
            lr, calls = overall(run, mate, sel)
            lg, _ = overall(gen, mate, sel)
            ks = [k for (m, k) in gaps if m == mate and calls.get(k)]
            tot = sum(calls[k] for k in ks)
            mean = [sum(calls[k] * gaps[(mate, k)][sel][i] for k in ks) / tot for i in range(3)] if tot else [0.0] * 3
            for k in ks:
                o = fit["classes"][(mate, k)]["offsets"][sel]
                fit["classes"][(mate, k)]["offsets"][sel] = [o[i] + gaps[(mate, k)][sel][i] - mean[i] for i in range(3)]
            shift[sel] = [shift[sel][i] + lr[i] - lg[i] for i in range(3)]
    for mate in (1, 2):
        sr, sg = bin_scales(run, base, mate), bin_scales(gen, base, mate)
        for sel, v in fit["scales"][mate].items():
            if sg.get(sel, 0) > 0:
                fit["scales"][mate][sel] = v * sr[sel] / sg[sel]
    tr, tg = transitions(results, setname), transitions(results, f"generated-{name}")
    for mate, st in fit["stick"].items():
        for sel, v in st.items():
            st[sel] = max(0.0, min(0.95, v + tr[mate][sel] - tg[mate][sel]))
    rr = pair_rho(results, setname, f"nobias-{name}")
    rg = pair_rho(results, f"generated-{name}", f"nobias-{name}")
    fit["rho"] = max(0.0, min(1.0, fit["rho"] + rr - rg))
    return fit


FIT_HEAD = ["profile", "set", "mate", "class", "reads", "value", "var_green", "var_red", "cov",
            "slope_green", "slope_red", "shrinkage"]


def write_fit(results, fits):
    sels = sorted(fits[0][1]["scales"][1], key=lambda s: int(s[1:]))
    head = FIT_HEAD + [f"offset_{sel}_{x}" for sel in sels for x in "cgt"]
    with open(os.path.join(results, "channel_fit.tsv"), "w", encoding="ascii") as f:
        f.write("\t".join(head) + "\n")
        for (name, setname), fit in fits:
            blank = [""] * (len(head) - 6)
            for (mate, k), c in sorted(fit["classes"].items()):
                f.write("\t".join([name, setname, str(mate), str(k), str(c["reads"]), ""] + [g6(x) for x in c["s"]]
                                  + [g6(x) for x in c["slope"]] + [g6(c.get("shrink", 1.0))]
                                  + [g6(x) for sel in sels for x in offsets(fit, mate, k, sel)]) + "\n")
            for mate in (1, 2):
                for kind in ("scales", "stick"):
                    for sel in sels:
                        f.write("\t".join([name, setname, str(mate), f"{kind[:5]}_{sel}", "", g6(fit[kind][mate][sel])] + blank) + "\n")
                for sel in sels:
                    for i, x in enumerate("cgt"):
                        f.write("\t".join([name, setname, str(mate), f"shift_{sel}_{x}", "", g6(fit["shift"][mate][sel][i])] + blank) + "\n")
            f.write("\t".join([name, setname, "pair", "rho", "", g6(fit["rho"])] + blank) + "\n")


def offsets(fit, mate, k, sel):
    """Class k's offsets of a lower bin: its own and the mate's shared shift."""
    o, sh = fit["classes"][(mate, k)]["offsets"][sel], fit["shift"][mate][sel]
    return [o[i] + sh[i] for i in range(3)]


def read_fit(results):
    fits = {}
    for r in read_rows(os.path.join(results, "channel_fit.tsv")):
        key = (r["profile"], r["set"])
        fit = fits.setdefault(key, {"classes": {}, "scales": {1: {}, 2: {}}, "stick": {1: {}, 2: {}},
                                    "shift": {1: {}, 2: {}}, "rho": 0.0})
        if r["class"] == "rho":
            fit["rho"] = float(r["value"])
        elif r["class"].startswith("shift_"):
            _, sel, x = r["class"].split("_")
            fit["shift"][int(r["mate"])].setdefault(sel, [0.0] * 3)["cgt".index(x)] = float(r["value"])
        elif r["class"].startswith(("scale_", "stick_")):
            kind, sel = r["class"].split("_", 1)
            fit["scales" if kind == "scale" else "stick"][int(r["mate"])][sel] = float(r["value"])
        else:
            offs = {}
            for col, v in r.items():
                if col.startswith("offset_"):
                    _, sel, x = col.split("_")
                    offs.setdefault(sel, [0.0] * 3)["cgt".index(x)] = float(v)
            fit["classes"][(int(r["mate"]), int(r["class"]))] = {
                "reads": int(r["reads"]), "s": [float(r[x]) for x in ("var_green", "var_red", "cov")],
                "slope": [float(r[x]) for x in ("slope_green", "slope_red")], "offsets": offs,
                "shrink": float(r["shrinkage"])}
    for fit in fits.values():  # the class rows hold offsets() (with the shift)
        for (mate, _), c in fit["classes"].items():
            for sel, o in c["offsets"].items():
                c["offsets"][sel] = [o[i] - fit["shift"][mate][sel][i] for i in range(3)]
    return fits


def go_source(fits):
    body = []
    for (name, setname), fit in fits:
        var = "profile" + name.split("-", 1)[1].upper()
        body.append(f"\t// {name}: {setname} against nobias-{name}.")
        for mate in (1, 2):
            sels = sorted(fit["scales"][mate], key=lambda s: int(s[1:]))
            for kind, field in (("scales", "ChannelScale"), ("stick", "ChannelStick")):
                body.append(f"\t{var}.Read{mate}.{field} = []float64{{{', '.join(g6(fit[kind][mate][s]) for s in sels)}}}")
            for (m, k), c in sorted(fit["classes"].items()):
                if m != mate:
                    continue
                l11, l21, l22 = chol(c["s"])
                offs = ", ".join("{" + ", ".join(g6(x) for x in offsets(fit, mate, k, s)) + "}" for s in sels)
                body.append(f"\t{var}.Read{mate}.Classes[{k}].Channel = &ChannelEffect{{Offset: [][3]float64{{{offs}}}, "
                            f"Slope: [2]float64{{{g6(c['slope'][0])}, {g6(c['slope'][1])}}}, "
                            f"Chol: [3]float64{{{g6(l11)}, {g6(l21)}, {g6(l22)}}}}}")
        body.append(f"\t{var}.Pairs.ChannelCorr = {g6(fit['rho'])}")
    return ("// Code generated by scripts/acceptance/calibrate/illumina/fit_channel.py from\n"
            "// scripts/acceptance/calibrate/illumina/results/channels; DO NOT EDIT.\n\n"
            "package illumina\n\n"
            "// The channel strengths of the profiles (#36), and their stickiness\n"
            "// refitted with them: each profile's run's reads against reads\n"
            "// generated without them (results/channels/channel_fit.tsv). Profiles\n"
            "// not listed have none.\n"
            "func init() {\n" + "\n".join(body) + "\n}\n")


def specs(argv):
    """(NAME, SET, FIT or "") of each NAME=SET[:FIT]."""
    out = []
    for a in argv:
        name, rest = a.split("=", 1)
        setname, _, fit_path = rest.partition(":")
        out.append((name, setname, fit_path))
    return out


def summary(results, name):
    out = {}
    for r in read_rows(os.path.join(results, "sets", name, "channel_summary.tsv")):
        out[(r["mate"], r["low_calls"])] = r
    return out


def compare(results, sp):
    sp = [(n, st) for n, st, _ in sp]
    rows, seen = [], set()
    for name, setname in sp:
        for sname, kind in ((setname, "real"), (f"nobias-{name}", "none"), (f"generated-{name}", "profile")):
            if sname in seen:
                continue
            seen.add(sname)
            if not os.path.exists(os.path.join(results, "sets", sname, "channel_summary.tsv")):
                continue
            corr = raw_mate_corr(results, sname)
            for (mate, st), r in sorted(summary(results, sname).items()):
                rows.append([name, sname, kind, mate, st, r["reads"], r["mean_chi2"], r["cg_variance_ratio"], r["mean_cg_excess"], g6(corr)])
    with open(os.path.join(results, "channel_compare.tsv"), "w", encoding="ascii") as f:
        f.write("profile\tset\tchannels\tmate\tlow_calls\treads\tmean_chi2\tcg_variance_ratio\tmean_cg_excess\tmate_corr\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    rows, seen = [], set()
    for name, setname in sp:
        for sname, kind in ((setname, "real"), (f"nobias-{name}", "none"), (f"generated-{name}", "profile")):
            if sname in seen or not os.path.exists(os.path.join(results, "sets", sname, "channel.tsv")):
                continue
            seen.add(sname)
            tot = {}
            for (mate, _, sel), bins in load(results, sname).items():
                if sel != "low":
                    continue
                t = tot.setdefault(mate, [0] * 8)
                for *_, o, nn in bins:
                    for b in range(4):
                        t[b] += o[b]
                        t[4 + b] += nn[b]
            tr = transitions(results, sname)
            for mate, t in sorted(tot.items()):
                rows.append([name, sname, kind, mate] + [g6(t[b] / t[4 + b]) for b in range(4)]
                            + [" ".join(f"{q}:{g6(v)}" for q, v in sorted(tr[mate].items()))])
    with open(os.path.join(results, "channel_rates.tsv"), "w", encoding="ascii") as f:
        f.write("profile\tset\tchannels\tmate\tlow_rate_a\tlow_rate_c\tlow_rate_g\tlow_rate_t\tsame_next\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def accuracies(path):
    """{(read, features): accuracy} of a run_e2e_tests report."""
    import json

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
    with open(os.path.join(results, "classifier_channels.tsv"), "w", encoding="ascii") as f:
        f.write("profile\trun\theld_out\tread\tfeatures\taccuracy_without\taccuracy_with\tchange\n")
        for r in rows:
            f.write("\t".join(r) + "\n")


def main(argv):
    if len(argv) >= 4 and argv[1] == "compare":
        compare(argv[2], specs(argv[3:]))
        return
    if len(argv) >= 5 and argv[1] == "classifiers":
        classifiers(argv[2], argv[3], argv[4:])
        return
    if len(argv) < 5 or argv[1] not in ("fit", "refine"):
        raise SystemExit(__doc__)
    results, go_file, sp = argv[2], argv[3], specs(argv[4:])
    if argv[1] == "fit":
        if any(not f for *_, f in sp):
            raise SystemExit("fit needs NAME=SET:FIT (fit_illumina.py's fit.tsv, for the stickiness)")
        fits = [((n, s), first_fit(results, n, s, f)) for n, s, f in sp]
    else:
        old = read_fit(results)
        fits = [((n, s), refine_fit(results, n, s, old[(n, s)])) for n, s, _ in sp]
    for (n, s), fit in fits:
        print(f"{n}: {len(fit['classes'])} classes with channels, rho {fit['rho']:.3f}, scales "
              + " / ".join(", ".join(f"{k} {v:.3f}" for k, v in fit["scales"][m].items()) for m in (1, 2))
              + ", stick " + " / ".join(", ".join(f"{k} {v:.4f}" for k, v in fit["stick"][m].items()) for m in (1, 2)),
              file=sys.stderr)
    write_fit(results, fits)
    with open(go_file, "w", encoding="ascii") as fh:
        fh.write(go_source(fits))


if __name__ == "__main__":
    main(sys.argv)
