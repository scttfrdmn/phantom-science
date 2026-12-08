"""Fit the phantom-science Illumina model to the tables of illumina_stats.py (#27).

Run with `python3 -I fit_illumina.py RESULTS_DIR [GO_FILE]`
(`fit_illumina.py --bins RESULTS_DIR` prints the run's bins, comma-separated,
for illumina_stats.py structure); writes
RESULTS_DIR/fit.tsv (parameter, mate, index, value) and, with GO_FILE, the
parameters as Go source: the run's Profile
(internal/genomics/illumina/profile_<accession>.go), described by
RESULTS_DIR/profile.tsv (name, accession, study, instrument, center,
library, pairs, results; for a profile pooled from several runs also id,
the Go name's suffix, pairs_per_run, and the runs in
RESULTS_DIR/profile_runs.tsv) and the headline statistics of the measured
reads.

Model (see the package documentation of internal/genomics/illumina):

* The bins (#39) are the quality values the run writes, measured
  (run_bins): the no-call value is the quality of the run's N calls (Q2 on
  NovaSeq 6000, Q0 in HGDP's HiSeq X CRAMs; a run without N calls takes
  profile.tsv's nocall, else Q2), the top bin is the highest value, and the
  values between them are the lower bins (NovaSeq 6000: Q11 and Q25).
  The model fits the lower bins; the top bin takes the rest.
* Per-cycle fraction of each lower bin, l_b(c), is piecewise linear in the
  cycle between fixed knots (least squares over cycles 1..L-1 of the
  measured reads), extended linearly past the last knot; the final cycle of
  a read gets its own factor (the measured final-cycle fraction over the
  curve's value there).
* Reads differ in quality: each read draws a class k (weight w_k) that
  multiplies the lower-bin fractions by m_kb. The classes are fitted by EM
  to the per-read counts of the lower bins, treating them as independent
  Poisson counts given the class (mean m_kb * sum_c l_b(c)); EM keeps
  sum_k w_k m_kb = 1, so the class mixture has the per-cycle fractions l_b(c).
  Given its class, a read's bins are drawn independently per cycle (the
  measured autocorrelation of low-quality calls is flat in the lag, so it
  comes from the read, not from neighbouring cycles), with a stickiness per
  lower bin fitted to the measured P(b at c+1 | b at c).
* Sequence context (#35): within the reads of class k, the probability of
  each lower bin at a cycle is multiplied by F_kb(x), x the 4-base context
  (called bases two before, one before, at and one after the cycle). F is
  the context's calls over their number expected from the read's own counts
  and the per-cycle fractions (context_classes.tsv), shrunk towards the
  3-base and 1-base contexts (CONTEXT_PRIOR) and normalised to average 1
  over the sample's context frequencies. Without
  RESULTS_DIR/context_classes.tsv only the classes are fitted (the first
  pass of illumina_calibrate.sh).
* Mate coupling (#35): the two reads of a pair draw their classes together,
  (k1, k2) with weight W[k1][k2]. W is the EM fit of illumina_stats.py
  pairs (pair_classes.tsv, the pairs' lower-bin counts with the per-mate
  class levels fixed), raked (iterative proportional fitting) so that its
  margins are the per-mate weights exactly: each mate's reads keep their
  class mixture. Without pair_classes.tsv the mates are independent.
* Substitution rate per bin and cycle: the mismatch rate against hg38 minus
  the rate of sample variants. The variant rate is the top bin's mismatch
  rate minus its error rate measured where mates overlap (a mismatch in one
  mate only). The top bin has one rate (its mismatch rate does not change
  with cycle); each lower bin follows e(c) = A + B exp(-(c-1)/tau), fitted by
  weighted least squares with tau on a grid (TAUS; a negative tau is a
  convex rise, A then the asymptote towards early cycles). The spectrum
  and base factors come from the lower bins whose mismatches are nearly all
  sequencing errors (SPECTRUM_ERRORS, NovaSeq 6000's Q11).
"""

import math
import os
import sys
import textwrap

KNOTS = [1, 2, 3, 4, 6, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 135, 150]
CLASSES = 6
MAX_LOW = 0.98  # cap on the summed lower-bin probability of a class at a cycle (illumina.maxLow)
NOCALL = 2  # the no-call value of a run without N calls (bcl2fastq's Q2) unless profile.tsv has nocall
# The substitution spectrum and base factors come from the lower bins whose
# mismatch rate is at least SPECTRUM_ERRORS times the sample's variant rate
# (so at least 95 % of their mismatches are sequencing errors).
SPECTRUM_ERRORS = 20


def read_tsv(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in f]


def run_bins(d):
    """The run's bins, measured (#39): (no-call value, lower bins, top bin).

    The values are those of cycle_quals.tsv's columns that have bases; the
    no-call value is the quality of the run's N calls (n_calls.tsv), which
    must be one value, the lowest, given to no called base; without N calls
    it is profile.tsv's nocall, else NOCALL."""
    cyc = read_tsv(os.path.join(d, "cycle_quals.tsv"))
    used = {}
    for r in cyc:
        for k, v in r.items():
            if k.startswith("Q") and int(v):
                used[int(k[1:])] = used.get(int(k[1:]), 0) + int(v)
    ncq = {}
    path = os.path.join(d, "n_calls.tsv")
    if os.path.exists(path):
        for r in read_tsv(path):
            ncq[int(r["phred"])] = ncq.get(int(r["phred"]), 0) + int(r["count"])
    if len(ncq) > 1:
        raise SystemExit(f"{d}: N calls have qualities {sorted(ncq)}; a binned profile needs one no-call value")
    if ncq:
        nocall = next(iter(ncq))
        if nocall != min(used) or used[nocall] != ncq[nocall]:
            raise SystemExit(f"{d}: the no-call quality Q{nocall} is not only on N calls (or not the lowest value)")
    else:
        prof = os.path.join(d, "profile.tsv")
        info = {r["key"]: r["value"] for r in read_tsv(prof)} if os.path.exists(prof) else {}
        nocall = int(info.get("nocall", NOCALL))
        if used and nocall >= min(used):
            raise SystemExit(f"{d}: no N calls, and the no-call value Q{nocall} is not below the measured values")
    top = max(used)
    lower = sorted(q for q in used if q not in (nocall, top))
    if not lower:
        raise SystemExit(f"{d}: quality values {sorted(used)}: no bin between the no-call value and the top bin")
    return nocall, lower, top


def read_latent(d):
    """The latent quality model of RESULTS_DIR/latent.tsv (fit_latent.py,
    #39), or None: per mate its scalars, level grid, context and GC
    shifts, no-call rates, copy probabilities, thresholds, failed tails and
    top cap, and the pair's Cholesky factor."""
    path = os.path.join(d, "latent.tsv")
    if not os.path.exists(path):
        return None
    m = {"bins": [], "pair_chol": [], 1: {}, 2: {}}
    for r in read_tsv(path):
        p, mate, i, v = r["param"], r["mate"], r["index"], r["value"]
        if p == "bins":
            m["bins"].append(int(v))
        elif p == "pair_chol":
            m["pair_chol"].append(float(v))
        elif p == "threshold":
            c, j = (int(x) for x in i.split(":"))
            th = m[int(mate)].setdefault("threshold", [])
            while len(th) <= c:
                th.append([])
            th[c].append(float(v))
        else:
            m[int(mate)].setdefault(p, []).append(float(v))
    return m


def solve(a, b):
    """Solve the square system a x = b (Gaussian elimination, partial pivoting)."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(m[r][i]))
        m[i], m[p] = m[p], m[i]
        for r in range(i + 1, n):
            f = m[r][i] / m[i][i]
            for c in range(i, n + 1):
                m[r][c] -= f * m[i][c]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][c] * x[c] for c in range(i + 1, n))) / m[i][i]
    return x


def hat(c, knots):
    """Piecewise-linear basis values at cycle c (linear extension past the ends)."""
    n = len(knots)
    v = [0.0] * n
    if c <= knots[0]:
        v[0] = 1.0
        return v
    for j in range(n - 1):
        if c <= knots[j + 1] or j == n - 2:
            t = (c - knots[j]) / (knots[j + 1] - knots[j])
            v[j], v[j + 1] = 1 - t, t
            return v
    return v


def interp(c, knots, vals):
    return sum(h * y for h, y in zip(hat(c, knots), vals))


def fit_curve(cycles, fracs, weights):
    n = len(KNOTS)
    ata = [[0.0] * n for _ in range(n)]
    atb = [0.0] * n
    for c, y, w in zip(cycles, fracs, weights):
        h = hat(c, KNOTS)
        for i in range(n):
            if h[i]:
                atb[i] += w * h[i] * y
                for j in range(n):
                    ata[i][j] += w * h[i] * h[j]
    # Knots no cycle reaches (those before the first cycle after a head,
    # #39) take the value of the first knot that one reaches; the model
    # draws the head's cycles from their own distributions.
    first = next(i for i in range(n) if ata[i][i])
    if first == 0:
        return solve(ata, atb)
    vals = solve([row[first:] for row in ata[first:]], atb[first:])
    return [vals[0]] * first + vals


M_FLOOR = 1e-300  # the least class multiplier of a bin (em)


def em(rows, lam, k_classes, iters=400, top=None):
    """Poisson-mixture EM over rows of (counts tuple, reads).

    log P(counts | k) = sum_b x_b log(m_kb lam_b) - m_kb lam_b - log x_b!;
    the last term is the same for every class, so the posteriors leave it
    out and the log-likelihood adds it once per row.

    The multipliers start on a log grid of overall quality from 0.2 to 20
    times the mean. Where reads are mostly lower bins (HiSeq X read 2 has
    about 60 lower-bin calls in 151) no read holds 20 times the mean, and
    the top class gets no read at double precision; the fit then starts
    again with the grid topped at the largest multiplier a read has (top).
    A class none of whose reads has a call in a bin at double precision (a
    rare bin, as HiSeq X's Q7, in the best class) keeps the multiplier
    M_FLOOR there, not 0, so that its log stays finite. The runs whose
    classes all get reads from the first grid and calls in every bin fit as
    before."""
    tot = sum(n for _, n in rows)
    nb = len(lam)
    # initialise multipliers on a log grid of overall quality
    w = [1.0 / k_classes] * k_classes
    if top is None:
        m = [[0.2 * 100 ** (i / (k_classes - 1)) for _ in lam] for i in range(k_classes)]
    else:
        m = [[0.2 * (top / 0.2) ** (i / (k_classes - 1)) for _ in lam] for i in range(k_classes)]
    lfact = [sum(math.lgamma(x + 1) for x in counts) for counts, _ in rows]
    ll = None
    for _ in range(iters):
        a = [[math.log(m[k][b] * lam[b]) for b in range(nb)] for k in range(k_classes)]
        c0 = [math.log(w[k]) - sum(m[k][b] * lam[b] for b in range(nb)) for k in range(k_classes)]
        sw = [0.0] * k_classes
        sn = [[0.0] * nb for _ in range(k_classes)]
        ll = 0.0
        for (counts, n), lf in zip(rows, lfact):
            lp = [c0[k] + sum(x * y for x, y in zip(counts, a[k])) for k in range(k_classes)]
            mx = max(lp)
            e = [math.exp(v - mx) for v in lp]
            s = sum(e)
            ll += n * (mx + math.log(s) - lf)
            for k in range(k_classes):
                r = n * e[k] / s
                sw[k] += r
                snk = sn[k]
                for b, x in enumerate(counts):
                    if x:
                        snk[b] += r * x
        w = [s / tot for s in sw]
        if not all(w):
            if top is not None:
                raise SystemExit(f"read classes: a class gets no read even with the grid topped at {top:.3g} times the mean")
            top = max(sum(counts) for counts, _ in rows) / sum(lam)
            print(f"read classes: class {w.index(0.0)} of the first grid gets no read; grid topped at {top:.3g} times the mean", file=sys.stderr)
            return em(rows, lam, k_classes, iters, top)
        m = [[max(sn[k][b] / (sw[k] * lam[b]), M_FLOOR) if sw[k] else m[k][b] for b in range(nb)] for k in range(k_classes)]
    order = sorted(range(k_classes), key=lambda k: sum(m[k]))
    return [w[k] for k in order], [m[k] for k in order], ll


def class_target(m_k, curves, c):
    """Per-class lower-bin probabilities at cycle index c, capped as in the Go model."""
    v = [m * cv[c] for m, cv in zip(m_k, curves)]
    s = sum(v)
    if s > MAX_LOW:
        v = [x * MAX_LOW / s for x in v]
    return v


def self_transition(w, m, curves, rho, head=0):
    """Model P(b at c+1 | b at c) for the lower bins, pooled over cycles
    from the first cycle after the head (0-based cycle head, which is drawn
    afresh) on.

    With stickiness rho_b a cycle keeps a lower bin b with probability rho_b
    and otherwise draws from nu(b) = pi(b) (1 - rho_b) / (1 - sum rho pi),
    which keeps the per-cycle distribution pi.
    """
    nb = len(curves)
    L = len(curves[0])
    num, den = [0.0] * nb, [0.0] * nb
    for k, wk in enumerate(w):
        for c in range(head, L - 1):
            p0 = class_target(m[k], curves, c)
            p1 = class_target(m[k], curves, c + 1)
            z = 1
            for i in range(nb):
                z -= rho[i] * p1[i]
            for i in range(nb):
                nu = p1[i] * (1 - rho[i]) / z
                num[i] += wk * p0[i] * (rho[i] + (1 - rho[i]) * nu)
                den[i] += wk * p0[i]
    return [num[i] / den[i] for i in range(nb)]


def fit_stickiness(w, m, curves, real, head=0):
    nb = len(curves)
    rho = [0.0] * nb
    for _ in range(4):
        for i in range(nb):
            lo, hi = 0.0, 0.9
            for _ in range(40):
                mid = (lo + hi) / 2
                r = rho[:]
                r[i] = mid
                if self_transition(w, m, curves, r, head)[i] < real[i]:
                    lo = mid
                else:
                    hi = mid
            rho[i] = (lo + hi) / 2
    return rho


# The grid of tau of fit_error; a negative tau is a rate that grows ever
# faster along the read (convex), as Q25 does in some runs (#35).
TAUS = [2, 3, 5, 7, 10, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200, 300] + [-t for t in (20, 30, 40, 50, 60, 80, 100, 150, 200, 300)]


def fit_error(rows_by_cycle):
    """Fit e(c) = A + B exp(-(c-1)/tau) to (cycle, aligned, rate) rows."""
    best = None
    for tau in TAUS:
        ata = [[0.0, 0.0], [0.0, 0.0]]
        atb = [0.0, 0.0]
        for c, n, y in rows_by_cycle:
            x = [1.0, math.exp(-(c - 1) / tau)]
            for i in range(2):
                atb[i] += n * x[i] * y
                for j in range(2):
                    ata[i][j] += n * x[i] * x[j]
        a, b = solve(ata, atb)
        # binomial deviance of the fit
        dev = 0.0
        for c, n, y in rows_by_cycle:
            p = min(max(a + b * math.exp(-(c - 1) / tau), 1e-9), 1 - 1e-9)
            k = y * n
            dev -= k * math.log(p) + (n - k) * math.log(1 - p)
        if best is None or dev < best[0]:
            best = (dev, tau, a, b)
    return best[1:]


# Sequence context (#35): the called bases two before, one before, at and one
# after a cycle, A, C, G, T only; index = 64 b(-2) + 16 b(-1) + 4 b(0) + b(+1).
BASES = "ACGT"
CONTEXTS = [a + b + c + e for a in BASES for b in BASES for c in BASES for e in BASES]
# Shrinkage of a context factor towards that of the shorter context
# (prev, base, next), and of that towards the base's: a pseudo-count of
# CONTEXT_PRIOR expected calls.
CONTEXT_PRIOR = 20.0


def fit_context(d, out, lower):
    """Per mate, read class and lower bin, the factor of each 4-base context.

    From context_classes.tsv (illumina_stats.py context): within the reads
    of a class, the calls of a bin in context x over their expected number
    without a context effect, shrunk towards the factor of the 3-base context
    and of the base, then normalised so that the factors average to 1 over
    the mate's context frequencies (so the per-cycle fractions and class
    levels are unchanged for reads of the sample's composition).
    """
    rows = read_tsv(os.path.join(d, "context_classes.tsv"))
    nb = len(lower)
    freq = {}  # (mate, ctx) -> bases
    cell = {}  # (mate, class, ctx) -> [n per lower bin..., expected per lower bin...]
    for r in rows:
        x = r["prev2"] + r["prev"] + r["base"] + r["next"]
        if any(b not in BASES for b in x):
            continue
        m, k = r["mate"], int(r["class"])
        freq[(m, x)] = freq.get((m, x), 0) + int(r["bases"])
        v = cell.setdefault((m, k, x), [0] * nb + [0.0] * nb)
        for i, q in enumerate(lower):
            v[i] += int(r[f"n_Q{q}"])
            v[nb + i] += float(r[f"exp_Q{q}"])
    zero = [0] * (2 * nb)
    factors = {}
    for mate in ("1", "2"):
        tot = sum(freq.get((mate, x), 0) for x in CONTEXTS)
        pi = {x: freq.get((mate, x), 0) / tot for x in CONTEXTS}
        for k in range(CLASSES):
            for i, q in enumerate(lower):
                o = {x: cell.get((mate, k, x), zero)[i] for x in CONTEXTS}
                e = {x: cell.get((mate, k, x), zero)[nb + i] for x in CONTEXTS}
                def pooled(key):
                    po, pe = {}, {}
                    for x in CONTEXTS:
                        po[key(x)] = po.get(key(x), 0) + o[x]
                        pe[key(x)] = pe.get(key(x), 0) + e[x]
                    return po, pe
                o1, e1 = pooled(lambda x: x[2])
                f1 = {b: o1[b] / e1[b] if e1[b] else 1.0 for b in o1}
                o3, e3 = pooled(lambda x: x[1:])
                f3 = {y: (o3[y] + CONTEXT_PRIOR * f1[y[1]]) / (e3[y] + CONTEXT_PRIOR) for y in o3}
                f4 = {x: (o[x] + CONTEXT_PRIOR * f3[x[1:]]) / (e[x] + CONTEXT_PRIOR) for x in CONTEXTS}
                z = sum(pi[x] * f4[x] for x in CONTEXTS)
                for x in CONTEXTS:
                    factors[(mate, k, q, x)] = f4[x] / z
                    out.append((f"context_q{q}", mate, f"{k}:{x}", f4[x] / z))
    tot = sum(freq.values())
    for x in CONTEXTS:
        out.append(("context_freq", "both", x, sum(freq.get((m, x), 0) for m in ("1", "2")) / tot))
    return factors


RAKE_ITERS = 200


def fit_pairs(d, out):
    """The joint class weights of the mates (pair_classes.tsv), raked to the
    per-mate class weights fitted above; None without pair_classes.tsv."""
    path = os.path.join(d, "pair_classes.tsv")
    if not os.path.exists(path):
        return None
    w = {m: [v for p, mate, _, v in out if p == "class_weight" and mate == m] for m in ("1", "2")}
    W = [[0.0] * CLASSES for _ in range(CLASSES)]
    for r in read_tsv(path):
        W[int(r["class_r1"])][int(r["class_r2"])] = float(r["weight"])
    for _ in range(RAKE_ITERS):
        for i in range(CLASSES):
            s = sum(W[i])
            W[i] = [v * w["1"][i] / s for v in W[i]]
        for j in range(CLASSES):
            s = sum(W[i][j] for i in range(CLASSES))
            for i in range(CLASSES):
                W[i][j] *= w["2"][j] / s
    worst = max(abs(sum(W[i][j] for i in range(CLASSES)) - w["2"][j]) for j in range(CLASSES))
    worst = max([worst] + [abs(sum(W[i]) - w["1"][i]) for i in range(CLASSES)])
    print(f"pairs: raked joint class weights, largest margin error {worst:.2g}", file=sys.stderr)
    for i in range(CLASSES):
        for j in range(CLASSES):
            out.append(("class_pair", "pair", f"{i}:{j}", W[i][j]))
    return W


def context_summary(d, lower):
    """Measured quality by called base, by preceding and called base, and
    after GG (context_quals.tsv), per mate and pooled over cycles: bases,
    mean Phred and the probability of each lower bin with binomial standard
    errors. Written to context_summary.tsv."""
    rows = read_tsv(os.path.join(d, "context_quals.tsv"))
    qcols = [c for c in rows[0] if c.startswith("Q")]
    groups = [
        ("base", lambda r: r["base"]),
        ("prev+base", lambda r: r["prev"] + r["base"]),
        ("base+next", lambda r: r["base"] + r["next"]),
        ("prev2+prev+base", lambda r: r["prev2"] + r["prev"] + r["base"]),
    ]
    table = []
    for mate in ("1", "2"):
        mrows = [r for r in rows if r["mate"] == mate]
        for name, key in groups:
            agg = {}
            for r in mrows:
                x = key(r)
                if any(b not in BASES for b in x):
                    continue
                a = agg.setdefault(x, {c: 0 for c in qcols})
                for c in qcols:
                    a[c] += int(r[c])
            for x in sorted(agg):
                if name == "prev2+prev+base" and x[:2] != "GG":
                    continue
                a = agg[x]
                n = sum(a.values())
                mq = sum(int(c[1:]) * v for c, v in a.items()) / n
                row = [mate, name, x, n, f"{mq:.4f}"]
                for q in lower:
                    p = a.get(f"Q{q}", 0) / n
                    row += [f"{p:.6f}", f"{math.sqrt(p * (1 - p) / n):.2g}"]
                table.append(row)
    with open(os.path.join(d, "context_summary.tsv"), "w", encoding="ascii") as f:
        f.write("mate\tcontext\tbases_called\tbases\tmean_q" + "".join(f"\tp_q{q}\tse_q{q}" for q in lower) + "\n")
        for r in table:
            f.write("\t".join(str(v) for v in r) + "\n")


def head_cycles(rows, top):
    """The head of one mate's rows of cycle_quals.tsv: the number of
    leading cycles at which the top value is never written (#39; as
    illumina_stats.py head_length). HiSeq X writes no Q42 in cycles 1-5
    (seven runs; cycle 1 is at most Q32 in all but about 1 read in
    100,000); NovaSeq 6000 has no head. The model draws the head cycles
    from their measured
    distributions (QualityParams.Head), whatever the read's class and
    context; the curves, read classes, stickiness and context factors are
    fitted to the cycles after it."""
    h = 0
    for r in sorted(rows, key=lambda r: int(r["cycle"])):
        if int(r.get(f"Q{top}") or 0):
            break
        h += 1
    return h


def main(d, go_path=None):
    cyc = read_tsv(os.path.join(d, "cycle_quals.tsv"))
    # a latent profile (#39) has no read classes, which read_composition.tsv
    # is for
    latent_run = os.path.exists(os.path.join(d, "latent.tsv"))
    comp = [] if latent_run else read_tsv(os.path.join(d, "read_composition.tsv"))
    errq = read_tsv(os.path.join(d, "errors_quality.tsv"))
    errc = read_tsv(os.path.join(d, "errors_cycle.tsv"))
    subs = read_tsv(os.path.join(d, "substitutions.tsv"))
    fq = read_tsv(os.path.join(d, "fastq_summary.tsv"))
    trans = read_tsv(os.path.join(d, "transitions.tsv"))
    nocall, lower, top = run_bins(d)
    nb = len(lower)
    print(f"bins: no-call Q{nocall}, lower {', '.join(f'Q{q}' for q in lower)}, top Q{top}", file=sys.stderr)
    out = []  # (param, mate, index, value)
    latent = read_latent(d)
    if latent is not None:
        if latent["bins"] != [nocall] + lower + [top]:
            raise SystemExit(f"{d}: latent.tsv's values {latent['bins']} are not the run's {[nocall] + lower + [top]}")
        print("quality model: latent (latent.tsv); no read classes", file=sys.stderr)

    for mate in ("1", "2") if latent is None else ():
        rows = [r for r in cyc if r["mate"] == mate]
        L = max(int(r["cycle"]) for r in rows)
        H = head_cycles(rows, top)
        if H >= L - 1:
            raise SystemExit(f"{d}: mate {mate}: the top value Q{top} first appears at cycle {H + 1} of {L}")
        body = [r for r in rows if H < int(r["cycle"]) < L]
        last = [r for r in rows if int(r["cycle"]) == L][0]
        if H:
            print(f"mate {mate}: head of {H} cycles without Q{top}, drawn from their measured distributions", file=sys.stderr)
            out.append(("head_cycles", mate, 0, H))
            for r in sorted(rows, key=lambda r: int(r["cycle"]))[:H]:
                for q in [nocall] + lower + [top]:
                    out.append((f"head_q{q}", mate, int(r["cycle"]), int(r.get(f"Q{q}") or 0) / int(r["bases"])))
        lam, curves = [], []
        for q in lower:
            col = f"Q{q}"
            cs = [int(r["cycle"]) for r in body]
            fr = [int(r.get(col) or 0) / int(r["bases"]) for r in body]
            wt = [int(r["bases"]) for r in body]
            vals = fit_curve(cs, fr, wt)
            for i, v in enumerate(vals):
                out.append((f"low_q{q}", mate, KNOTS[i], v))
            fl = int(last.get(col) or 0) / int(last["bases"])
            final = fl / interp(L, KNOTS, vals)
            out.append((f"final_factor_q{q}", mate, L, final))
            curves.append([interp(c, KNOTS, vals) for c in range(1, L)] + [final * interp(L, KNOTS, vals)])
            # the mean count per read (the reads' sum of the per-cycle
            # fractions; so for pooled runs of different lengths, #36)
            # after the head, as read_composition.tsv counts them
            lam.append(sum(int(r.get(col) or 0) for r in rows if int(r["cycle"]) > H) / max(int(r["bases"]) for r in rows))
        crow = {}
        for r in comp:
            if r["mate"] != mate:
                continue
            k = tuple(int(r.get(f"n_Q{q}") or 0) for q in lower)
            crow[k] = crow.get(k, 0) + int(r["reads"])
        w, m, ll = em(sorted(crow.items()), lam, CLASSES)
        npar = CLASSES * (nb + 1) - 1
        nreads = sum(crow.values())
        print(f"mate {mate}: {CLASSES} classes, log-likelihood {ll:.1f}, BIC {npar * math.log(nreads) - 2 * ll:.1f}", file=sys.stderr)
        for i, q in enumerate(lower):
            out.append((f"class_lambda_q{q}", mate, 0, lam[i]))
        for k in range(CLASSES):
            out.append(("class_weight", mate, k, w[k]))
            for i, q in enumerate(lower):
                out.append((f"class_mult_q{q}", mate, k, m[k][i]))
        # measured P(b at c+1 | b at c), pooled over the cycles c after the
        # head (cycle H + 1, the first after it, is drawn afresh)
        same, frm = [0] * nb, [0] * nb
        for r in trans:
            if r["mate"] != mate or int(r["cycle"]) <= H:
                continue
            a, b, n = int(r["from"]), int(r["to"]), int(r["count"])
            for i, q in enumerate(lower):
                if a == q:
                    frm[i] += n
                    same[i] += n * (b == q)
        real = [same[i] / frm[i] for i in range(nb)]
        rho = fit_stickiness(w, m, curves, real, H)
        for i, q in enumerate(lower):
            out.append((f"stick_q{q}", mate, 0, rho[i]))
        model = self_transition(w, m, curves, rho, H)
        for i, q in enumerate(lower):
            print(f"mate {mate}: P(Q{q}|Q{q}) measured {real[i]:.4f}, model {model[i]:.4f}", file=sys.stderr)

    # no-calls: N bases per base, pooled over mates
    ncalls = sum(int(r["value"]) for r in fq if r["key"] == "n_calls")
    bases = sum(int(r["value"]) for r in fq if r["key"] == "bases")
    out.append(("nocall_rate", "both", 0, ncalls / bases))

    # errors
    both = {int(r["phred"]): r for r in errq if r["mate"] == "both"}
    qtop = both[top]
    etop = int(qtop["overlap_errors"]) / int(qtop["overlap_bases"])
    variant = int(qtop["mismatches"]) / int(qtop["aligned"]) - etop
    out.append(("variant_rate", "both", 0, variant))
    out.append((f"error_q{top}", "both", 0, etop))
    for q in lower:
        agg = {}
        for r in errc:
            if int(r["phred"]) != q:
                continue
            c = int(r["cycle"])
            a = agg.setdefault(c, [0, 0])
            a[0] += int(r["aligned"])
            a[1] += int(r["mismatches"])
        rows = [(c, a, max(k / a - variant, 0)) for c, (a, k) in sorted(agg.items()) if a]
        tau, a, b = fit_error(rows)
        out.append((f"error_q{q}_late", "both", 0, a))
        out.append((f"error_q{q}_early_excess", "both", 0, b))
        out.append((f"error_q{q}_tau", "both", 0, tau))

    # Substitution spectrum, from the mismatches of the lower bins that are
    # nearly all sequencing errors (NovaSeq 6000's Q11: about 99 %) less the
    # expected sample variants, whose spectrum is that of the top bin's
    # mismatches scaled to the variant share of the top bin's rate.
    spec = [q for q in lower if q in both and int(both[q]["mismatches"]) / int(both[q]["aligned"]) >= SPECTRUM_ERRORS * variant]
    if not spec:
        raise SystemExit(f"{d}: no lower bin has a mismatch rate {SPECTRUM_ERRORS} times the variant rate {variant:.3g}")
    print(f"substitution spectrum from {', '.join(f'Q{q}' for q in spec)}", file=sys.stderr)
    by = {(int(r["phred"]), r["ref"]): r for r in subs}
    rawtop = int(qtop["mismatches"]) / int(qtop["aligned"])
    rate, total = {}, {}
    for x in "ACGT":
        rt = by[(top, x)]
        alow = sum(int(by[(q, x)]["aligned"]) for q in spec)
        atop = int(rt["aligned"])
        cnt = {}
        for y in "ACGT":
            if y == x:
                continue
            v = alow * int(rt["to_" + y]) / atop * variant / rawtop
            cnt[y] = max(sum(int(by[(q, x)]["to_" + y]) for q in spec) - v, 0)
        total[x] = sum(cnt.values())
        rate[x] = total[x] / alow
        for y, c in cnt.items():
            out.append(("sub_matrix", x, y, c / total[x]))
    # Per-base factors, normalised to mean 1 over the human genome's base
    # composition (GRCh38: A, T 29.5 %; C, G 20.5 %).
    comp = {"A": 0.295, "C": 0.205, "G": 0.205, "T": 0.295}
    mean = sum(comp[x] * rate[x] for x in "ACGT")
    for x in "ACGT":
        out.append(("base_factor", x, 0, rate[x] / mean))

    if latent is None:
        fit_pairs(d, out)
        have_context = os.path.exists(os.path.join(d, "context_classes.tsv"))
        if have_context:
            fit_context(d, out, lower)
            context_summary(d, lower)
        elif go_path:
            raise SystemExit("context_classes.tsv missing: run illumina_stats.py context first")

    with open(os.path.join(d, "fit.tsv"), "w", encoding="ascii") as f:
        f.write("param\tmate\tindex\tvalue\n")
        for p, mate, i, v in out:
            f.write(f"{p}\t{mate}\t{i}\t{v:.6g}\n")
    if go_path:
        info = read_profile(d, lower)
        with open(go_path, "w", encoding="ascii") as f:
            f.write(go_source(out, info, (nocall, lower, top), latent))


def read_profile(d, lower):
    """The run description of RESULTS_DIR/profile.tsv (written by
    illumina_calibrate.sh) and the headline statistics of the measured reads
    (fastq_summary.tsv, sam_summary.tsv)."""
    path = os.path.join(d, "profile.tsv")
    if not os.path.exists(path):
        raise SystemExit(f"{path} missing: illumina_calibrate.sh writes it (name, accession, ...)")
    info = {r["key"]: r["value"] for r in read_tsv(path)}
    for k in ("name", "accession", "instrument", "center", "library", "study", "pairs"):
        if k not in info:
            raise SystemExit(f"{path}: no {k}")
    # A pooled profile (several runs, illumina_calibrate.sh): the runs' ENA
    # metadata, one row per run.
    info["runs"] = []
    if "pairs_per_run" in info:  # a single run's profile may have an id too
        info["runs"] = read_tsv(os.path.join(d, "profile_runs.tsv"))
    fq = {(r["mate"], r["key"]): r["value"] for r in read_tsv(os.path.join(d, "fastq_summary.tsv"))}
    sam = {r["key"]: r["value"] for r in read_tsv(os.path.join(d, "sam_summary.tsv"))}
    info["stats"] = {
        "MeanQ": [float(fq[(m, "mean_q")]) for m in "12"],
        "FracQ30": [float(fq[(m, "frac_ge_q30")]) for m in "12"],
        "FracLower": [[float(fq.get((m, f"frac_Q{q}"), 0)) for m in "12"] for q in lower],
        "ReadLength": int(fq[("1", "max_length")]),
        "InsertMedian": float(sam["insert_median"]),
        "InsertMean": float(sam.get("insert_core_mean", sam["insert_mean"])),
        "InsertSD": float(sam.get("insert_core_sd", sam["insert_sd"])),
    }
    return info


def go_quote(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def round5(x):
    """x rounded to the nearest multiple of 5 (the insert-size defaults)."""
    return int(5 * math.floor(x / 5 + 0.5))


def go_floats(vals, per=8, indent="\t\t\t"):
    """Go float literals, per to a line (inf for infinities)."""
    def lit(v):
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return repr(float(f"{v:.6g}"))
    return [indent + ", ".join(lit(v) for v in vals[j:j + per]) + "," for j in range(0, len(vals), per)]


def latent_source(latent, mate, gobins):
    """A mate's QualityParams with the latent model (latent.go) as Go."""
    m = latent[int(mate)]
    one = lambda k: repr(float(f"{m[k][0]:.6g}"))
    lines = [
        f"	Read{mate}: QualityParams{{",
        f"		Bins: {gobins},",
        "		Latent: &LatentQuality{",
        "			Level: []float64{",
    ]
    lines += go_floats(m["level"], indent="\t\t\t\t")
    lines += [
        "			},",
        f"			LevelScale: {one('level_scale')}, Slope: {one('slope')}, SlopeCorr: {one('slope_corr')},",
        f"			AR: {one('ar')}, ARVar: {one('ar_var')}, Noise: {one('noise')},",
        "			Context: []float64{",
    ]
    lines += go_floats(m["context"], indent="\t\t\t\t")
    lines += ["			},", "			GCShift: []float64{"]
    lines += go_floats(m["gc_shift"], indent="\t\t\t\t")
    lines += ["			},", "			NoCall: []float64{"]
    lines += go_floats(m["nocall"], indent="\t\t\t\t")
    lines += ["			},", "			Copy: []float64{"]
    lines += go_floats(m["copy"], indent="\t\t\t\t")
    lines += ["			},", "			Thresholds: [][]float64{"]
    for c, t in enumerate(m["threshold"]):
        body = go_floats(t, per=len(t), indent="")[0] if t else ""
        lines.append("				{" + body.rstrip(",") + f"}}, // cycle {c + 1}")
    lines += ["			},"]
    if m.get("top_cap", [0])[0] > 0:
        lines += [f"			TopCap: {one('top_cap')},"]
    if m.get("tail_rate", [0])[0] > 0:
        lines += [f"			TailRate: {one('tail_rate')},", "			TailStart: []float64{"]
        lines += go_floats(m["tail_start"], indent="\t\t\t\t")
        lines += ["			},"]
    lines += ["		},", "	},"]
    return lines


def go_source(out, info, bins, latent=None):
    """Render the fitted parameters of one run as a Go file holding its
    Profile (internal/genomics/illumina/profile_<accession>.go); with a
    latent model (read_latent), its qualities are the latent model's."""
    nocall, lower, top = bins
    P = {}
    for p, mate, i, v in out:
        P[(p, str(mate), str(i))] = float(f"{v:.6g}")

    def g(p, mate="both", i="0"):
        return repr(P[(p, str(mate), str(i))])

    acc = info["accession"]
    st = info["stats"]
    L = st["ReadLength"]
    sfx = info.get("id", acc).upper()
    runs = info["runs"]
    gobins = "[]byte{" + ", ".join(str(q) for q in [nocall] + lower + [top]) + "}"
    if runs:
        about = [
            f"// profile{sfx} is fitted to {int(info['pairs']):,} read pairs pooled from {len(runs)} {info['instrument']}",
            f"// runs (human WGS), the first {int(info['pairs_per_run']):,} pairs of each of ENA runs",
            f"// {', '.join(r['accession'] for r in runs)} (#36); see",
        ]
    else:
        about = [
            f"// profile{sfx} is fitted to the first {int(info['pairs']):,} read pairs (2x{L}) of ENA",
            f"// run {acc} ({info['instrument']}, human WGS); see",
        ]
    if info.get("sampling"):
        # #39: reads not the run's first pairs (illumina_sample_cram.sh)
        about[0] = about[0].replace("the first ", "")
        about[1] = about[1].replace("the first ", "")
        about[-1] = about[-1].removesuffix("; see") + ":"
        about += ["// " + l for l in textwrap.wrap(f"{info['sampling']}; see", 72, break_long_words=False, break_on_hyphens=False)]
    lines = [
        "// Code generated by scripts/acceptance/calibrate/illumina/fit_illumina.py; DO NOT EDIT.",
        "",
        "package illumina",
        "",
        'import "github.com/scttfrdmn/phantom-science/pkg/types"',
        "",
    ] + about + [
        "// scripts/acceptance/illumina_calibrate.sh and the measured tables in",
        f"// {info.get('results', 'scripts/acceptance/calibrate/illumina/results')}.",
        f"var profile{sfx} = Profile{{",
        f"	Name: {go_quote(info['name'])},",
        "	Run: RunInfo{",
        f"		Accession: {go_quote(acc)}, Study: {go_quote(info['study'])},",
        f"		Instrument: {go_quote(info['instrument'])},",
        f"		Center: {go_quote(info['center'])},",
        f"		Library: {go_quote(info['library'])},",
        f"		ReadLength: {L}, Pairs: {int(info['pairs'])},",
        "	},",
    ]
    if runs:
        lines.append("	Runs: []RunInfo{")
        for r in runs:
            lines += [
                "		{",
                f"			Accession: {go_quote(r['accession'])}, Study: {go_quote(r['study'])},",
                f"			Instrument: {go_quote(r['instrument'])},",
                f"			Center: {go_quote(r['center'])},",
                f"			Library: {go_quote(r['library'])},",
                f"			ReadLength: {max(int(x) for x in r['read_length'].split(','))}, Pairs: {int(r['pairs'])},",
                "		},",
            ]
        lines.append("	},")
    lines += [
        "	Stats: RunStats{",
        f"		MeanQ: [2]float64{{{st['MeanQ'][0]:.4g}, {st['MeanQ'][1]:.4g}}}, FracQ30: [2]float64{{{st['FracQ30'][0]:.4g}, {st['FracQ30'][1]:.4g}}},",
        "		FracLower: [][2]float64{" + ", ".join(f"{{{v[0]:.4g}, {v[1]:.4g}}}" for v in st["FracLower"]) + "},",
        f"		InsertMedian: {st['InsertMedian']:.6g}, InsertMean: {st['InsertMean']:.6g}, InsertSD: {st['InsertSD']:.6g},",
        "	},",
    ]
    for mate in ("1", "2") if latent is not None else ():
        lines += latent_source(latent, mate, gobins)
    if latent is not None:
        tails = ", Tails: true" if any(latent[m].get("tail_rate", [0])[0] > 0 for m in (1, 2)) else ""
        lines.append("	Pairs: PairParams{Latent: &LatentPair{Chol: [10]float64{" + ", ".join(repr(float(f"{v:.10g}")) for v in latent["pair_chol"]) + "}" + tails + "}},")
    for mate in ("1", "2") if latent is None else ():
        final = [i for (p, m, i) in P if p == f"final_factor_q{lower[0]}" and m == mate][0]
        lines.append(f"	Read{mate}: QualityParams{{")
        lines.append(f"		Bins: {gobins},")
        if ("head_cycles", mate, "0") in P:
            lines.append("		Head: [][]float64{")
            for c in range(1, int(P[("head_cycles", mate, "0")]) + 1):
                lines.append("			{" + ", ".join(g(f"head_q{q}", mate, c) for q in [nocall] + lower + [top]) + f"}}, // cycle {c}")
            lines.append("		},")
        lines.append("		Knots: []int{" + ", ".join(str(k) for k in KNOTS) + "},")
        lines.append("		Frac: [][]float64{")
        for q in lower:
            lines.append("			{" + ", ".join(g(f"low_q{q}", mate, k) for k in KNOTS) + f"}}, // Q{q}")
        lines.append("		},")
        lines.append("		Final: []float64{" + ", ".join(g(f"final_factor_q{q}", mate, final) for q in lower) + "},")
        lines.append("		Classes: []ReadClass{")
        for k in range(CLASSES):
            mult = ", ".join(g(f"class_mult_q{q}", mate, k) for q in lower)
            lines.append(f"			{{Weight: {g('class_weight', mate, k)}, Mult: []float64{{{mult}}}, Context: read{mate}Context{sfx}[{k}]}},")
        lines.append("		},")
        lines.append("		Stick: []float64{" + ", ".join(g(f"stick_q{q}", mate) for q in lower) + "},")
        lines.append(f"		NoCall: {g('nocall_rate')},")
        lines.append("	},")
    if ("class_pair", "pair", "0:0") in P:
        lines.append("	Pairs: PairParams{Joint: [][]float64{")
        for i in range(CLASSES):
            lines.append("		{" + ", ".join(g("class_pair", "pair", f"{i}:{j}") for j in range(CLASSES)) + "},")
        lines.append("	}},")
    early = lambda q: repr(float(f"{P[(f'error_q{q}_late', 'both', '0')] + P[(f'error_q{q}_early_excess', 'both', '0')]:.6g}"))
    lines += [
        "	Errors: ErrorParams{",
        f"		Bins: {gobins},",
        f"		Top:  {g(f'error_q{top}')},",
        "		Lower: []RateCurve{",
    ]
    for q in lower:
        lines.append(f"			{{Early: {early(q)}, Late: {g(f'error_q{q}_late')}, Tau: {g(f'error_q{q}_tau')}}}, // Q{q}")
    lines += [
        "		},",
        "		BaseFactor: [4]float64{" + ", ".join(g("base_factor", x) for x in "ACGT") + "},",
        "		Matrix: [4][4]float64{",
    ]
    for x in "ACGT":
        lines.append("			{" + ", ".join("0" if x == y else g("sub_matrix", x, y) for y in "ACGT") + f"}}, // {x}")
    lines += [
        "		},",
        "	},",
        "	// The measured insert sizes of proper pairs, lognormal, mean and SD",
        "	// rounded to 5.",
        f"	InsertSize: types.InsertSizeSpec{{Dist: types.InsertSizeLognormal, Mean: {round5(st['InsertMean'])}, SD: {round5(st['InsertSD'])}}},",
    ]
    if latent is not None:
        # the latent model's context shifts are its own (no class factors,
        # so no context frequencies to average them over)
        return "\n".join(lines + ["}", ""])
    lines += [
        f"	freq: &contextFreq{sfx},",
        "}",
        "",
    ]
    lines += context_source(out, sfx, lower)
    return "\n".join(lines)


def context_source(out, sfx, lower):
    """The context frequencies and factors (fit_context) as Go source."""
    C = {}
    for p, mate, i, v in out:
        if p.startswith("context_"):
            C[(p, str(mate), str(i))] = v

    def row(vals):
        # 8 values per line
        return ["		" + ", ".join(f"{v:.4g}" for v in vals[j : j + 8]) + "," for j in range(0, len(vals), 8)]

    names = ", ".join(f"Q{q}" for q in lower)
    lines = [
        f"// contextFreq{sfx} is the frequency of each 4-base context (index 64 b(-2) +",
        "// 16 b(-1) + 4 b(0) + b(+1), A, C, G, T = 0-3) in the measured reads, both",
        "// mates; the factors average to 1 over it.",
        f"var contextFreq{sfx} = [256]float64{{",
    ]
    lines += row([C[("context_freq", "both", x)] for x in CONTEXTS])
    lines += ["}", ""]
    for mate in ("1", "2"):
        lines.append(f"// read{mate}Context{sfx}[k] are the context factors of read {mate}'s class k: the")
        lines.append(f"// probabilities of the lower bins ({names}) at a cycle are multiplied by F of")
        lines.append("// the cycle's context.")
        lines.append(f"var read{mate}Context{sfx} = [...]*ContextFactors{{")
        for k in range(CLASSES):
            lines.append(f"	NewContextFactors(&contextFreq{sfx},")
            for q in lower:
                lines.append("		[256]float64{")
                lines += ["	" + l for l in row([C[(f"context_q{q}", mate, f"{k}:{x}")] for x in CONTEXTS])]
                lines.append("		}," if q != lower[-1] else "		}),")
        lines += ["}", ""]
    return lines


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--bins":
        nocall, lower, top = run_bins(sys.argv[2])
        print(",".join(str(q) for q in [nocall] + lower + [top]))
        sys.exit(0)
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
