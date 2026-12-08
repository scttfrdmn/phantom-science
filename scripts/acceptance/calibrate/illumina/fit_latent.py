#!/usr/bin/env python3
"""Fit the latent quality model (#39, #43) of internal/genomics/illumina
(latent.go) to a run's read pairs.

Usage:
  fit_latent.py RESULTS R1.fastq R2.fastq [PAIRS]

R1 and R2 are the run's (or pooled runs') reads 1 and 2, mates in the same
order; reads of the longest length L (both mates) are used, at most PAIRS
pairs (default all). Writes RESULTS/latent.tsv (param, mate, index, value:
the model, read by fit_illumina.py --latent into the run's Go profile) and
RESULTS/latent_fit.tsv (the statistics the fit matches, the run's and the
model's) and RESULTS/latent_reads.tsv (of all pairs: per mate, the reads' 4-base
context counts, index 64 b0 + 16 b1 + 4 b2 + b3 over A, C, G, T, and the
reads in each GC bin, -1 for none: what the Go tests draw human-like bases
from; and the reads by their number of calls below the top value after the
head, the leading cycles that never write it). Needs numpy (the
simulation is vectorised).

The model of one mate (see latent.go): a read draws a standard normal level
g and slope h, and at 0-based cycle c has the latent quality

  z(c) = a U(g) + b h c/100 + x(c) + e(c) + delta(context(c)) + gamma(GC),

x an AR(1) (coefficient phi, variance vx), e white noise (variance ve),
delta a shift by the cycle's 4-base context (two bases before, the base,
one after; 625 extended contexts as contextAt), gamma a shift of the whole
read by its GC bin (floor(20 gc / acgt) of its A, C, G and T, at most 19,
as latentGCBin). (g1, h1, g2, h2) of a pair are standard normal with a
correlation matrix (its Cholesky factor). A cycle draws one uniform: a
no-call (the cycle's rate) first, else the previous value again (Copy, by
that value, if the cycle writes it, its interval between the thresholds
not empty, as latent.go's writes, and writes the same top value as the
cycle before), else z cut at the cycle's thresholds over the values above
the no-call. While the thresholds are set to a
cycle's shares, the cycle writes the values of its run's: a value's share
left to z after the copies is at least WRITE_FLOOR, so that every value of
the run's keeps an interval. A failed read ends in no-calls: its last
TAIL_LEN or more cycles (latent.go's TailRate and TailStart, measured per
mate; the mates share one uniform). The pairs with a failed mate are left
out of the rest of the fit, and of latent_fit.tsv's statistics. The reads
of the lowest levels (g below the mate's top cap, TopCap of them) never
write the top value: where z gives it they have the highest value below it
that the cycle writes; the top value's threshold is set among the other
reads.

The fit (indirect inference): the values' normal scores (each value at a
cycle replaced by the standard normal quantile of the middle of its share
there) of the run's reads give the statistics to match: the correlations of
cycles 1, 2, 3, 5, 10, 20 and 40 apart, the SD of a read's mean score and of
its slope and their correlation, the correlations of the residual after
both at lags 1, 2, 3 and 5, per mate, and the mates' correlations of
their mean scores and slopes. Reads are simulated with the model (cycle by cycle,
the thresholds set among the reads that take z so that each cycle's values
are the run's), the same statistics measured, and the scalar parameters
moved by Gauss-Newton steps on a finite-difference Jacobian (an iteration
whose largest statistic error is more than BACKTRACK times the best's goes
back to the best iterate, with a new Jacobian and half the step); between steps
U is moved to match the quantiles of the reads' mean scores (and, above
the levels of the reads with at most LOW_K calls below the top value, the
shares of those reads: every call of the top value has one score, so the
mean scores cannot tell a read just above its threshold, which dips below
it now and then, from one far above), Copy to match
P(same value at the next cycle | value), the top cap to match the share of
reads without the top value, delta to match the mean score by
context and gamma the mean read score by GC bin (bins of fewer than
GC_MIN_READS reads take the nearest fitted bin's). The iterate whose
largest statistic error is smallest is kept, and its final thresholds are
set from FINAL_READS simulated reads (at least the measured reads).
"""

import copy
import math
import os
import sys
from statistics import NormalDist

try:
    import numpy as np
except ImportError:
    raise SystemExit("fit_latent.py needs numpy (pip install numpy)")

GRID = np.arange(-4.0, 4.0 + 1e-9, 0.25)  # latent.go LatentGridMin, LatentGridStep
LAGS = (1, 2, 3, 5, 10, 20, 40)
RLAGS = (1, 2, 3, 5)
QUANTS = (0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)
HEAD = 5  # cycles left out of the read statistics (their values are few)
SEED = 39
ITERATIONS = 12
FIT_PAIRS = 20000  # simulated pairs per evaluation in the fit
FINAL_READS = 800000  # simulated reads (at least the measured) for the final thresholds
GC_BINS = 20  # latent.go LatentGCBins
GC_MIN_READS = 300  # measured reads of a GC bin for its shift to be fitted
LOW_Q = 20  # the low values whose runs latent_fit.tsv reports (below Q20, as cmd/run_e2e_tests)
LOW_K = 10  # the level's upper tail: reads with at most this many calls below the top value
WRITE_FLOOR = 1e-4  # least share left to z of a value the cycle writes
BACKTRACK = 1.25  # an iteration this much worse than the best goes back to it
TAIL_LEN = 5  # a failed read ends in this many or more no-calls (latent.go's tails)
TAIL_MIN, TAIL_MAX = 0.005, 0.5  # the shares of such reads that place it
SYM = np.full(256, 4, np.int64)
for _i, _b in enumerate(b"ACGT"):
    SYM[_b] = _i
    SYM[_b + 32] = _i
_nd = NormalDist()
GQ = np.linspace(-6, 6, 2401)
GW = np.exp(-GQ * GQ / 2)
GW /= GW.sum()


def ppf(p):
    return np.vectorize(_nd.inv_cdf)(np.clip(p, 1e-9, 1 - 1e-9))


def read_pairs(p1, p2, limit):
    """The reads of the longest length of both mates: (seq1, qual1, seq2,
    qual2) as uint8 arrays, qualities as Phred."""
    def records(path):
        with open(path, "rb") as f:
            while True:
                h = f.readline()
                if not h:
                    return
                s = f.readline().rstrip(b"\n")
                f.readline()
                q = f.readline().rstrip(b"\n")
                yield s, q
    pairs = []
    for (s1, q1), (s2, q2) in zip(records(p1), records(p2)):
        pairs.append((s1, q1, s2, q2))
        if limit and len(pairs) >= limit:
            break
    L = max(max(len(p[1]), len(p[3])) for p in pairs)
    keep = [p for p in pairs if len(p[1]) == L and len(p[3]) == L]
    if len(keep) < 1000:
        raise SystemExit(f"only {len(keep)} pairs have both mates of {L} cycles")
    out = []
    for i in range(4):
        a = np.frombuffer(b"".join(p[i] for p in keep), np.uint8).reshape(len(keep), L)
        out.append(a.astype(np.int16) - 33 if i % 2 else a)
    return out, L


def contexts(S):
    sym = SYM[S]
    n, L = sym.shape
    pad = np.full((n, L + 3), 4, np.int64)
    pad[:, 2:L + 2] = sym
    return pad[:, 0:L] * 125 + pad[:, 1:L + 1] * 25 + pad[:, 2:L + 2] * 5 + pad[:, 3:L + 3]


def gc_bins(S):
    """Each read's GC bin (latentGCBin): floor(GC_BINS gc / acgt) in
    integers, at most GC_BINS - 1; -1 without A, C, G or T."""
    sym = SYM[S]
    gc = ((sym == 1) | (sym == 2)).sum(1)
    acgt = (sym < 4).sum(1)
    return np.where(acgt > 0, np.minimum(GC_BINS * gc // np.maximum(acgt, 1), GC_BINS - 1), -1)


def marginals(Q, vals):
    return np.stack([(Q == v).mean(0) for v in vals], 1)


def nscores(Q, vals, F):
    mid = np.cumsum(F, 1) - F / 2
    z = ppf(mid)
    return z[np.arange(Q.shape[1])[None, :], np.searchsorted(vals, Q)]


def read_stats(Z):
    ZZ = Z[:, HEAD:]
    Zc = ZZ - ZZ.mean(0)
    sd = Zc.std(0) + 1e-12
    lag = [np.mean((Zc[:, :-k] * Zc[:, k:]).mean(0) / (sd[:-k] * sd[k:])) for k in LAGS if k < ZZ.shape[1]]
    m = ZZ.mean(1)
    x = np.arange(ZZ.shape[1]) - (ZZ.shape[1] - 1) / 2
    s = (ZZ * x).sum(1) / (x * x).sum() * 100
    res = ZZ - m[:, None] - (s / 100)[:, None] * x
    rc = res - res.mean(0)
    rs = rc.std(0) + 1e-12
    rlag = [np.mean((rc[:, :-k] * rc[:, k:]).mean(0) / (rs[:-k] * rs[k:])) for k in RLAGS]
    return dict(lag=np.array(lag), msd=m.std(), ssd=s.std(), msc=np.corrcoef(m, s)[0, 1],
                rlag=np.array(rlag), q=np.quantile(m, QUANTS), m=m, s=s)


def all_stats(Z1, Z2):
    a, b = read_stats(Z1), read_stats(Z2)
    mate = np.array([np.corrcoef(a["m"], b["m"])[0, 1], np.corrcoef(a["s"], b["s"])[0, 1],
                     np.corrcoef(a["m"], b["s"])[0, 1], np.corrcoef(a["s"], b["m"])[0, 1]])
    return (a, b), mate


def low_runs(Q):
    """The runs of values below LOW_Q: their starts per 100 cycles and the
    mean of each read's longest."""
    low = Q < LOW_Q
    starts = low[:, 0].sum() + (low[:, 1:] & ~low[:, :-1]).sum()
    best = np.zeros(len(Q), np.int64)
    cur = np.zeros(len(Q), np.int64)
    for c in range(Q.shape[1]):
        cur = np.where(low[:, c], cur + 1, 0)
        best = np.maximum(best, cur)
    return np.array([starts / Q.size * 100, best.mean()])


def stat_vector(st, mate):
    v = []
    for s in st:
        v += list(s["lag"]) + [s["msd"], s["ssd"], s["msc"]] + list(s["rlag"])
    return np.array(v + list(mate))


def stat_names(L):
    names = []
    for m in (1, 2):
        names += [(f"lag{k}", m) for k in LAGS if k < L - HEAD]
        names += [("read_mean_sd", m), ("read_slope_sd", m), ("read_mean_slope_corr", m)]
        names += [(f"residual_lag{k}", m) for k in RLAGS]
    return names + [("mate_mean_corr", "pair"), ("mate_slope_corr", "pair"), ("mean1_slope2_corr", "pair"), ("slope1_mean2_corr", "pair")]


def standardize(U):
    """U shifted and scaled to mean 0 and variance 1 under g ~ N(0, 1)
    (linear beyond the grid, as latent.go's level)."""
    v = np.interp(GQ, GRID, U)
    lo, hi = GQ < GRID[0], GQ > GRID[-1]
    v[lo] = U[0] + (GQ[lo] - GRID[0]) * (U[1] - U[0]) / (GRID[1] - GRID[0])
    v[hi] = U[-1] + (GQ[hi] - GRID[-1]) * (U[-1] - U[-2]) / (GRID[-1] - GRID[-2])
    m = (GW * v).sum()
    return (U - m) / math.sqrt((GW * (v - m) ** 2).sum())


def level(U, g):
    x = (g - GRID[0]) / (GRID[1] - GRID[0])
    i = np.clip(np.floor(x).astype(np.int64), 0, len(U) - 2)
    t = x - i
    return U[i] + t * (U[i + 1] - U[i])


class Mate:
    def __init__(self, V, L):
        self.a, self.b, self.rho, self.vx, self.phi = math.sqrt(0.45), 0.6, 0.0, 0.3, 0.6
        self.U = GRID.copy()
        self.delta = np.zeros(625)
        self.copy = np.zeros(V)
        self.gcshift = np.zeros(GC_BINS)
        self.nocall = np.zeros(L)
        self.tau = None
        self.gcap = -np.inf  # reads of level g below it never write the top value

    @property
    def top_cap(self):
        return _nd.cdf(self.gcap) if np.isfinite(self.gcap) else 0.0

    @property
    def ve(self):
        return max(1 - self.a ** 2 - self.vx, 0.01)


class Model:
    def __init__(self, vals, L):
        self.vals, self.L = vals, L
        self.mates = [Mate(len(vals), L), Mate(len(vals), L)]
        # correlations of (g1, h2) with (g2, h2) between the mates
        self.gg, self.hh, self.g1h2, self.h1g2 = 0.6, 0.3, 0.0, 0.0

    def corr(self):
        m1, m2 = self.mates
        R = np.array([[1, m1.rho, self.gg, self.g1h2],
                      [m1.rho, 1, self.h1g2, self.hh],
                      [self.gg, self.h1g2, 1, m2.rho],
                      [self.g1h2, self.hh, m2.rho, 1]], float)
        w, V = np.linalg.eigh(R)
        R = V @ np.diag(np.clip(w, 1e-4, None)) @ V.T
        d = np.sqrt(np.diag(R))
        return R / d[:, None] / d[None, :]

    def chol(self):
        return np.linalg.cholesky(self.corr())

    def latent(self, rng, C1, C2, B1, B2):
        n = C1.shape[0]
        G = rng.standard_normal((n, 4)) @ self.chol().T
        out = []
        cyc = np.arange(self.L) / 100
        for k, (p, C, B) in enumerate(zip(self.mates, (C1, C2), (B1, B2))):
            g, h = G[:, 2 * k], G[:, 2 * k + 1]
            base = p.a * level(p.U, g) + np.where(B >= 0, p.gcshift[np.maximum(B, 0)], 0.0)
            z = base[:, None] + (p.b * h)[:, None] * cyc[None, :]
            x = rng.standard_normal(n) * math.sqrt(p.vx)
            sa = math.sqrt(p.vx * (1 - p.phi ** 2))
            eps = rng.standard_normal((n, self.L))
            z[:, 0] += x
            for c in range(1, self.L):
                x = p.phi * x + sa * eps[:, c]
                z[:, c] += x
            z += rng.standard_normal((n, self.L)) * math.sqrt(p.ve) + p.delta[C]
            out.append((z.astype(np.float32), g < p.gcap))
        return out

    def discretize(self, z, k, rng, F=None, cap=None):
        """latent.go's qualities, cycle by cycle, of the reads capped (cap,
        those below the mate's top cap) and not; with F, the no-call rates
        and thresholds are set so that each cycle's values have F."""
        p = self.mates[k]
        V = len(self.vals)
        n, L = z.shape
        idx = np.zeros((n, L), np.int16)
        if F is not None:
            p.nocall = F[:, 0].copy()
            p.tau = np.zeros((L, V - 2))
        last = -1
        for c in range(L):
            u = rng.random(n)
            nc = p.nocall[c]
            isn = u < nc
            u = (u - nc) / (1 - nc)
            if F is not None:
                writes = F[c] > 0
            else:
                lo = np.concatenate(([-np.inf], p.tau[c]))
                hi = np.concatenate((p.tau[c], [np.inf]))
                writes = np.concatenate(([False], lo < hi))
            writes[0] = False
            top = int(np.flatnonzero(writes)[-1]) if writes.any() else 1
            if c and top == last:
                kk = p.copy[idx[:, c - 1]] * writes[idx[:, c - 1]]
            else:
                kk = np.zeros(n)
            last = top
            cp = ~isn & (u < kk)
            lat = ~isn & ~cp
            if c:
                idx[cp, c] = idx[cp, c - 1]
            if F is not None:
                want = F[c] * n - np.bincount(idx[~lat, c], minlength=V)
                want[0] = 0
                want = np.where(writes, np.maximum(want, WRITE_FLOOR * n), 0)
                if want.sum() <= 0:
                    want = F[c].copy()
                    want[0] = 0
                G = np.cumsum(want[1:] / want[1:].sum())[:-1]
                zz = z[lat, c]
                t = np.quantile(zz, np.clip(G, 0, 1)) if len(zz) else np.zeros(V - 2)
                t[G <= 1e-12] = -np.inf
                t[G >= 1 - 1e-12] = np.inf
                below = np.flatnonzero(writes[1:V - 1])
                if cap is not None and cap.any() and want[V - 1] > 0 and len(below):
                    # the top value's share from the reads not capped: its
                    # threshold, and those of the values the cycle does not
                    # write between it and the highest one below, w
                    zu = z[lat & ~cap, c]
                    if len(zu):
                        k_top = want[V - 1] / want[1:].sum() * len(zz)
                        t[below[-1]:] = np.quantile(zu, np.clip(1 - k_top / len(zu), 0, 1))
                p.tau[c] = np.maximum.accumulate(t)
            idx[lat, c] = 1 + np.searchsorted(p.tau[c], z[lat, c], side="right")
            if cap is not None:
                below = np.flatnonzero(writes[1:V - 1])
                if len(below):
                    m = cap & lat & (idx[:, c] == V - 1)
                    idx[m, c] = below[-1] + 1
        return self.vals[idx]

    def simulate(self, rng, C1, C2, B1, B2, F=None):
        (z1, c1), (z2, c2) = self.latent(rng, C1, C2, B1, B2)
        return (self.discretize(z1, 0, rng, None if F is None else F[0], c1),
                self.discretize(z2, 1, rng, None if F is None else F[1], c2))


SCALARS = [(0, "a2"), (0, "b"), (0, "rho"), (0, "vx"), (0, "phi"), (1, "a2"), (1, "b"), (1, "rho"), (1, "vx"), (1, "phi"),
           ("pair", "gg"), ("pair", "hh"), ("pair", "g1h2"), ("pair", "h1g2")]


def get(model):
    out = []
    for m, k in SCALARS:
        if m == "pair":
            out.append(getattr(model, k))
        elif k == "a2":
            out.append(model.mates[m].a ** 2)
        else:
            out.append(getattr(model.mates[m], k))
    return np.array(out)


def put(model, v):
    for (m, k), x in zip(SCALARS, v):
        if m == "pair":
            setattr(model, k, float(np.clip(x, -0.95, 0.95)))
            continue
        p = model.mates[m]
        if k == "a2":
            p.a = math.sqrt(float(np.clip(x, 0.02, 0.95)))
        elif k == "vx":
            p.vx = float(np.clip(x, 0.01, 0.95))
        elif k == "phi":
            p.phi = float(np.clip(x, 0.01, 0.99))
        elif k == "rho":
            p.rho = float(np.clip(x, -0.95, 0.95))
        else:
            p.b = float(max(x, 1e-3))
    for p in model.mates:
        if p.a ** 2 + p.vx > 0.99:
            s = 0.99 / (p.a ** 2 + p.vx)
            p.a, p.vx = p.a * math.sqrt(s), p.vx * s


def by_context(Z, C):
    s = np.bincount(C[:, HEAD:].ravel(), Z[:, HEAD:].ravel(), 625)
    k = np.bincount(C[:, HEAD:].ravel(), None, 625)
    return s / np.maximum(k, 1) - s.sum() / k.sum(), k


def low_calls(Q, top):
    """Each read's calls below the top value after the head (the leading
    cycles that never write it)."""
    head = 0
    while head < Q.shape[1] and not (Q[:, head] == top).any():
        head += 1
    return (Q[:, head:] != top).sum(1)


def top_tail(lr, lg):
    """The levels of the reads with at most k calls below the top value,
    k = 0 to LOW_K, of the run's reads (lr) and of the simulated (lg): the
    standard normal quantiles g above which that share of each lies, for
    the k whose share is TAIL_MIN to TAIL_MAX in both, increasing; None for
    none."""
    gr, gs = [], []
    for k in range(LOW_K + 1):
        pr, ps = (lr <= k).mean(), (lg <= k).mean()
        if TAIL_MIN <= pr <= TAIL_MAX and TAIL_MIN <= ps <= TAIL_MAX:
            gr.append(_nd.inv_cdf(1 - pr))
            gs.append(_nd.inv_cdf(1 - ps))
    if not gr:
        return None
    o = np.argsort(gr)
    return np.array(gr)[o], np.array(gs)[o]


def by_gc(Z, B):
    """The mean read score (past the head, centred) by GC bin, and the
    reads in each."""
    m = Z[:, HEAD:].mean(1)
    m = m - m.mean()
    ok = B >= 0
    k = np.bincount(B[ok], None, GC_BINS)
    return np.bincount(B[ok], m[ok], GC_BINS) / np.maximum(k, 1), k


def tail_starts(Q, nocall):
    """Each read's failed tail's first cycle: the start of its final run of
    no-calls when the run is TAIL_LEN or longer, else -1."""
    n = Q.shape[1]
    rev = (Q == nocall)[:, ::-1]
    run = np.where(rev.all(1), n, rev.argmin(1))
    return np.where(run >= TAIL_LEN, n - run, -1)


def tail_model(t):
    """latent.go's TailRate and TailStart (the cumulative distribution of
    the tails' first cycles) of the tail starts t."""
    if not (t >= 0).any():
        return 0.0, []
    cdf = np.cumsum(np.bincount(t[t >= 0])) / (t >= 0).sum()
    cdf[-1] = 1.0
    return float((t >= 0).mean()), [float(x) for x in cdf]


def same_after(Q, v):
    a = Q[:, HEAD:-1] == v
    return (Q[:, HEAD + 1:][a] == v).mean() if a.sum() else float("nan"), a.sum()


def fit(results, p1, p2, limit):
    (S1, Q1, S2, Q2), L = read_pairs(p1, p2, limit)
    vals = np.unique(np.concatenate([np.unique(Q1), np.unique(Q2)]))
    nocall = vals[0]
    for S, Q in ((S1, Q1), (S2, Q2)):
        isn = (S == ord("N")) | (S == ord("n"))
        if (Q[isn] != nocall).any() or (isn != (Q == nocall)).any():
            raise SystemExit(f"the lowest value Q{nocall} is not exactly the N calls' quality")
    V = len(vals)
    print(f"{len(Q1)} pairs of {L} cycles; values {', '.join(f'Q{v}' for v in vals)}", file=sys.stderr)
    # failed reads (tails of no-calls): measured, and left out of the fit
    T = [tail_starts(Q1, nocall), tail_starts(Q2, nocall)]
    tails = [tail_model(t) for t in T]
    reads = ((S1, S2), (Q1, Q2), (gc_bins(S1), gc_bins(S2)))
    keep = (T[0] < 0) & (T[1] < 0)
    print(f"failed reads: read 1 {tails[0][0]:.4f}, read 2 {tails[1][0]:.4f}, both "
          f"{((T[0] >= 0) & (T[1] >= 0)).mean():.4f}; fitted to the other {keep.sum()} pairs", file=sys.stderr)
    S1, Q1, S2, Q2 = S1[keep], Q1[keep], S2[keep], Q2[keep]
    F = [marginals(Q1, vals), marginals(Q2, vals)]
    C = [contexts(S1), contexts(S2)]
    B = [gc_bins(S1), gc_bins(S2)]
    Zr = [nscores(Q1, vals, F[0]), nscores(Q2, vals, F[1])]
    rst, rmate = all_stats(*Zr)
    target = stat_vector(rst, rmate)
    model = Model(vals, L)
    for k in range(2):
        d, cnt = by_context(Zr[k], C[k])
        model.mates[k].delta = np.where(cnt > 200, d, 0.0) * 0.8
    ns = min(len(Q1), FIT_PAIRS)
    Cs = [C[0][:ns], C[1][:ns]]
    Bs = [B[0][:ns], B[1][:ns]]

    def evaluate():
        rng = np.random.default_rng(SEED)
        model.simulate(rng, Cs[0], Cs[1], Bs[0], Bs[1], F)  # thresholds
        g = model.simulate(np.random.default_rng(SEED + 1), Cs[0], Cs[1], Bs[0], Bs[1])
        Zg = [nscores(g[k], vals, marginals(g[k], vals)) for k in range(2)]
        st, mt = all_stats(*Zg)
        return stat_vector(st, mt), st, g, Zg

    J = None
    best = None
    damp = 0.7
    for it in range(ITERATIONS):
        cur, st, g, Zg = evaluate()
        err = cur - target
        print(f"iteration {it + 1}: largest statistic error {np.abs(err).max():.4f}", file=sys.stderr)
        if best is None or np.abs(err).max() < best[0]:
            best = (np.abs(err).max(), copy.deepcopy(model), it + 1)
        elif np.abs(err).max() > BACKTRACK * best[0]:
            model = copy.deepcopy(best[1])
            damp, J = damp / 2, None
            print(f"  back to iteration {best[2]}, step {damp:.3g}", file=sys.stderr)
            cur, st, g, Zg = evaluate()
            err = cur - target
        for k, (Qr, Qg) in enumerate(((Q1, g[0]), (Q2, g[1]))):
            p = model.mates[k]
            # the level's quantile function, against the read mean scores;
            # above the levels of the reads with at most LOW_K calls below
            # the top value, against their numbers (all calls of the top
            # value have one score, so the mean scores do not tell a read
            # just above the top value's threshold from one far above it,
            # which never dips below it)
            pg = ppf(np.array(QUANTS))
            dq = (rst[k]["q"] - st[k]["q"]) / max(p.a, 0.1)
            U = p.U + 0.7 * np.interp(GRID, pg, dq)
            pts = top_tail(low_calls(Qr, vals[-1]), low_calls(Qg, vals[-1]))
            if pts is not None:
                gr, gs = pts
                shift = level(p.U, gs) - level(p.U, gr)
                U = np.where(GRID >= gr[0], p.U + 0.7 * np.interp(GRID, gr, shift), U)
            p.U = standardize(np.maximum.accumulate(U))
            # the top cap, against the share of reads without the top value
            nt = (~(Qr == vals[-1]).any(1)).mean() - (~(Qg == vals[-1]).any(1)).mean()
            cap = float(np.clip(p.top_cap + 0.8 * nt, 0, 0.9))
            p.gcap = _nd.inv_cdf(cap) if cap >= 1e-4 else -np.inf
            for j in range(1, V):
                v = vals[j]
                pr, nr = same_after(Qr, v)
                pgv, ngv = same_after(Qg, v)
                if nr >= 500 and ngv >= 200:
                    p0 = (pgv - p.copy[j]) / max(1 - p.copy[j], 1e-6)
                    p.copy[j] = float(np.clip((pr - p0) / max(1 - p0, 1e-6), 0, 0.9))
            mr, kr = by_context(Zr[k], C[k])
            mg, kg = by_context(Zg[k], Cs[k])
            ok = (kr > 200) & (kg > 50)
            p.delta[ok] += 0.8 * (mr[ok] - mg[ok])
            # the GC shift, against the mean read score by GC bin; bins of
            # few reads take the nearest fitted bin's
            gr, nr = by_gc(Zr[k], B[k])
            gg, ng = by_gc(Zg[k], Bs[k])
            fitted = np.flatnonzero((nr >= GC_MIN_READS) & (ng >= GC_MIN_READS * ns / len(Q1) / 2))
            p.gcshift[fitted] += 0.8 * (gr[fitted] - gg[fitted])
            if len(fitted):
                near = fitted[np.abs(np.arange(GC_BINS)[:, None] - fitted[None, :]).argmin(1)]
                p.gcshift = p.gcshift[near]
        v0 = get(model)
        cur, st, g, Zg = evaluate()
        err = cur - target
        if J is None or it % 4 == 0:
            J = np.zeros((len(cur), len(v0)))
            for i in range(len(v0)):
                dv = v0.copy()
                dv[i] += 0.03
                put(model, dv)
                J[:, i] = (evaluate()[0] - cur) / 0.03
                put(model, v0)
        step = np.linalg.lstsq(J, -err, rcond=None)[0]
        put(model, v0 + damp * np.clip(step, -0.1, 0.1))
    cur, st, g, Zg = evaluate()
    if np.abs(cur - target).max() >= best[0]:
        model = best[1]
        cur, st, g, Zg = evaluate()
    print(f"kept iteration {best[2] if model is best[1] else ITERATIONS + 1}: largest statistic error {np.abs(cur - target).max():.4f}", file=sys.stderr)
    # the final thresholds, from FINAL_READS simulated reads (the measured
    # reads' contexts, repeated)
    rng = np.random.default_rng(SEED + 2)
    reps = max(1, FINAL_READS // len(Q1))
    for k in range(2):
        zc = [model.latent(rng, C[0], C[1], B[0], B[1])[k] for _ in range(reps)]
        z, cap = np.concatenate([a for a, _ in zc]), np.concatenate([b for _, b in zc])
        model.discretize(z, k, rng, F[k], cap)
        del z, zc
    gcs = [(by_gc(Zr[k], B[k]), by_gc(Zg[k], Bs[k])) for k in range(2)]
    lows = [(low_calls(Qr, vals[-1]), low_calls(g[k], vals[-1])) for k, Qr in enumerate((Q1, Q2))]
    write(results, model, vals, L, target, cur, rst, st, gcs, lows, (Q1, Q2), g, tails)
    write_reads(results, *reads)


def gofloat(x):
    return f"{x:.6g}"


def write(results, model, vals, L, target, cur, rst, st, gcs, lows, rq, gq, tails):
    os.makedirs(results, exist_ok=True)
    rows = [("bins", "both", i, int(v)) for i, v in enumerate(vals)]
    chol = model.chol()
    for k, p in enumerate(model.mates):
        m = k + 1
        rows += [("level_scale", m, 0, p.a), ("slope", m, 0, p.b), ("slope_corr", m, 0, model.corr()[2 * k, 2 * k + 1]),
                 ("ar", m, 0, p.phi), ("ar_var", m, 0, p.vx), ("noise", m, 0, p.ve)]
        rows += [("level", m, i, u) for i, u in enumerate(p.U)]
        rows += [("context", m, x, d) for x, d in enumerate(p.delta)]
        rows += [("nocall", m, c, v) for c, v in enumerate(p.nocall)]
        rows += [("copy", m, j, v) for j, v in enumerate(p.copy)]
        rows += [("gc_shift", m, b, v) for b, v in enumerate(p.gcshift)]
        rows += [("tail_rate", m, 0, tails[k][0])] + [("tail_start", m, c, v) for c, v in enumerate(tails[k][1])]
        rows += [("top_cap", m, 0, float(p.top_cap))]
        for c in range(L):
            rows += [("threshold", m, f"{c}:{j}", v) for j, v in enumerate(p.tau[c])]
    rows += [("pair_chol", "pair", i, repr(float(chol[a, b]))) for i, (a, b) in enumerate((a, b) for a in range(4) for b in range(a + 1))]
    with open(os.path.join(results, "latent.tsv"), "w", encoding="ascii") as f:
        f.write("param\tmate\tindex\tvalue\n")
        for p, m, i, v in rows:
            f.write(f"{p}\t{m}\t{i}\t{gofloat(float(v)) if isinstance(v, float) or isinstance(v, np.floating) else v}\n")
    with open(os.path.join(results, "latent_fit.tsv"), "w", encoding="ascii") as f:
        f.write("statistic\tmate\treal\tmodel\n")
        for (name, m), a, b in zip(stat_names(L), target, cur):
            f.write(f"{name}\t{m}\t{a:.4f}\t{b:.4f}\n")
        for k in range(2):
            for q, a, b in zip(QUANTS, rst[k]["q"], st[k]["q"]):
                f.write(f"read_mean_q{q:g}\t{k + 1}\t{a:.4f}\t{b:.4f}\n")
            (gr, nr), (gg, ng) = gcs[k]
            for b in range(GC_BINS):
                if nr[b] >= GC_MIN_READS:
                    f.write(f"read_mean_gc{b}\t{k + 1}\t{gr[b]:.4f}\t{gg[b]:.4f}\n")
            for name, a, b in zip(("low_run_starts_per_100", "low_longest_run"), low_runs(rq[k]), low_runs(gq[k])):
                f.write(f"{name}\t{k + 1}\t{a:.4f}\t{b:.4f}\n")
            top = vals[-1]
            f.write(f"no_top_share\t{k + 1}\t{(~(rq[k] == top).any(1)).mean():.4f}\t{(~(gq[k] == top).any(1)).mean():.4f}\n")
            lr, lg = lows[k]
            for j in (0, 1, 2, 5, 10):
                f.write(f"low_calls_le{j}\t{k + 1}\t{(lr <= j).mean():.4f}\t{(lg <= j).mean():.4f}\n")
    print(f"wrote {results}/latent.tsv and latent_fit.tsv", file=sys.stderr)


def write_reads(results, seqs, quals, B):
    """RESULTS/latent_reads.tsv: per mate the 4-base context counts (all
    four bases A, C, G or T), the reads per GC bin and the reads by their
    calls below the top value after the head; and the pairs by both mates'
    GC bins (mate "pair", kind gc_pair, index (b1 + 1) (GC_BINS + 1) +
    b2 + 1, b -1 for a read without A, C, G or T)."""
    top = max(int(Q.max()) for Q in quals)
    with open(os.path.join(results, "latent_reads.tsv"), "w", encoding="ascii") as f:
        f.write("mate\tkind\tindex\tcount\n")
        for k, (S, Q) in enumerate(zip(seqs, quals)):
            sym = SYM[S]
            x = sym[:, :-3] * 64 + sym[:, 1:-2] * 16 + sym[:, 2:-1] * 4 + sym[:, 3:]
            ok = (sym[:, :-3] < 4) & (sym[:, 1:-2] < 4) & (sym[:, 2:-1] < 4) & (sym[:, 3:] < 4)
            for i, n in enumerate(np.bincount(x[ok], None, 256)):
                f.write(f"{k + 1}\tcontext4\t{i}\t{int(n)}\n")
            for b, n in enumerate(np.bincount(B[k] + 1, None, GC_BINS + 1)):
                f.write(f"{k + 1}\tgc_bin\t{b - 1}\t{int(n)}\n")
            head = 0
            while head < Q.shape[1] and not (Q[:, head] == top).any():
                head += 1
            low = (Q[:, head:] != top).sum(1)
            for j, n in enumerate(np.bincount(low, None, Q.shape[1] - head + 1)):
                f.write(f"{k + 1}\tlow_calls\t{j}\t{int(n)}\n")
        joint = np.bincount((B[0] + 1) * (GC_BINS + 1) + B[1] + 1, None, (GC_BINS + 1) ** 2)
        for i, n in enumerate(joint):
            if n:
                f.write(f"pair\tgc_pair\t{i}\t{int(n)}\n")


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        raise SystemExit(__doc__)
    fit(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) == 5 else 0)
