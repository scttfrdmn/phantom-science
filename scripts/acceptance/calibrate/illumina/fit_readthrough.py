"""Fit the adapter read-through of internal/genomics/illumina (ReadThrough,
#36) to the tables of `illumina_stats.py readthrough`, and compare read
sets.

`python3 -I fit_readthrough.py fit RESULTS GO_FILE NAME=RUN... [ship=NAME,...]`:
RESULTS/sets/RUN holds the run's readthrough_*.tsv; each NAME is a profile
and RUN the run it is fitted to. Writes RESULTS/readthrough_fit.tsv (each
profile's share of short pairs, bandwidth and read-through start, and
whether it is shipped) and GO_FILE (the ReadThrough of the profiles in
ship=, all without it; gofmt'd by the caller).

`python3 -I fit_readthrough.py compare RESULTS NAME=RUN...` writes
RESULTS/readthrough_compare.tsv: for each profile, its run (real), reads
generated without the read-through (nobias-NAME) and with it
(generated-NAME): the share of short pairs with its binomial 95 % interval,
the mean short insert, the total variation distance of the short inserts
(10-base bins) to the run's, each mate's read-through start, the shares of
its read-through calls by quality value and agreeing with the consensus,
the share of reads ending in 20 or more G and the share of pairs whose
read 2 failed.

Model. Inserts: the detected short pairs' inserts from MIN_INSERT to the
largest detected (read length - 6) are smoothed by a Gaussian kernel,
each kernel renormalised to the detected range, with the bandwidth chosen
from BANDWIDTHS by leave-one-out log-likelihood; the inserts too long to
detect (the last 5 below the read length) take the mean density of the
last TAIL_MEAN detected ones, and the share of short pairs grows by their
weight. Adapter dimers (insert 0) are counted, not modelled. Calls: at
each offset after the insert covered by at least MIN_COVER short pairs,
the shares of (quality value, agrees with the consensus), with
PSEUDOCOUNT added to each; from the first offset with fewer, the calls of
all offsets from there pooled (the dark cycles, all G, are alike). The
read-through bases are the consensus, G where fewer than 3 pairs cover an
offset or the consensus is a no-call. Noise: each mate's short reads'
counts of calls that differ from the consensus are a mixture of
NOISE_CLASSES Poisson classes, each read's mean its class's scale times
the differing calls the call shares expect over its read-through cycles,
fitted by EM; the scales are then divided by their weighted mean, so that
the call shares stay the measured ones. Read-2 failures: their share of the
pairs, and at each cycle the shares of (base, quality value) of the failed
reads 2 over the cycles within FAILURE_WINDOW of it, with PSEUDOCOUNT added
to each possible call (N at the no-call value only), and noise classes of
their calls other than G, fitted as the read-through's are.
"""

import math
import os
import sys

BANDWIDTHS = (2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0)
MIN_INSERT = 1
MIN_COVER = 30
TAIL_MEAN = 10
PSEUDOCOUNT = 0.05
NOISE_CLASSES = 2
NOISE_ITERATIONS = 500
FAILURE_WINDOW = 2


def read_kv(path):
    with open(path, encoding="ascii") as f:
        f.readline()
        return dict(line.rstrip("\n").split("\t", 1) for line in f)


def read_rows(path):
    with open(path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def g(x):
    return f"{x:.6g}"


def load(results, run):
    d = os.path.join(results, "sets", run)
    summ = read_kv(os.path.join(d, "readthrough_summary.tsv"))
    ins = [int(r["pairs"]) for r in read_rows(os.path.join(d, "readthrough_inserts.tsv"))]
    mate = read_rows(os.path.join(d, "readthrough_mate.tsv"))
    return summ, ins, mate


def kernel_weights(n_lo, n_hi, h):
    """w[x][f]: the Gaussian kernel at x around f, renormalised to [n_lo, n_hi]."""
    xs = range(n_lo, n_hi + 1)
    w = {}
    for f in xs:
        k = [math.exp(-0.5 * ((x - f) / h) ** 2) for x in xs]
        s = sum(k)
        w[f] = [v / s for v in k]
    return w


def smooth_inserts(counts, lo, hi):
    """Density over [lo, hi] and the bandwidth (leave-one-out likelihood)."""
    n = sum(counts[lo:hi + 1])
    best = None
    for h in BANDWIDTHS:
        w = kernel_weights(lo, hi, h)
        ll = 0.0
        for x in range(lo, hi + 1):
            if counts[x] == 0:
                continue
            dens = sum(counts[f] * w[f][x - lo] for f in range(lo, hi + 1)) - w[x][x - lo]
            ll += counts[x] * math.log(max(dens / max(n - 1, 1), 1e-300))
        if best is None or ll > best[1]:
            best = (h, ll)
    h = best[0]
    w = kernel_weights(lo, hi, h)
    dens = [sum(counts[f] * w[f][x - lo] for f in range(lo, hi + 1)) / n for x in range(lo, hi + 1)]
    return dens, h


def bins_of(summ):
    vals = sorted({int(v) for v in summ["quality_values"].split(",")} | {2})
    return vals


def poisson_mixture(ns, es):
    """Weights and scales of a NOISE_CLASSES-class Poisson mixture of
    counts ns with exposures es (each count's mean is its class's scale
    times its exposure), by EM; scales divided by their weighted mean."""
    tot_n, tot_e = sum(ns), sum(es)
    if tot_n == 0 or tot_e == 0:
        return [(1.0, 1.0)]
    base = tot_n / tot_e
    w = [1.0 / NOISE_CLASSES] * NOISE_CLASSES
    lam = [base * (0.25 + 4 * k / max(NOISE_CLASSES - 1, 1)) for k in range(NOISE_CLASSES)]
    for _ in range(NOISE_ITERATIONS):
        rs = []
        for n, e in zip(ns, es):
            logs = [math.log(w[k]) + n * math.log(max(lam[k] * e, 1e-300)) - lam[k] * e for k in range(NOISE_CLASSES)]
            top = max(logs)
            ex = [math.exp(x - top) for x in logs]
            s = sum(ex)
            rs.append([x / s for x in ex])
        for k in range(NOISE_CLASSES):
            rk = sum(r[k] for r in rs)
            w[k] = max(rk / len(rs), 1e-9)
            lam[k] = sum(r[k] * n for r, n in zip(rs, ns)) / max(sum(r[k] * e for r, e in zip(rs, es)), 1e-300)
    sw = sum(w)
    w = [x / sw for x in w]
    mean = sum(wk * lk for wk, lk in zip(w, lam))
    return sorted(((wk, lk / mean) for wk, lk in zip(w, lam)), key=lambda c: c[1])


def fit_noise(results, run, m, probs, bins):
    rows = [r for r in read_rows(os.path.join(results, "sets", run, "readthrough_reads.tsv")) if r["mate"] == m]
    nb = len(bins)
    # The chance of a call differing at each offset (no-calls are N, not
    # counted as differing).
    d = [sum(row[2 * b + 1] for b in range(1, nb)) for row in probs]
    ns, es = [], []
    for r in rows:
        cycles = int(r["cycles"])
        ns.append(int(r["differ"]))
        es.append(sum(d[min(j, len(d) - 1)] for j in range(cycles)))
    return poisson_mixture(ns, es)


def fit_failures(results, run, pairs, bins):
    summ = read_kv(os.path.join(results, "sets", run, "readthrough_summary.tsv"))
    n = int(summ["read2_failures"])
    rows = read_rows(os.path.join(results, "sets", run, "readthrough_read2_failures.tsv"))
    counts = [[float(r.get(f"{x}_q{v}", 0) or 0) for x in "ACGTN" for v in bins] for r in rows]
    nb = len(bins)
    allowed = [(i // nb == 4) == (i % nb == 0) for i in range(5 * nb)]
    calls = []
    for c in range(len(counts)):
        win = counts[max(0, c - FAILURE_WINDOW):c + FAILURE_WINDOW + 1]
        tot = [sum(row[i] for row in win) + (PSEUDOCOUNT if allowed[i] else 0) for i in range(5 * nb)]
        s = sum(tot)
        calls.append([x / s for x in tot])
    # Noise classes of the failed reads: their calls other than G (N not
    # counted) against those the call shares expect.
    other = [sum(row[x * nb + b] for x in (0, 1, 3) for b in range(1, nb)) for row in calls]  # A, C, T called
    reads = read_rows(os.path.join(results, "sets", run, "readthrough_read2_failure_reads.tsv"))
    ns = [int(r["not_g"]) for r in reads]
    es = [sum(other[min(c, len(other) - 1)] for c in range(int(r["cycles"]))) for r in reads]
    return n, n / pairs, calls, poisson_mixture(ns, es)


def fit_one(results, run):
    summ, ins, mate = load(results, run)
    pairs, length = int(summ["pairs"]), int(summ["read_length"])
    hi = int(summ["max_insert_detected"])
    detected = sum(ins[MIN_INSERT:hi + 1])
    dens, h = smooth_inserts(ins, MIN_INSERT, hi)
    tail = sum(dens[-TAIL_MEAN:]) / TAIL_MEAN
    weights = [0.0] * length
    for x in range(MIN_INSERT, hi + 1):
        weights[x] = dens[x - MIN_INSERT]
    for x in range(hi + 1, length):
        weights[x] = tail
    total = sum(weights)
    short = detected / pairs * total  # dens sums to 1 over the detected range
    weights = [w / total for w in weights]
    bins = bins_of(summ)
    mates = []
    for m in ("1", "2"):
        rows = [r for r in mate if r["mate"] == m]
        rows.sort(key=lambda r: int(r["offset"]))
        cols = [(v, a) for v in bins for a in ("agree", "differ")]

        def counts(r):
            return [float(r.get(f"{a}_q{v}", 0) or 0) for v, a in cols]

        calls, bases = [], []
        pool_from = None
        for j, r in enumerate(rows):
            if int(r["covered"]) < MIN_COVER:
                pool_from = j
                break
            c = counts(r)
            calls.append(c)
        if pool_from is not None:
            pooled = [0.0] * len(cols)
            for r in rows[pool_from:]:
                pooled = [x + y for x, y in zip(pooled, counts(r))]
            calls.append(pooled)
        probs = []
        for c in calls:
            c = [x + PSEUDOCOUNT for x in c]
            s = sum(c)
            probs.append([x / s for x in c])
        for r in rows:
            b = r["consensus"]
            bases.append(b if int(r["covered"]) >= 3 and b in "ACGT" else "G")
        mates.append(("".join(bases), probs, fit_noise(results, run, m, probs, bins)))
    failures, failure_share, failure_calls, failure_noise = fit_failures(results, run, pairs, bins)
    dimers = ins[0]
    return {"run": run, "pairs": pairs, "length": length, "detected": detected, "dimers": dimers,
            "short": short, "bandwidth": h, "weights": weights, "mates": mates, "bins": bins,
            "start1": summ["start_read1"], "start2": summ["start_read2"],
            "failures": failures, "failure_share": failure_share, "failure_calls": failure_calls,
            "failure_noise": failure_noise}


def fit_main(results, go_file, specs, ship):
    rows, go = [], []
    for spec in specs:
        name, run = spec.split("=", 1)
        if "+" in run:
            raise SystemExit(f"{name}: a read-through is one library's; fit it to one run, not {run}")
        f = fit_one(results, run)
        shipped = ship is None or name in ship
        classes = lambda cs: " ".join(f"{w:.3f}x{l:.3g}" for w, l in cs)
        noise = lambda m: classes(f["mates"][m][2])
        rows.append([name, run, f["pairs"], f["detected"], f["dimers"], g(f["short"]), g(f["bandwidth"]),
                     f["start1"], f["start2"], len(f["mates"][0][1]), len(f["mates"][1][1]), noise(0), noise(1),
                     f["failures"], g(f["failure_share"]), classes(f["failure_noise"]), "yes" if shipped else "no"])
        print(f"{name}: {f['detected']} short pairs of {f['pairs']} ({f['dimers']} dimers not modelled); "
              f"share {f['short']:.5f}, bandwidth {f['bandwidth']:g}; call rows {len(f['mates'][0][1])}/{len(f['mates'][1][1])}; "
              f"noise {noise(0)} / {noise(1)}; read-2 failures {f['failures']} ({f['failure_share']:.5f}), noise {classes(f['failure_noise'])}",
              file=sys.stderr)
        if not shipped:
            continue
        var = "profile" + name.split("-", 1)[1].upper()
        mates = []
        for bases, probs, noise_classes in f["mates"]:
            calls = ",\n".join("\t\t\t\t{" + ", ".join(g(p) for p in row) + "}" for row in probs)
            nc = ", ".join(f"{{Weight: {g(w)}, Scale: {g(l)}}}" for w, l in noise_classes)
            mates.append(f"\t\t\t{{Bases: \"{bases}\", Noise: []NoiseClass{{{nc}}}, Calls: [][]float64{{\n{calls},\n\t\t\t}}}}")
        go.append(f"\t// {name}: {f['detected']} short pairs of {f['pairs']} of {run}, bandwidth {f['bandwidth']:g}.\n"
                  f"\t{var}.ReadThrough = ReadThrough{{\n"
                  f"\t\tShort: {g(f['short'])}, ReadLength: {f['length']},\n"
                  f"\t\tInserts: []float64{{{', '.join(g(w) for w in f['weights'])}}},\n"
                  f"\t\tMates: [2]ThroughMate{{\n" + ",\n".join(mates) + ",\n\t\t},\n\t}\n"
                  f"\t// {name}: {f['failures']} read-2 failures of {f['pairs']} pairs.\n"
                  f"\t{var}.Read2Failure = Read2Failure{{Share: {g(f['failure_share'])}, "
                  f"Noise: []NoiseClass{{{', '.join(f'{{Weight: {g(w)}, Scale: {g(l)}}}' for w, l in f['failure_noise'])}}}, Calls: [][]float64{{\n"
                  + ",\n".join("\t\t{" + ", ".join(g(p) for p in row) + "}" for row in f["failure_calls"]) + ",\n\t}}\n")
    with open(os.path.join(results, "readthrough_fit.tsv"), "w", encoding="ascii") as fh:
        fh.write("profile\trun\tpairs\tshort_detected\tdimers\tshort_share\tbandwidth\tstart_read1\tstart_read2\t"
                 "call_rows_read1\tcall_rows_read2\tnoise_read1\tnoise_read2\tread2_failures\tread2_failure_share\t"
                 "read2_failure_noise\tshipped\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(go_file, "w", encoding="ascii") as fh:
        fh.write("// Code generated by scripts/acceptance/calibrate/illumina/fit_readthrough.py from\n"
                 "// scripts/acceptance/calibrate/illumina/results/readthrough; DO NOT EDIT.\n\n"
                 "package illumina\n\n"
                 "// The adapter read-through and read-2 failures of the profiles (#36):\n"
                 "// each profile's run's (results/readthrough/readthrough_fit.tsv).\n"
                 "// Profiles not listed have none.\n"
                 "func init() {\n" + "".join(go) + "}\n")


def describe(results, name):
    summ, ins, mate = load(results, name)
    pairs = int(summ["pairs"])
    k = sum(ins[MIN_INSERT:])
    p = k / pairs
    z = 1.959964
    # Wilson interval
    den = 1 + z * z / pairs
    mid = (p + z * z / (2 * pairs)) / den
    half = z * math.sqrt(p * (1 - p) / pairs + z * z / (4 * pairs * pairs)) / den
    mean_ins = sum(f * c for f, c in enumerate(ins) if f >= MIN_INSERT) / k if k else float("nan")
    out = {"pairs": pairs, "short": k, "share": p, "lo": mid - half, "hi": mid + half, "mean_insert": mean_ins,
           "ins": ins, "start1": summ["start_read1"], "start2": summ["start_read2"],
           "tail1": float(summ["g_tail20_read1"]), "tail2": float(summ["g_tail20_read2"]),
           "failures": float(summ["read2_failure_fraction"])}
    vals = bins_of(summ)
    for m in ("1", "2"):
        tot, by = 0, {}
        agree = 0
        for r in mate:
            if r["mate"] != m:
                continue
            for v in vals:
                for a in ("agree", "differ"):
                    c = int(r.get(f"{a}_q{v}", 0) or 0)
                    by[v] = by.get(v, 0) + c
                    tot += c
                    if a == "agree":
                        agree += c
        out[f"calls{m}"] = {v: by.get(v, 0) / tot if tot else float("nan") for v in vals}
        out[f"agree{m}"] = agree / tot if tot else float("nan")
    return out


def tvd10(a, b):
    def binned(ins):
        h = {}
        for f, c in enumerate(ins):
            if f >= MIN_INSERT:
                h[f // 10] = h.get(f // 10, 0) + c
        s = sum(h.values())
        return {k: v / s for k, v in h.items()} if s else {}
    x, y = binned(a), binned(b)
    return 0.5 * sum(abs(x.get(k, 0) - y.get(k, 0)) for k in set(x) | set(y))


def compare_main(results, specs):
    rows = []
    for spec in specs:
        name, run = spec.split("=", 1)
        real = describe(results, run)
        for set_name, kind in ((run, "real"), (f"nobias-{name}", "none"), (f"generated-{name}", "profile")):
            if not os.path.exists(os.path.join(results, "sets", set_name, "readthrough_summary.tsv")):
                continue
            d = real if kind == "real" else describe(results, set_name)
            vals = sorted(d["calls1"])
            calls = lambda m: ",".join(f"Q{v}:{g(d[f'calls{m}'][v])}" for v in vals)
            rows.append([name, set_name, kind, d["pairs"], d["short"], g(d["share"]), g(d["lo"]), g(d["hi"]),
                         g(d["mean_insert"]), g(tvd10(d["ins"], real["ins"])) if d["short"] else "",
                         d["start1"], d["start2"], calls("1"), g(d["agree1"]), calls("2"), g(d["agree2"]),
                         g(d["tail1"]), g(d["tail2"]), g(d["failures"])])
    with open(os.path.join(results, "readthrough_compare.tsv"), "w", encoding="ascii") as fh:
        fh.write("profile\tset\tread_through\tpairs\tshort_pairs\tshort_share\tshare_lo95\tshare_hi95\tmean_short_insert\t"
                 "tvd_inserts_to_run\tstart_read1\tstart_read2\tcalls_read1\tagree_read1\tcalls_read2\tagree_read2\t"
                 "g_tail20_read1\tg_tail20_read2\tread2_failure_share\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def main(argv):
    if len(argv) >= 4 and argv[1] == "compare":
        compare_main(argv[2], argv[3:])
        return
    if len(argv) < 5 or argv[1] != "fit":
        raise SystemExit(__doc__)
    specs = [a for a in argv[4:] if not a.startswith("ship=")]
    ship = None
    for a in argv[4:]:
        if a.startswith("ship="):
            ship = set(filter(None, a[len("ship="):].split(",")))
    fit_main(argv[2], argv[3], specs, ship)


if __name__ == "__main__":
    main(sys.argv)
