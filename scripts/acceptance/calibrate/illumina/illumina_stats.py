"""Measure Illumina quality, error and insert-size statistics (#27).

Run with `python3 -I` (no third-party packages). Subcommands:

  fastq OUTDIR R1.fastq R2.fastq
      Quality alphabet, per-cycle quality frequencies, per-cycle transition
      counts P(q[c+1] | q[c]), run lengths, low-quality bases per read and
      N calls, for each mate.

  context OUTDIR R1.fastq R2.fastq FIT.tsv
      Quality frequencies by called-base sequence context (the two bases
      before, the base and the base after) and 10-cycle block, and the
      calls of each lower bin (Q11 and Q25 on NovaSeq 6000; the bins of
      FIT.tsv's classes) by context within each read quality class of
      FIT.tsv (written by fit_illumina.py), against their expected numbers
      without a context effect (#35).

  pairs OUTDIR R1.fastq R2.fastq FIT.tsv
      How the two mates' read classes go together: the joint distribution
      of read 1's and read 2's quality class (FIT.tsv's per-mate classes),
      fitted by EM to the pairs' lower-bin counts with the per-mate class
      levels fixed (pair_classes.tsv), and the measured coupling of the
      mates' qualities (pair_summary.tsv, #35).

  structure OUTDIR R1.fastq R2.fastq [BINS]
      How the qualities are arranged along the reads (#36): transitions of
      order 1 and 2, by cycle block and by read stratum (the reads' count
      of bases below the top bin), run and segment lengths, isolated dips,
      the kinds of quality change, the excess of low calls at lag k within
      a stratum, each stratum's per-cycle profile and the spread of the
      classifier's block-mean features (structure.tsv). BINS are the run's
      quality values, comma-separated, no-call first and top last
      (default 2,11,25,37, NovaSeq 6000).

  sam OUTDIR < name-grouped SAM (minimap2 output, with --MD)
      Substitution rate per quality and per cycle (primary alignments with
      MAPQ >= 30; mismatches from MD, indels and soft-clipped bases
      excluded; N bases and reference N excluded), indel rates, the
      mate-overlap error estimate (a mismatch in one mate where the other
      mate agrees with the reference is a sequencing error; the same
      non-reference base in both mates is a variant of the sample or a
      pre-sequencing change) and insert sizes of proper pairs.

  gc OUTDIR REFERENCE.fa < SAM (minimap2 output)
      Fragment GC (#36): for each proper pair (first mate, primary, both
      mates mapped, MAPQ >= 30, on one contig), the GC content of the
      reference bases between the pair's outer ends (REFERENCE, with its
      .fai index), rounded half up to a whole percent as
      illumina.GCPercent does; fragments with fewer than 90 % A/C/G/T
      bases are left out (fragment_gc.tsv: gc_percent, fragments;
      gc_summary.tsv: pairs, fragments, mean and SD of GC, and mean and
      SD of the fragments' lengths).

  indels OUTDIR < name-grouped SAM (minimap2 output, with --MD)
      Indel errors (#30) where the mates of a proper pair overlap: an indel
      in one mate only (after left-normalisation) is a sequencing error.
      Rates per base with exact Poisson 95 % intervals, insertions and
      deletions, by mate, length, cycle block, homopolymer run and other
      repeat context, and the qualities at the errors (indel_*.tsv).

  readthrough OUTDIR R1.fastq R2.fastq
      Adapter read-through (#36): pairs whose insert F is shorter than the
      read, so that each mate reads its F insert bases, then the adapter,
      index and flow-cell primer, then dark cycles, which two-colour
      chemistry calls G. A pair is short when, for the largest such F,
      read 1 from base F and read 2 from base F both start like the run's
      read-through (at most a fifth of up to READTHROUGH_PREFIX bases
      differ), and read 1's first F bases are read 2's last F reverse
      complemented (at most a tenth differ, at least one allowed). The
      read-through starts are learned first: the most common 12 bases after
      the insert among pairs whose mates overlap over 30 or more bases,
      which tandem repeats also do but with no common continuation.
      Detected: F from 0 to the read length - READTHROUGH_MIN_CHECK.
      readthrough_summary.tsv: pairs, short pairs, adapter starts, reads
      with 20 or more G at their end, by mate; readthrough_inserts.tsv: the
      short pairs by F; readthrough_mate.tsv: by mate and offset after the
      insert, the consensus base, the pairs covering the offset and their
      calls by quality value and agreement with the consensus (a no-call
      is counted at its value); readthrough_reads.tsv: each short pair's
      mates' read-through cycles, calls that differ from the consensus and
      no-calls. A pair whose read 2 is not short and has
      READ2_FAILURE_G or more G is a read-2 failure (the cluster gave no
      read-2 signal): readthrough_read2_failures.tsv has their calls by
      cycle, base and quality value, readthrough_read2_failure_reads.tsv
      each one's called bases other than G.

  channel OUTDIR R1.fastq R2.fastq FIT.tsv
      Channel strengths (#36): how the low calls of a read fall on its A, C,
      G and T, read by read. For each read with each base CHANNEL_MIN_BASES
      or more times and a low call (a lower bin of FIT.tsv's classes; all
      of them, and each alone), d = (l_C - l_A, l_T - l_A, l_G - l_A) with
      l_b = log((o_b + 1/2) / (n_b t / n + 1/2)), o_b its low calls at base
      b, n_b its bases b, t its low calls and n its bases (a cycle of the
      head, fit.tsv head_cycles, is left out). channel.tsv: the reads'
      count, sums of d and of its products, by mate, read class (the most
      probable of FIT.tsv's, as in context), read GC bin (CHANNEL_GC edges)
      and selection; channel_pairs.tsv: the same for pairs with both mates
      measured (all lower bins), by read 1's class, with the sums of the
      products of the two mates' d (x_), and of each mate's own (p1_, p2_).
      CHANNEL_MIN_BASES is the least count of each base; the d of the
      columns are cg = l_C - l_A, tg = l_T - l_A and gg = l_G - l_A, and
      s_read_gc sums the reads' GC; o_ and n_ are the low calls and bases
      of each base of all the cell's reads (those without d too).
      channel_summary.tsv, by mate and
      stratum of low calls: the mean over reads of sum_b (o_b - e_b)^2 /
      e_b (e_b = n_b t / n), and the variance over reads of the share of
      low calls on C and G less the read's GC, over its binomial value.
      channel_transitions.tsv, by mate and lower bin: the adjacent cycles
      (all of them) from a call in the bin, and how many of them stay in it.

  homopolymer OUTDIR R1.fastq R2.fastq FIT.tsv [classes]
      Homopolymer effects (#36): the low calls (each lower bin of FIT.tsv's
      classes) around runs of one base of HPE_MIN or more, A/T and C/G apart,
      each class's cycles governed by its own runs as in
      illumina.HomopolymerEffect: a cycle after a run is governed by the
      longest run that ended before it (the latest of equals; offset 1: the
      first cycle after it), else one inside a run by that run, else one
      before the read's first run by that run (offset: cycles to its
      start). homopolymer.tsv: by mate, base class, run length bin
      (HPE_LEN), region (before, in, after) and offset bin (HPE_BEFORE,
      HPE_AFTER), the cycles, their low calls of each bin (obs_q<q>) and the
      calls expected at the same cycles of reads without such a run
      (exp_q<q>; head cycles left out). homopolymer_runs.tsv: the runs by
      mate, base class and length (capped at HPE_CAP), and the read
      positions; homopolymer_reads.tsv: the reads by their longest run;
      homopolymer_cycles.tsv: by mate and cycle, over all reads, the reads,
      their summed quality and their calls of each lower bin;
      homopolymer_same.tsv: by mate and lower bin, its calls after the head
      followed by a cycle and of them those followed by the same bin;
      homopolymer_lowcounts.tsv: the reads by their lower-bin calls after
      the head; homopolymer_dispersion.tsv:
      by mate and run length bin, over reads with one run of A or T of
      HPE_DISP_MIN or more, the mean and variance of their lower-bin calls
      in the HPE_WIN cycles from HPE_GAP after the run's end, and the mean
      and variance at the same cycles of reads without a run;
      homopolymer_free.tsv: the reads without a run of A or T of HPE_MIN or
      more by their calls of each lower bin after the head (as
      read_composition.tsv); homopolymer_pairs.tsv: the correlation of the
      mates' calls below Q30 and below Q20 over all pairs and over the
      pairs neither mate of which has such a run (free). With classes (for the runs a profile
      is fitted to), homopolymer_free_classes.tsv: the read classes of each
      mate's reads without a run of A or T (Poisson-mixture EM over
      homopolymer_free.tsv, started from FIT.tsv's classes and kept in their
      order; multipliers relative to those reads' mean calls), the class
      weights of reads with one (run_class: the same classes' likelihoods
      of their calls from the head to HPE_RUN_GAP cycles before their first
      run, at the run-free reads' rates by cycle) and the mates' joint
      class weights of the pairs neither mate of which has one (the EM of
      pairs, with those classes); homopolymer_free_summary.tsv: its pairs,
      reads and log-likelihoods.

  gcquality OUTDIR REFERENCE.fa FIT.tsv < SAM
      GC quality (#36): the low calls of reads by their true GC. The pairs
      of a minimap2 -ax sr SAM stream (mates' records adjacent) that are
      proper, both mates of MAPQ MIN_MAPQ or more and with an insert at
      least as long as each read: each read's true bases are the
      reference's over its span of the fragment (in sequencing
      orientation), its GC their share of G+C (illumina.GCQuality bins,
      GQ_EDGES) and its run status whether they have a run of A or T of
      HPE_MIN or more. gcquality_bins.tsv: by mate, run status and GC bin,
      the reads, their mean calls below the top value and of each lower bin, and
      P(10 or more below the top); gcquality_share.tsv: every read without a
      run of A or T of HPE_MIN or more in its called bases, by mate and the
      GC bin of its called bases (the GC distribution of the reads;
      unaligned ones too); gcquality_lowcounts.tsv: every read by its
      calls below the top value; gcquality_summary.tsv: pairs, pairs used,
      each mate's mean quality and the correlation of the mates' calls
      below Q30, over every pair.

  sources OUTDIR CHRM.fa < SAM
      Where the reads come from (#36 item 5): the reads of a minimap2 -ax
      sr SAM stream (primary records, unmapped ones too) in sequencing
      orientation. sources_reads.tsv: per mate, the reads, those that are
      satellite (a share of SRC_SAT_SHARE or more of their 5-mers are
      HSat2/HSat3 (GAATG)n rotations, either strand), telomeric
      ((TTAGGG)4 or (CCCTAA)4) and mitochondrial (SRC_MT_HITS or more of
      their 25-mers at every SRC_MT_STEP bases are CHRM.fa's, either
      strand); sources_chroms.tsv: the reads aligned with MAPQ MIN_MAPQ
      or more per contig; sources_kmers.tsv: per mate, each 4-mer's count
      over the reads that are not satellite.

  names OUTDIR R1.fastq
      Illumina read names (#46): the fields of each read's name
      (<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>, or ENA's
      "<accession>.<n> <name>/<mate>"). names_summary.tsv: the reads, the
      run identity (one value each, or "mixed"), the tiles, the x and y
      ranges and distinct values, the share of reads whose name repeats
      an earlier one, the share in (tile, y, x) order after the read
      before, and the hexagonal-lattice check (the x and y lattice indices
      under NAMES_X0/DX and NAMES_Y0/DY, the share of reads with an odd
      index sum and the share within one of the lattice); names_tiles.tsv:
      per tile, its reads and rows (distinct y); names_x.tsv and
      names_y.tsv: each distinct x and y with its reads.

All output is tab-separated with a header line.
"""

import collections
import itertools
import math
import mmap
import os
import re
import statistics
import sys

MIN_MAPQ = 30
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def write_tsv(path, header, rows):
    with open(path, "w", encoding="ascii") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def fmt(x, digits=6):
    return f"{x:.{digits}g}"


# ---------------------------------------------------------------- fastq


def fastq_records(path):
    with open(path, "r", encoding="ascii") as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip("\n")
            f.readline()
            q = f.readline().rstrip("\n")
            if len(s) != len(q):
                raise SystemExit(f"{path}: sequence and quality lengths differ at {h.strip()}")
            yield s, q


def head_length(cyc, top):
    """The number of leading cycles of cyc (cyc[c][char] = count) at which
    the top value top is never written (#39): HiSeq X writes no Q42 in
    cycles 1-5; NovaSeq 6000 has no head (0). The model
    draws these cycles from their measured distributions (fit_illumina.py
    head_q<q>), so the read classes and their counts leave them out."""
    h = 0
    while h < len(cyc) and not cyc[h].get(top):
        h += 1
    return h


def fastq_stats(outdir, paths):
    rows_cycle, rows_trans, rows_runs, rows_perread, rows_n, summary = [], [], [], [], [], []
    all_chars, tops = set(), set()
    for mate, path in enumerate(paths, start=1):
        cyc = []  # cyc[c][char] = count
        trans = []  # trans[c][(a, b)] = count, a at cycle c, b at c+1
        runs = {}  # (char, length) -> count
        lowq = {}  # per-read counts of each quality below the top -> reads
        ncyc = {}  # (cycle, qual char) -> N calls
        nqual = {}  # qual char of N -> count
        alphabet = {}
        reads = bases = n_calls = 0
        maxlen = 0
        for s, q in fastq_records(path):
            reads += 1
            L = len(q)
            bases += L
            if L > maxlen:
                for _ in range(L - maxlen):
                    cyc.append({})
                    trans.append({})
                maxlen = L
            for c, ch in enumerate(q):
                d = cyc[c]
                d[ch] = d.get(ch, 0) + 1
            for c in range(L - 1):
                k = (q[c], q[c + 1])
                d = trans[c]
                d[k] = d.get(k, 0) + 1
            for ch, g in itertools.groupby(q):
                k = (ch, sum(1 for _ in g))
                runs[k] = runs.get(k, 0) + 1
            if "N" in s:
                for c, b in enumerate(s):
                    if b == "N":
                        n_calls += 1
                        k = (c, q[c])
                        ncyc[k] = ncyc.get(k, 0) + 1
                        nqual[q[c]] = nqual.get(q[c], 0) + 1
        # alphabet and top quality
        for d in cyc:
            for ch, n in d.items():
                alphabet[ch] = alphabet.get(ch, 0) + n
        chars = sorted(alphabet)
        top = chars[-1]
        # the head: the leading cycles at which the top value is never
        # written (HiSeq X: the first five); the read classes leave them out
        h = head_length(cyc, top)
        # second pass for per-read low-quality counts (cheap: re-read)
        for _, q in fastq_records(path):
            k = tuple(sorted((ch, q.count(ch, h)) for ch in set(q[h:]) if ch != top))
            lowq[k] = lowq.get(k, 0) + 1
        for c, d in enumerate(cyc):
            tot = sum(d.values())
            rows_cycle.append((mate, c + 1, tot, d))
        for c, d in enumerate(trans):
            rows_trans.append((mate, c + 1, d))
        all_chars.update(chars)
        for (ch, ln), n in sorted(runs.items()):
            rows_runs.append([mate, ch, ord(ch) - 33, ln, n])
        for k, n in lowq.items():
            rows_perread.append((mate, dict(k), n))
        tops.add(top)
        for (c, ch), n in sorted(ncyc.items()):
            rows_n.append([mate, c + 1, ch, ord(ch) - 33, n])
        qsum = sum((ord(ch) - 33) * n for ch, n in alphabet.items())
        q30 = sum(n for ch, n in alphabet.items() if ord(ch) - 33 >= 30)
        summary += [
            [mate, "reads", reads],
            [mate, "bases", bases],
            [mate, "max_length", maxlen],
            [mate, "alphabet", "".join(chars)],
            [mate, "alphabet_phred", ",".join(str(ord(ch) - 33) for ch in chars)],
        ]
        for ch in chars:
            summary.append([mate, f"frac_Q{ord(ch) - 33}", fmt(alphabet[ch] / bases)])
        summary += [
            [mate, "mean_q", fmt(qsum / bases)],
            [mate, "frac_ge_q30", fmt(q30 / bases)],
            [mate, "n_calls", n_calls],
            [mate, "n_rate", fmt(n_calls / bases)],
            [mate, "n_call_quals", ",".join(f"{ch}:{n}" for ch, n in sorted(nqual.items()))],
        ]
    # one column per quality seen in either mate
    chars = sorted(all_chars)
    write_tsv(
        os.path.join(outdir, "cycle_quals.tsv"),
        ["mate", "cycle", "bases"] + [f"Q{ord(ch) - 33}" for ch in chars],
        [[m, c, tot] + [d.get(ch, 0) for ch in chars] for m, c, tot, d in rows_cycle],
    )
    write_tsv(
        os.path.join(outdir, "transitions.tsv"),
        ["mate", "cycle", "from", "to", "count"],
        [[m, c, ord(a) - 33, ord(b) - 33, d.get((a, b), 0)] for m, c, d in rows_trans for a in chars for b in chars],
    )
    write_tsv(os.path.join(outdir, "run_lengths.tsv"), ["mate", "char", "phred", "length", "runs"], rows_runs)
    low = [ch for ch in chars if ch not in tops]
    write_tsv(
        os.path.join(outdir, "read_composition.tsv"),
        ["mate"] + [f"n_Q{ord(ch) - 33}" for ch in low] + ["reads"],
        sorted([m] + [d.get(ch, 0) for ch in low] + [n] for m, d, n in rows_perread),
    )
    write_tsv(os.path.join(outdir, "n_calls.tsv"), ["mate", "cycle", "char", "phred", "count"], rows_n)
    write_tsv(os.path.join(outdir, "fastq_summary.tsv"), ["mate", "key", "value"], summary)


# Cycle blocks of the sequence-context table: 10 cycles each (1-10, 11-20,
# ..., 141-150, 151).
CONTEXT_BLOCK = 10


def read_classes(fit_path):
    """The lower bins of fit.tsv's classes (the Phred values q of its
    class_mult_q<q> parameters, increasing) and per mate its read quality
    classes, (weight, multiplier of each lower bin), and the expected calls
    of each lower bin per read."""
    with open(fit_path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, l.rstrip("\n").split("\t"))) for l in f]
    lower = sorted({int(r["param"][len("class_mult_q"):]) for r in rows if r["param"].startswith("class_mult_q")})
    out = {}
    for mate in ("1", "2"):
        get = lambda p: {int(r["index"]): float(r["value"]) for r in rows if r["param"] == p and r["mate"] == mate}
        w, mult = get("class_weight"), [get(f"class_mult_q{q}") for q in lower]
        lam = tuple(get(f"class_lambda_q{q}")[0] for q in lower)
        out[int(mate)] = [(w[k],) + tuple(m[k] for m in mult) for k in sorted(w)], lam
    return lower, out


def read_heads(fit_path):
    """Per mate the head of fit.tsv (head_cycles, 0 if none): the leading
    cycles the read classes leave out (head_length)."""
    out = {1: 0, 2: 0}
    with open(fit_path, encoding="ascii") as f:
        head = f.readline().rstrip("\n").split("\t")
        for l in f:
            r = dict(zip(head, l.rstrip("\n").split("\t")))
            if r["param"] == "head_cycles":
                out[int(r["mate"])] = int(float(r["value"]))
    return out


def class_posterior(classes, lam, counts):
    """The posterior probabilities of the read classes for a read with
    counts[b] calls in lower bin b under the Poisson mixture of
    fit_illumina.py, and the most probable class."""
    lp = []
    for w, *mult in classes:
        v = math.log(w)
        for n, m, l in zip(counts, mult, lam):
            a = m * l
            v = v + n * math.log(a) - a
        lp.append(v)
    mx = max(lp)
    e = [math.exp(v - mx) for v in lp]
    z = sum(e)
    return [v / z for v in e], lp.index(mx)


# Read GC bins of the class-by-read table: floor(20 * GC), GC the fraction
# of G and C among the read's A, C, G and T bases; longest homopolymer
# (run of one of A, C, G, T) capped at HP_CAP.
GC_BINS = 20
HP_CAP = 20
HP_RE = re.compile(r"A+|C+|G+|T+")


def longest_homopolymer(s):
    return max((m.end() - m.start() for m in HP_RE.finditer(s)), default=0)


def context_stats(outdir, paths, fit_path):
    """Quality bins by called-base context (#35).

    context_quals.tsv: one row per mate, cycle block and context (the called
    bases two before, one before, at and one after the cycle; '-' past the
    read's ends), with the count of each quality value. Every marginal
    (called base, preceding base, GG motifs, by block) is a sum of rows.

    context_classes.tsv: one row per mate, read class and context: the
    bases, the calls of each lower bin (Q11 and Q25 on NovaSeq), and their
    expected numbers if the read's calls fell on its cycles in proportion
    to the mate's per-cycle fractions of the bin whatever the context
    (exp = sum over the read's cycles in that context of
    n_b f_b(c) / sum_c f_b(c), n_b the read's calls in bin b). A read's
    class is its most probable class (class_posterior) given its lower-bin
    counts. obs/exp is the context's factor within reads of a class;
    conditioning on the read's own counts removes the class's level. The
    counts, fractions and contexts are those of the cycles after the head
    (fit.tsv head_cycles; head_length), which the classes leave out.

    class_reads.tsv: per mate, read GC bin (floor(20 GC)) and longest
    homopolymer (capped at HP_CAP), the reads and the sum of their class
    posterior probabilities: P(class | GC, homopolymer).
    """
    lower, fits = read_classes(fit_path)
    heads = read_heads(fit_path)
    nl = len(lower)
    low_chars = [chr(33 + q) for q in lower]
    low_index = {ch: i for i, ch in enumerate(low_chars)}
    marg = {}  # (mate, block, ctx4, qual char) -> count
    cls = {}  # (mate, class, ctx4) -> [bases, n_b..., exp_b...]
    gcs = {}  # (mate, GC bin, homopolymer) -> [reads, posterior sum of each class]
    chars = set()
    maxlen = 0
    for mate, path in enumerate(paths, start=1):
        classes, lam = fits[mate]
        h = heads[mate]
        frac = []  # per cycle: the calls of each lower bin (none in the head)
        for s, q in fastq_records(path):
            while len(frac) < len(q):
                frac.append([0] * nl)
            for c in range(h, len(q)):
                i = low_index.get(q[c])
                if i is not None:
                    frac[c][i] += 1
        cache = {}
        for s, q in fastq_records(path):
            L = len(q)
            maxlen = max(maxlen, L)
            key = tuple(q.count(ch, h) for ch in low_chars)
            if key not in cache:
                cache[key] = class_posterior(classes, lam, key)
            post, k = cache[key]
            acgt = sum(s.count(b) for b in "ACGT")
            if acgt:
                gk = (mate, (s.count("G") + s.count("C")) * GC_BINS // acgt, min(longest_homopolymer(s), HP_CAP))
                g = gcs.get(gk)
                if g is None:
                    g = gcs[gk] = [0] + [0.0] * len(classes)
                g[0] += 1
                for i, v in enumerate(post):
                    g[1 + i] += v
            u = [key[i] / (sum(f[i] for f in frac[:L]) or 1) for i in range(nl)]
            p = "--" + s + "-"
            for c, ch in enumerate(q):
                ctx = p[c : c + 4]
                mk = (mate, c // CONTEXT_BLOCK, ctx, ch)
                marg[mk] = marg.get(mk, 0) + 1
                if c < h:
                    continue
                ck = (mate, k, ctx)
                v = cls.get(ck)
                if v is None:
                    v = cls[ck] = [0] * (1 + nl) + [0.0] * nl
                v[0] += 1
                i = low_index.get(ch)
                if i is not None:
                    v[1 + i] += 1
                for i in range(nl):
                    v[1 + nl + i] += u[i] * frac[c][i]
        chars.update(mk[3] for mk in marg)
    chars = sorted(chars)
    cells = {}
    for (mate, block, ctx, ch), n in marg.items():
        cells.setdefault((mate, block, ctx), {})[ch] = n
    write_tsv(
        os.path.join(outdir, "context_quals.tsv"),
        ["mate", "first_cycle", "last_cycle", "prev2", "prev", "base", "next"] + [f"Q{ord(ch) - 33}" for ch in chars],
        [
            [mate, block * CONTEXT_BLOCK + 1, min((block + 1) * CONTEXT_BLOCK, maxlen), ctx[0], ctx[1], ctx[2], ctx[3]]
            + [d.get(ch, 0) for ch in chars]
            for (mate, block, ctx), d in sorted(cells.items())
        ],
    )
    write_tsv(
        os.path.join(outdir, "context_classes.tsv"),
        ["mate", "class", "prev2", "prev", "base", "next", "bases"] + [f"n_Q{q}" for q in lower] + [f"exp_Q{q}" for q in lower],
        [[m, k, x[0], x[1], x[2], x[3]] + v[: 1 + nl] + [fmt(e) for e in v[1 + nl :]] for (m, k, x), v in sorted(cls.items())],
    )
    nk = max(len(v) for v in gcs.values()) - 1
    write_tsv(
        os.path.join(outdir, "class_reads.tsv"),
        ["mate", "gc_bin", "gc_from", "homopolymer", "reads"] + [f"class{k}" for k in range(nk)],
        [[m, b, fmt(b / GC_BINS), h, v[0]] + [fmt(x) for x in v[1:]] for (m, b, h), v in sorted(gcs.items())],
    )


# ---------------------------------------------------------------- channel

CHANNEL_MIN_BASES = 10
CHANNEL_GC = (0.30, 0.35, 0.40, 0.45, 0.50, 0.55)
CHANNEL_STRATA = ((5, 19), (20, 39), (40, 79), (80, 10**6))
BASE4 = {"A": 0, "C": 1, "G": 2, "T": 3}


def channel_d(n, o):
    """d of a read with bases n and low calls o (A, C, G, T), or None."""
    t = sum(o)
    if t == 0 or min(n) < CHANNEL_MIN_BASES:
        return None
    r = t / sum(n)
    lr = [math.log((o[b] + 0.5) / (n[b] * r + 0.5)) for b in range(4)]
    return (lr[1] - lr[0], lr[3] - lr[0], lr[2] - lr[0])


def moment_add(acc, d, gc):
    acc[0] += 1
    for i in range(3):
        acc[1 + i] += d[i]
    k = 4
    for i in range(3):
        for j in range(i, 3):
            acc[k] += d[i] * d[j]
            k += 1
    acc[10] += gc


def channel_stats(outdir, paths, fit_path):
    lower, fits = read_classes(fit_path)
    heads = read_heads(fit_path)
    sels = ["low"] + [f"Q{q}" for q in lower]
    sel_chars = [{chr(33 + q) for q in lower}] + [{chr(33 + q)} for q in lower]
    low_chars = [chr(33 + q) for q in lower]
    acc = {}  # (mate, class, gc bin, selection) -> moments
    pairs = {}  # read 1's class -> [n, d1 sums, d2 sums, d1 d2 products (9)]
    summ = {}  # (mate, stratum) -> [reads, chi2 sum, sum of x, sum of x^2, binomial sum]
    trans = {}  # (mate, lower-bin char) -> [adjacent cycles from it, of them the same]
    per_mate = []
    for mate, path in enumerate(paths, start=1):
        classes, lam = fits[mate]
        h = heads[mate]
        cache = {}
        out = []
        for s, q in fastq_records(path):
            key = tuple(q.count(ch, h) for ch in low_chars)
            if key not in cache:
                cache[key] = class_posterior(classes, lam, key)[1]
            k = cache[key]
            for ch in low_chars:
                tr = trans.setdefault((mate, ch), [0, 0])
                for c in range(1, len(q)):
                    if q[c - 1] == ch:
                        tr[0] += 1
                        tr[1] += q[c] == ch
            n = [0] * 4
            os_ = [[0] * 4 for _ in sels]
            for c in range(h, len(s)):
                b = BASE4.get(s[c])
                if b is None:
                    continue
                n[b] += 1
                ch = q[c]
                for i, cs in enumerate(sel_chars):
                    if ch in cs:
                        os_[i][b] += 1
            tot = sum(n)
            rgc = (n[1] + n[2]) / tot if tot else 0.0
            gbin = sum(1 for e in CHANNEL_GC if rgc >= e)
            ds = []
            for i, sel in enumerate(sels):
                d = channel_d(n, os_[i])
                ds.append(d)
                if tot == 0:
                    continue
                a = acc.setdefault((mate, k, gbin, sel), [0] * 19)
                for b in range(4):
                    a[11 + b] += os_[i][b]
                    a[15 + b] += n[b]
                if d is not None:
                    moment_add(a, d, rgc)
            out.append((k, ds[0]))
            t = sum(os_[0])
            if t and min(n) >= CHANNEL_MIN_BASES:
                st = next((i for i, (lo, hi) in enumerate(CHANNEL_STRATA) if lo <= t <= hi), None)
                if st is not None:
                    e = [n[b] * t / tot for b in range(4)]
                    chi = sum((os_[0][b] - e[b]) ** 2 / e[b] for b in range(4))
                    gc = (n[1] + n[2]) / tot
                    x = (os_[0][1] + os_[0][2]) / t - gc
                    v = summ.setdefault((mate, st), [0, 0.0, 0.0, 0.0, 0.0])
                    v[0] += 1
                    v[1] += chi
                    v[2] += x
                    v[3] += x * x
                    v[4] += gc * (1 - gc) / t
        per_mate.append(out)
    if len(per_mate) == 2 and len(per_mate[0]) == len(per_mate[1]):
        for (k1, d1), (_, d2) in zip(*per_mate):
            if d1 is None or d2 is None:
                continue
            a = pairs.setdefault(k1, [0] + [0.0] * 33)
            a[0] += 1
            for i in range(3):
                a[1 + i] += d1[i]
                a[4 + i] += d2[i]
                for j in range(3):
                    a[7 + 3 * i + j] += d1[i] * d2[j]
                    a[16 + 3 * i + j] += d1[i] * d1[j]
                    a[25 + 3 * i + j] += d2[i] * d2[j]
    mom = ["n", "s_cg", "s_tg", "s_gg"] + [f"p_{a}_{b}" for a, b in
                                            (("cg", "cg"), ("cg", "tg"), ("cg", "gg"), ("tg", "tg"), ("tg", "gg"), ("gg", "gg"))] + ["s_read_gc"]
    mom += [f"o_{b}" for b in "ACGT"] + [f"n_{b}" for b in "ACGT"]
    write_tsv(os.path.join(outdir, "channel.tsv"), ["mate", "class", "gc_bin", "selection"] + mom,
              [[m, k, g, sel, a[0]] + [fmt(x, 10) for x in a[1:11]] + a[11:] for (m, k, g, sel), a in sorted(acc.items())])
    names = ("cg", "tg", "gg")
    write_tsv(os.path.join(outdir, "channel_pairs.tsv"),
              ["class1", "n"] + [f"s1_{x}" for x in names] + [f"s2_{x}" for x in names]
              + [f"x_{a}_{b}" for a in names for b in names] + [f"p1_{a}_{b}" for a in names for b in names]
              + [f"p2_{a}_{b}" for a in names for b in names],
              [[k, a[0]] + [fmt(x, 10) for x in a[1:]] for k, a in sorted(pairs.items())])
    rows = []
    for (m, st), v in sorted(summ.items()):
        lo, hi = CHANNEL_STRATA[st]
        mean = v[2] / v[0]
        var = v[3] / v[0] - mean * mean
        rows.append([m, bin_label(lo, hi + 1), v[0], fmt(v[1] / v[0]), fmt(mean), fmt(var / (v[4] / v[0]))])
    write_tsv(os.path.join(outdir, "channel_transitions.tsv"), ["mate", "quality", "from", "same"],
              [[m, ord(ch) - 33, v[0], v[1]] for (m, ch), v in sorted(trans.items())])
    write_tsv(os.path.join(outdir, "channel_summary.tsv"),
              ["mate", "low_calls", "reads", "mean_chi2", "mean_cg_excess", "cg_variance_ratio"], rows)


# ---------------------------------------------------------------- homopolymer

# Homopolymer effects (#36): runs of one base of HPE_MIN or more, length
# bins from the lower edges HPE_LEN, offsets after a run's end (1: the
# first cycle after it) from the lower edges HPE_AFTER, cycles before the
# read's first such run from HPE_BEFORE.
HPE_MIN = 8
HPE_LEN = (8, 10, 12, 14, 16, 20)
HPE_AFTER = (1, 2, 3, 6, 11, 21, 41, 81)
HPE_BEFORE = (1, 6, 21)
HPE_CAP = 40
# The dispersion of the effect between reads: the low calls in the HPE_WIN
# cycles from HPE_GAP after the end of a read's one run of A or T (of
# HPE_DISP_MIN or more), against those of reads without a run at the same
# cycles.
HPE_DISP_MIN = 8
HPE_GAP = 10
HPE_WIN = 30


def edge_bin(edges, x):
    """The index of the bin of x among the lower edges edges (x >= edges[0])."""
    return sum(1 for e in edges if x >= e) - 1


def edge_label(edges, i):
    if i == len(edges) - 1:
        return f"{edges[i]}+"
    return str(edges[i]) if edges[i + 1] == edges[i] + 1 else bin_label(edges[i], edges[i + 1])


def long_runs(s):
    """The runs of one of A, C, G, T of HPE_MIN or more in s: (start, end,
    length, "AT" or "CG")."""
    return [(m.start(), m.end(), m.end() - m.start(), "AT" if m.group()[0] in "AT" else "CG")
            for m in HP_RE.finditer(s) if m.end() - m.start() >= HPE_MIN]


def homopolymer_stats(outdir, paths, fit_path, classes=False):
    lower, _ = read_classes(fit_path)
    heads = read_heads(fit_path)
    low_chars = [chr(33 + q) for q in lower]
    nl = len(lower)
    acc = {}  # (mate, base, length bin, region, offset bin) -> [cycles, obs..., exp...]
    longest = {}  # (mate, base, length bin) -> reads, by the read's longest run
    run_n = {}  # (mate, base, length capped at HPE_CAP) -> runs
    positions = {}  # mate -> read positions (cycles of all reads)
    cycles = {}  # (mate, cycle) -> [reads, sum of Q, calls of each lower bin], all reads
    same = {}  # (mate, lower bin) -> [cycles in it with a next one, of them followed by it], after the head
    lowcounts = {}  # (mate, lower-bin calls after the head) -> reads
    free = {}  # (mate, calls of each lower bin after the head) -> reads without a run of A or T
    disp = {}  # (mate, length bin) -> [reads, sum k, sum k^2, sum of the free mean, sum of the free variance]
    free1 = []  # by read 1: its calls of each lower bin after the head, None with a run of A or T
    low1 = []  # by read 1: its calls below Q30 and below Q20
    free_pairs = {}  # (read 1's calls, read 2's) -> pairs of which neither mate has a run of A or T
    run_win = {}  # (mate, end, calls of each lower bin in [head, end)) -> reads with a run of A or T, end = its first's start - HPE_RUN_GAP
    rates = {}  # mate -> by cycle, each lower bin's rate in reads without a run
    low_pairs = {"all": ([], [], [], []), "free": ([], [], [], [])}  # the mates' calls below Q30 and Q20
    for mate, path in enumerate(paths, start=1):
        h = heads[mate]
        # Pass 1: the rate of each lower bin by cycle in reads without a run.
        base_n, base_o = [], []
        win = []  # by window start: [reads, sum k, sum k^2] of the lower-bin calls of reads without a run
        reads = 0
        for s, q in fastq_records(path):
            reads += 1
            for c, ch in enumerate(q):
                a = cycles.get((mate, c + 1))
                if a is None:
                    a = cycles[(mate, c + 1)] = [0] * (2 + nl)
                a[0] += 1
                a[1] += ord(ch) - 33
                for b in range(nl):
                    a[2 + b] += ch == low_chars[b]
            for c in range(h, len(q) - 1):
                if q[c] in low_chars:
                    a = same.setdefault((mate, q[c]), [0, 0])
                    a[0] += 1
                    a[1] += q[c + 1] == q[c]
            k = (mate, sum(1 for ch in q[h:] if ch in low_chars))
            lowcounts[k] = lowcounts.get(k, 0) + 1
            runs = long_runs(s)
            fk = None
            at = [r for r in runs if r[3] == "AT"]
            if not at:
                fk = tuple(q.count(ch, h) for ch in low_chars)
                free[(mate,) + fk] = free.get((mate,) + fk, 0) + 1
            elif classes and at[0][0] - HPE_RUN_GAP - h >= HPE_RUN_WIN:
                e = at[0][0] - HPE_RUN_GAP
                k = (mate, e) + tuple(q.count(ch, h, e) for ch in low_chars)
                run_win[k] = run_win.get(k, 0) + 1
            l30 = sum(q.count(ch) for ch in BELOW30)
            l20 = sum(q.count(ch) for ch in BELOW30[:20])
            if mate == 1:
                free1.append(fk)
                low1.append((l30, l20))
            elif reads <= len(free1):
                i = reads - 1
                sets = ("all", "free") if fk is not None and free1[i] is not None else ("all",)
                for x in sets:
                    a = low_pairs[x]
                    a[0].append(low1[i][0])
                    a[1].append(l30)
                    a[2].append(low1[i][1])
                    a[3].append(l20)
                if classes and len(sets) == 2:
                    k = (free1[i], fk)
                    free_pairs[k] = free_pairs.get(k, 0) + 1
            if runs:
                continue
            pre = [0]
            for ch in q:
                pre.append(pre[-1] + (ch in low_chars))
            while len(win) < len(q) - HPE_WIN + 1:
                win.append([0, 0, 0])
            for w in range(h, len(q) - HPE_WIN + 1):
                x = pre[w + HPE_WIN] - pre[w]
                a = win[w]
                a[0] += 1
                a[1] += x
                a[2] += x * x
            while len(base_n) < len(q):
                base_n.append(0)
                base_o.append([0] * nl)
            for c in range(h, len(q)):
                base_n[c] += 1
                ch = q[c]
                for b in range(nl):
                    if ch == low_chars[b]:
                        base_o[c][b] += 1
        rate = [[o / n if n else 0.0 for o in os_] for n, os_ in zip(base_n, base_o)]
        rates[mate] = rate
        longest[(mate, "none", -1)] = reads
        # Pass 2: reads with a run, against that rate at the same cycles.
        for s, q in fastq_records(path):
            positions[mate] = positions.get(mate, 0) + len(s)
            runs = long_runs(s)
            for r in runs:
                k = (mate, r[3], min(r[2], HPE_CAP))
                run_n[k] = run_n.get(k, 0) + 1
            if not runs:
                continue
            top = max(runs, key=lambda r: (r[2], r[0]))
            k = (mate, top[3], edge_bin(HPE_LEN, top[2]))
            longest[k] = longest.get(k, 0) + 1
            # dispersion: one run, of A or T, the window inside the read
            w = runs[0][1] + HPE_GAP
            if len(runs) == 1 and runs[0][3] == "AT" and runs[0][2] >= HPE_DISP_MIN and w >= h and w < len(win) and win[w][0]:
                x = sum(1 for ch in q[w:w + HPE_WIN] if ch in low_chars)
                n0, s1, s2 = win[w]
                a = disp.setdefault((mate, edge_bin(HPE_LEN, runs[0][2])), [0, 0, 0, 0.0, 0.0])
                a[0] += 1
                a[1] += x
                a[2] += x * x
                a[3] += s1 / n0
                a[4] += s2 / n0 - (s1 / n0) ** 2
            # Each base class's cycles, governed by its own runs
            # (illumina.HomopolymerEffect).
            for x in ("AT", "CG"):
                xr = [r for r in runs if r[3] == x]
                if not xr:
                    continue
                first = xr[0]
                for c in range(h, min(len(q), len(rate))):
                    gov = None  # the longest run that ended before c (the latest of equals)
                    for r in xr:
                        if r[1] <= c and (gov is None or r[2] >= gov[2]):
                            gov = r
                    inside = next((r for r in xr if r[0] <= c < r[1]), None)
                    if gov is not None:
                        key = (mate, x, edge_bin(HPE_LEN, gov[2]), "after", edge_bin(HPE_AFTER, c - gov[1] + 1))
                    elif inside is not None:
                        key = (mate, x, edge_bin(HPE_LEN, inside[2]), "in", 0)
                    else:
                        key = (mate, x, edge_bin(HPE_LEN, first[2]), "before", edge_bin(HPE_BEFORE, first[0] - c))
                    a = acc.setdefault(key, [0] + [0.0] * (2 * nl))
                    a[0] += 1
                    ch = q[c]
                    for b in range(nl):
                        a[1 + b] += ch == low_chars[b]
                        a[1 + nl + b] += rate[c][b]
    rows = []
    for (m, base, li, region, oi), a in sorted(acc.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], ["before", "in", "after"].index(kv[0][3]), kv[0][4])):
        off = "-" if region == "in" else edge_label(HPE_AFTER if region == "after" else HPE_BEFORE, oi)
        rows.append([m, base, edge_label(HPE_LEN, li), region, off, a[0]] + [int(x) for x in a[1:1 + nl]] + [fmt(x) for x in a[1 + nl:]])
    write_tsv(os.path.join(outdir, "homopolymer.tsv"),
              ["mate", "base", "length", "region", "offset", "cycles"] + [f"obs_q{q}" for q in lower] + [f"exp_q{q}" for q in lower],
              rows)
    write_tsv(os.path.join(outdir, "homopolymer_runs.tsv"), ["mate", "base", "length", "runs", "positions"],
              [[m, base, L, v, positions[m]] for (m, base, L), v in sorted(run_n.items())])
    write_tsv(os.path.join(outdir, "homopolymer_cycles.tsv"), ["mate", "cycle", "reads", "sum_q"] + [f"n_q{q}" for q in lower],
              [[m, c] + a for (m, c), a in sorted(cycles.items())])
    write_tsv(os.path.join(outdir, "homopolymer_same.tsv"), ["mate", "quality", "from", "same"],
              [[m, ord(ch) - 33, a[0], a[1]] for (m, ch), a in sorted(same.items())])
    write_tsv(os.path.join(outdir, "homopolymer_lowcounts.tsv"), ["mate", "low_calls", "reads"],
              [[m, k, v] for (m, k), v in sorted(lowcounts.items())])
    write_tsv(os.path.join(outdir, "homopolymer_free.tsv"), ["mate"] + [f"n_q{q}" for q in lower] + ["reads"],
              [list(k) + [v] for k, v in sorted(free.items())])
    write_tsv(os.path.join(outdir, "homopolymer_dispersion.tsv"),
              ["mate", "length", "reads", "window", "mean_k", "var_k", "free_mean_k", "free_var_k"],
              [[m, edge_label(HPE_LEN, li), a[0], HPE_WIN, fmt(a[1] / a[0]), fmt(a[2] / a[0] - (a[1] / a[0]) ** 2),
                fmt(a[3] / a[0]), fmt(a[4] / a[0])] for (m, li), a in sorted(disp.items())])
    write_tsv(os.path.join(outdir, "homopolymer_reads.tsv"), ["mate", "base", "length", "reads"],
              [[m, base, "-" if li < 0 else edge_label(HPE_LEN, li), v] for (m, base, li), v in sorted(longest.items())])
    pairs = [["all", len(low_pairs["all"][0])], ["free", len(low_pairs["free"][0])]]
    write_tsv(os.path.join(outdir, "homopolymer_pairs.tsv"), ["pairs", "count", "lowq30_count_correlation", "lowq20_count_correlation"],
              [[x, n, fmt(statistics.correlation(*low_pairs[x][:2])), fmt(statistics.correlation(*low_pairs[x][2:]))] for x, n in pairs])
    if classes:
        free_classes(outdir, lower, fit_path, free, free_pairs, run_win, rates, heads)


HPE_EM_ITERS = 400  # the classes of the reads without a run (as fit_illumina.py)
# The class weights of reads with a run of A or T of HPE_MIN or more: the
# calls of their cycles from the head to HPE_RUN_GAP before their first
# such run (beyond the effect's reach), of reads with HPE_RUN_WIN such
# cycles or more.
HPE_RUN_GAP = 20
HPE_RUN_WIN = 10


def em_classes(rows, w, mult, lam_all):
    """The Poisson-mixture EM of fit_illumina.py over rows (counts, reads),
    started from classes (w, mult) of expected calls lam_all per read and
    kept in their order: (weights, multipliers relative to the rows' mean
    calls, those mean calls)."""
    tot = sum(n for _, n in rows)
    nb = len(lam_all)
    lam = [sum(c[b] * n for c, n in rows) / tot for b in range(nb)]
    K = len(w)
    m = [[mult[k][b] * lam_all[b] / lam[b] for b in range(nb)] for k in range(K)]
    w = list(w)
    for _ in range(HPE_EM_ITERS):
        a = [[math.log(max(m[k][b], 1e-300) * lam[b]) for b in range(nb)] for k in range(K)]
        c0 = [math.log(w[k]) - sum(m[k][b] * lam[b] for b in range(nb)) for k in range(K)]
        sw = [0.0] * K
        sn = [[0.0] * nb for _ in range(K)]
        for counts, n in rows:
            lp = [c0[k] + sum(x * y for x, y in zip(counts, a[k])) for k in range(K)]
            mx = max(lp)
            e = [math.exp(v - mx) for v in lp]
            z = sum(e)
            for k in range(K):
                r = n * e[k] / z
                sw[k] += r
                for b, x in enumerate(counts):
                    if x:
                        sn[k][b] += r * x
        w = [x / tot for x in sw]
        m = [[max(sn[k][b] / (sw[k] * lam[b]), 1e-300) if sw[k] else m[k][b] for b in range(nb)] for k in range(K)]
    levels = [sum(mk) for mk in m]
    if levels != sorted(levels):
        raise SystemExit(f"refitted read classes out of order: {levels}")
    return w, m, lam


def run_weights(rows, w, mult, lam, rate, h):
    """The class weights of reads with a run by EM over rows (end, counts,
    reads): the calls of cycles h to end of a read of class k are Poisson,
    of mean mult[k][b] lam[b] times the share of the run-free reads' calls
    of bin b at those cycles (rate), with the classes' multipliers fixed;
    started from w."""
    nb = len(lam)
    tot_rate = [sum(r[b] for r in rate[h:]) for b in range(nb)]
    cum = {}
    for e, _, _ in rows:
        if e not in cum:
            cum[e] = [lam[b] * sum(r[b] for r in rate[h:e]) / tot_rate[b] for b in range(nb)]
    K = len(w)
    pre = []  # per row: the classes' log-likelihoods
    for e, counts, n in rows:
        ex = cum[e]
        l = []
        for k in range(K):
            t = 0.0
            for x, mb, eb in zip(counts, mult[k], ex):
                u = mb * eb
                t += x * math.log(max(u, 1e-300)) - u
            l.append(t)
        mx = max(l)
        pre.append(([math.exp(t - mx) for t in l], n))
    tot = sum(n for _, n in pre)
    w = list(w)
    for _ in range(HPE_EM_ITERS):
        sw = [0.0] * K
        for e, n in pre:
            z = sum(wk * ek for wk, ek in zip(w, e))
            for k in range(K):
                sw[k] += n * w[k] * e[k] / z
        w = [x / tot for x in sw]
    return w, tot


def free_classes(outdir, lower, fit_path, free, free_pairs, run_win, rates, heads):
    """The read classes of the reads without a run of A or T of HPE_MIN or
    more, those of reads with one, and the mates' joint class weights of the
    pairs without one (illumina.HomopolymerEffect Weight, Mult and
    RunWeight, Pairs.HomopolymerJoint): each mate's classes by em_classes
    started from FIT.tsv's; the weights of reads with a run by run_weights
    from their cycles more than HPE_RUN_GAP before it (run_win), started
    from those of reads without; then the joint weights W[k1][k2] by the EM
    of pair_stats over the pairs neither mate of which has a run, with the
    classes' likelihoods fixed, started from independent mates."""
    _, fits = read_classes(fit_path)
    nl = len(lower)
    out, run_w, run_n = {}, {}, {}
    for m in (1, 2):
        rows = [(k[1:], n) for k, n in sorted(free.items()) if k[0] == m]
        cls, lam_all = fits[m]
        w, mult, lam = em_classes(rows, [c[0] for c in cls], [list(c[1:]) for c in cls], lam_all)
        out[m] = (w, mult, lam)
        rr = [(k[1], k[2:], n) for k, n in sorted(run_win.items()) if k[0] == m]
        run_w[m], run_n[m] = run_weights(rr, w, mult, lam, rates[m], heads[m])
    # Each pair's likelihood under each class of each mate, scaled to its
    # largest; classes below 1e-12 of it left out.
    rows = []
    for (c1, c2), n in sorted(free_pairs.items()):
        ls = []
        for m, counts in ((1, c1), (2, c2)):
            w, mult, lam = out[m]
            l = []
            for mk in mult:
                t = -sum(math.lgamma(x + 1) for x in counts)
                for x, mb, la in zip(counts, mk, lam):
                    u = mb * la
                    t += x * math.log(u) - u
                l.append(t)
            mx = max(l)
            ls.append((mx, [(k, math.exp(t - mx)) for k, t in enumerate(l) if t - mx > -27.6]))
        rows.append((ls[0][0] + ls[1][0], ls[0][1], ls[1][1], n))
    w1, w2 = out[1][0], out[2][0]
    K1, K2 = len(w1), len(w2)
    tot = sum(r[3] for r in rows)

    def step(W):
        S = [[0.0] * K2 for _ in range(K1)]
        ll = 0.0
        for mx, e1, e2, n in rows:
            z = 0.0
            for i, a in e1:
                Wi = W[i]
                z += a * sum(Wi[j] * b for j, b in e2)
            ll += n * (mx + math.log(z))
            c = n / z
            for i, a in e1:
                Wi, Si, ca = W[i], S[i], c * a
                for j, b in e2:
                    Si[j] += ca * Wi[j] * b
        return [[S[i][j] / tot for j in range(K2)] for i in range(K1)], ll

    W = [[w1[i] * w2[j] for j in range(K2)] for i in range(K1)]
    _, ll_indep = step(W)
    for _ in range(PAIR_EM_ITERS):
        W, ll = step(W)
    head = ["kind", "mate", "class", "class_r2", "weight"] + [f"mult_q{q}" for q in lower]
    body = [["class", m, k, "-", fmt(out[m][0][k], 8)] + [fmt(v, 8) for v in out[m][1][k]]
            for m in (1, 2) for k in range(len(out[m][0]))]
    body += [["run_class", m, k, "-", fmt(run_w[m][k], 8)] + ["-"] * nl for m in (1, 2) for k in range(len(run_w[m]))]
    body += [["joint", "pair", i, j, fmt(W[i][j], 8)] + ["-"] * nl for i in range(K1) for j in range(K2)]
    write_tsv(os.path.join(outdir, "homopolymer_free_classes.tsv"), head, body)
    summary = [["pairs_free", tot], ["distinct_count_tuples", len(rows)], ["loglik_independent", fmt(ll_indep, 10)],
               ["loglik_coupled", fmt(ll, 10)], ["em_iterations", PAIR_EM_ITERS]]
    for m in (1, 2):
        summary += [[f"free_reads_r{m}", sum(n for k, n in free.items() if k[0] == m)], [f"run_reads_r{m}", run_n[m]]]
    write_tsv(os.path.join(outdir, "homopolymer_free_summary.tsv"), ["key", "value"], summary)


# ---------------------------------------------------------------- pairs

PAIR_EM_ITERS = 300
# The quality characters below Q30 (Phred+33), in increasing order.
BELOW30 = [chr(33 + q) for q in range(30)]


def pair_stats(outdir, paths, fit_path):
    """Joint read classes of the mates (#35).

    The classes of each mate (fit_illumina.py, fitted to that mate's reads
    alone) give every read a likelihood under each class: Poisson counts of
    each lower bin b with means m_kb * lambda_b. The pair's classes (k1, k2)
    get weights W[k1][k2], fitted by EM to the pairs' counts with those
    likelihoods fixed, starting from independent mates (w1[k1] w2[k2]).
    pair_classes.tsv holds W (and the log-likelihoods of independent and
    coupled mates); fit_illumina.py rakes it to the per-mate weights.
    pair_summary.tsv holds the measured coupling: the correlation of the
    mates' counts of bases below Q30 and below Q20 (on NovaSeq Q11 + Q25 +
    Q2 and Q11 + Q2).
    """
    lower, fits = read_classes(fit_path)
    h1, h2 = read_heads(fit_path).values()
    nl = len(lower)
    low_chars = [chr(33 + q) for q in lower]
    pairs = {}
    low30, low20 = ([], []), ([], [])
    for (s1, q1), (s2, q2) in zip(fastq_records(paths[0]), fastq_records(paths[1])):
        k = tuple(q1.count(ch, h1) for ch in low_chars) + tuple(q2.count(ch, h2) for ch in low_chars)
        pairs[k] = pairs.get(k, 0) + 1
        for i, q in enumerate((q1, q2)):
            low30[i].append(sum(q.count(ch) for ch in BELOW30))
            low20[i].append(sum(q.count(ch) for ch in BELOW30[:20]))
    rows = []
    for key, n in sorted(pairs.items()):
        ls = []
        for mate, counts in ((1, key[:nl]), (2, key[nl:])):
            classes, lam = fits[mate]
            l = []
            for _, *mult in classes:
                t = 0.0
                for x, m, la in zip(counts, mult, lam):
                    u = m * la
                    t = t + x * math.log(u) - u
                for x in counts:
                    t -= math.lgamma(x + 1)
                l.append(t)
            mx = max(l)
            ls.append((mx, [math.exp(t - mx) for t in l]))
        rows.append((ls, n))
    w1 = [c[0] for c in fits[1][0]]
    w2 = [c[0] for c in fits[2][0]]
    K1, K2 = len(w1), len(w2)
    W = [[w1[i] * w2[j] for j in range(K2)] for i in range(K1)]
    tot = sum(n for _, n in rows)

    def step(W):
        S = [[0.0] * K2 for _ in range(K1)]
        ll = 0.0
        for ((m1, e1), (m2, e2)), n in rows:
            p = [[W[i][j] * e1[i] * e2[j] for j in range(K2)] for i in range(K1)]
            z = sum(map(sum, p))
            ll += n * (m1 + m2 + math.log(z))
            for i in range(K1):
                for j in range(K2):
                    S[i][j] += n * p[i][j] / z
        return [[S[i][j] / tot for j in range(K2)] for i in range(K1)], ll

    _, ll_indep = step(W)
    for _ in range(PAIR_EM_ITERS):
        W, ll = step(W)
    write_tsv(
        os.path.join(outdir, "pair_classes.tsv"),
        ["class_r1", "class_r2", "weight"],
        [[i, j, fmt(W[i][j], 8)] for i in range(K1) for j in range(K2)],
    )
    write_tsv(
        os.path.join(outdir, "pair_summary.tsv"),
        ["key", "value"],
        [
            ["pairs", tot],
            ["distinct_count_tuples", len(rows)],
            ["loglik_independent", fmt(ll_indep, 10)],
            ["loglik_coupled", fmt(ll, 10)],
            ["em_iterations", PAIR_EM_ITERS],
            ["lowq30_count_correlation", fmt(statistics.correlation(*low30))],
            ["lowq20_count_correlation", fmt(statistics.correlation(*low20))],
        ],
    )


# ---------------------------------------------------------------- sam

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")


def md_flags(md):
    """Per aligned (M) base: '' for a reference match, else the reference base."""
    out = []
    for num, dele, mis in MD_RE.findall(md):
        if num:
            out.extend([""] * int(num))
        elif mis:
            out.append(mis)
    return out


class Rec:
    __slots__ = ("qname", "flag", "rname", "pos", "mapq", "cigar", "seq", "qual", "md", "tlen")

    def __init__(self, f):
        self.qname = f[0]
        self.flag = int(f[1])
        self.rname = f[2]
        self.pos = int(f[3])
        self.mapq = int(f[4])
        self.cigar = f[5]
        self.tlen = int(f[8])
        self.seq = f[9]
        self.qual = f[10]
        self.md = None
        for t in f[11:]:
            if t.startswith("MD:Z:"):
                self.md = t[5:]

    def mate(self):
        return 1 if self.flag & 0x40 else 2

    def usable(self):
        return not (self.flag & 0x904) and self.mapq >= MIN_MAPQ and self.md is not None


def aligned_bases(rec):
    """Yield (ref_pos, query_index, cycle, base, phred, ref_mismatch_base)."""
    flags = md_flags(rec.md)
    L = len(rec.seq)
    rev = rec.flag & 0x10
    qi, rp, k = 0, rec.pos, 0
    for n, op in CIGAR_RE.findall(rec.cigar):
        n = int(n)
        if op in "M=X":
            for _ in range(n):
                cyc = L - 1 - qi if rev else qi
                yield rp, qi, cyc, rec.seq[qi], ord(rec.qual[qi]) - 33, flags[k]
                qi += 1
                rp += 1
                k += 1
        elif op in "IS":
            qi += n
        elif op in "DN":
            rp += n


def indels(rec):
    """Return (ref_start, ref_end, {(op, ref_pos, length)}) of an alignment."""
    rp, out = rec.pos, set()
    for n, op in CIGAR_RE.findall(rec.cigar):
        n = int(n)
        if op in "M=X":
            rp += n
        elif op == "I":
            out.add(("I", rp, n))
        elif op == "D":
            out.add(("D", rp, n))
            rp += n
        elif op == "N":
            rp += n
    return rec.pos, rp, out


# Indels closer than this to either mate's alignment end are not compared:
# the aligner may soft-clip there instead.
INDEL_MARGIN = 10


def sam_stats(outdir, stream):
    # err[mate][cycle][phred] = [aligned, mismatches]
    err = {1: {}, 2: {}}
    subs = {}  # (phred, reference base, read base), both in read orientation -> count
    nalign = {1: [0, 0], 2: [0, 0]}  # N bases among aligned positions, aligned positions
    indel = {m: {"aligned": 0, "ins_events": 0, "ins_bases": 0, "del_events": 0, "del_bases": 0, "reads": 0} for m in (1, 2)}
    ov_bases, ov_err = {}, {}  # (mate, phred) -> count
    ov = {"positions": 0, "concordant_nonref": 0, "discordant_both_nonref": 0, "pairs": 0,
          "indel_positions": 0, "indel_concordant": 0, "indel_discordant": 0}
    inserts = {}
    counts = {"records": 0, "primary": 0, "primary_mapped": 0, "usable": 0, "pairs": 0, "proper_usable_pairs": 0}

    def account(rec):
        m = rec.mate()
        e = err[m]
        ix = indel[m]
        ix["reads"] += 1
        for n, op in CIGAR_RE.findall(rec.cigar):
            if op == "I":
                ix["ins_events"] += 1
                ix["ins_bases"] += int(n)
            elif op == "D":
                ix["del_events"] += 1
                ix["del_bases"] += int(n)
            elif op in "M=X":
                ix["aligned"] += int(n)
        for _, _, cyc, base, q, refb in aligned_bases(rec):
            nalign[m][1] += 1
            if base == "N":
                nalign[m][0] += 1
                continue
            if refb == "N":
                continue
            d = e.setdefault(cyc, {})
            a = d.setdefault(q, [0, 0])
            a[0] += 1
            ref = refb or base
            if rec.flag & 0x10:
                k = (q, COMP.get(ref, ref), COMP.get(base, base))
            else:
                k = (q, ref, base)
            subs[k] = subs.get(k, 0) + 1
            if refb:
                a[1] += 1

    def overlap(r1, r2):
        pos1 = {}
        for rp, _, _, base, q, refb in aligned_bases(r1):
            pos1[rp] = (base, q, refb)
        hit = False
        for rp, _, _, base2, q2, refb2 in aligned_bases(r2):
            t = pos1.get(rp)
            if t is None:
                continue
            base1, q1, refb1 = t
            if base1 == "N" or base2 == "N" or refb1 == "N" or refb2 == "N":
                continue
            hit = True
            ov["positions"] += 1
            for k in ((1, q1), (2, q2)):
                ov_bases[k] = ov_bases.get(k, 0) + 1
            if refb1 and refb2:
                if base1 == base2:
                    ov["concordant_nonref"] += 1
                else:
                    ov["discordant_both_nonref"] += 1
            elif refb1:
                ov_err[(1, q1)] = ov_err.get((1, q1), 0) + 1
            elif refb2:
                ov_err[(2, q2)] = ov_err.get((2, q2), 0) + 1
        if hit:
            ov["pairs"] += 1
        s1, e1, i1 = indels(r1)
        s2, e2, i2 = indels(r2)
        lo, hi = max(s1, s2) + INDEL_MARGIN, min(e1, e2) - INDEL_MARGIN
        if hi > lo:
            ov["indel_positions"] += hi - lo
            for mine, other in ((i1, i2), (i2, i1)):
                for ev in mine:
                    if lo <= ev[1] < hi:
                        if ev in other:
                            ov["indel_concordant"] += 1  # counted once per mate
                        else:
                            ov["indel_discordant"] += 1

    def pair(group):
        counts["pairs"] += 1
        prim = {}
        for rec in group:
            if not (rec.flag & 0x900):
                prim[rec.mate()] = rec
        r1, r2 = prim.get(1), prim.get(2)
        for r in (r1, r2):
            if r is not None and r.usable():
                account(r)
        if r1 and r2 and r1.usable() and r2.usable() and r1.flag & 0x2 and r1.rname == r2.rname:
            counts["proper_usable_pairs"] += 1
            t = abs(r1.tlen)
            inserts[t] = inserts.get(t, 0) + 1
            overlap(r1, r2)

    group, name = [], None
    for line in stream:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        counts["records"] += 1
        rec = Rec(f)
        if not (rec.flag & 0x900):
            counts["primary"] += 1
            if not (rec.flag & 0x4):
                counts["primary_mapped"] += 1
                if rec.usable():
                    counts["usable"] += 1
        if f[0] != name:
            if group:
                pair(group)
            group, name = [], f[0]
        group.append(rec)
    if group:
        pair(group)

    # per cycle x quality
    rows = []
    by_q = {}
    for m in (1, 2):
        for cyc in sorted(err[m]):
            for q in sorted(err[m][cyc]):
                a, k = err[m][cyc][q]
                rows.append([m, cyc + 1, q, a, k])
                t = by_q.setdefault((m, q), [0, 0])
                t[0] += a
                t[1] += k
    write_tsv(os.path.join(outdir, "errors_cycle.tsv"), ["mate", "cycle", "phred", "aligned", "mismatches"], rows)
    write_tsv(
        os.path.join(outdir, "substitutions.tsv"),
        ["phred", "ref", "aligned", "to_A", "to_C", "to_G", "to_T"],
        [
            [q, ref, sum(subs.get((q, ref, b), 0) for b in "ACGT")] + [subs.get((q, ref, b), 0) if b != ref else 0 for b in "ACGT"]
            for q in sorted({k[0] for k in subs})
            for ref in "ACGT"
        ],
    )

    # Sample variants: the top bin's (Q37 on NovaSeq 6000) mismatch rate
    # less its error rate where mates overlap (variants do not depend on the
    # quality, so this rate is subtracted from every bin). The concordant
    # non-reference rate in the overlap is reported too; it comes from short
    # fragments only.
    pos = ov["positions"]
    concordant = ov["concordant_nonref"] / pos if pos else float("nan")
    top = max((q for _, q in by_q), default=37)
    atop = sum(by_q.get((m, top), [0, 0])[0] for m in (1, 2))
    ktop = sum(by_q.get((m, top), [0, 0])[1] for m in (1, 2))
    obtop = sum(ov_bases.get((m, top), 0) for m in (1, 2))
    oetop = sum(ov_err.get((m, top), 0) for m in (1, 2))
    snp = ktop / atop - oetop / obtop if atop and obtop else float("nan")
    rows = []
    for (m, q) in sorted(by_q):
        a, k = by_q[(m, q)]
        raw = k / a if a else float("nan")
        ob, oe = ov_bases.get((m, q), 0), ov_err.get((m, q), 0)
        rows.append([m, q, a, k, fmt(raw), fmt(max(raw - snp, 0)), ob, oe, fmt(oe / ob) if ob else "nan", fmt(10 ** (-q / 10))])
    for q in sorted({q for _, q in by_q}):
        a = sum(by_q.get((m, q), [0, 0])[0] for m in (1, 2))
        k = sum(by_q.get((m, q), [0, 0])[1] for m in (1, 2))
        ob = sum(ov_bases.get((m, q), 0) for m in (1, 2))
        oe = sum(ov_err.get((m, q), 0) for m in (1, 2))
        raw = k / a if a else float("nan")
        rows.append(["both", q, a, k, fmt(raw), fmt(max(raw - snp, 0)), ob, oe, fmt(oe / ob) if ob else "nan", fmt(10 ** (-q / 10))])
    write_tsv(
        os.path.join(outdir, "errors_quality.tsv"),
        ["mate", "phred", "aligned", "mismatches", "raw_rate", "rate_minus_variants", "overlap_bases", "overlap_errors", "overlap_rate", "phred_rate"],
        rows,
    )

    # insert sizes
    write_tsv(os.path.join(outdir, "insert_sizes.tsv"), ["insert", "pairs"], sorted(inserts.items()))
    vals = []
    for t, n in inserts.items():
        vals.extend([t] * n)
    vals.sort()

    def pct(p):
        return vals[min(len(vals) - 1, int(p * len(vals)))] if vals else 0

    summary = [[k, v] for k, v in counts.items()]
    if vals:
        mu = statistics.fmean(vals)
        sd = statistics.pstdev(vals)
        # robust spread: MAD-based SD and the central 98 % (as in Picard's
        # CollectInsertSizeMetrics, which trims to median +/- 10 MAD)
        med = statistics.median(vals)
        mad = statistics.median([abs(v - med) for v in vals])
        core = [v for v in vals if abs(v - med) <= 10 * mad]
        lv = [math.log(v) for v in core if v > 0]
        lm, ls = statistics.fmean(lv), statistics.pstdev(lv)
        cm = statistics.fmean(core)
        skew = sum((v - cm) ** 3 for v in core) / len(core) / statistics.pstdev(core) ** 3
        summary += [
            ["insert_pairs", len(vals)],
            ["insert_mean", fmt(mu)],
            ["insert_sd", fmt(sd)],
            ["insert_median", med],
            ["insert_mad", mad],
            ["insert_p01", pct(0.01)],
            ["insert_p05", pct(0.05)],
            ["insert_p25", pct(0.25)],
            ["insert_p75", pct(0.75)],
            ["insert_p95", pct(0.95)],
            ["insert_p99", pct(0.99)],
            ["insert_core_pairs", len(core)],
            ["insert_core_mean", fmt(cm)],
            ["insert_core_sd", fmt(statistics.pstdev(core))],
            ["insert_core_skewness", fmt(skew)],
            ["insert_core_log_mean", fmt(lm)],
            ["insert_core_log_sd", fmt(ls)],
            ["insert_below_151", sum(1 for v in vals if v < 151)],
            ["insert_below_302", sum(1 for v in vals if v < 302)],
        ]
    for m in (1, 2):
        ix = indel[m]
        a = ix["aligned"]
        summary += [
            [f"mate{m}_aligned_bases", a],
            [f"mate{m}_ins_events_per_base", fmt(ix["ins_events"] / a)],
            [f"mate{m}_del_events_per_base", fmt(ix["del_events"] / a)],
            [f"mate{m}_ins_bases_per_base", fmt(ix["ins_bases"] / a)],
            [f"mate{m}_del_bases_per_base", fmt(ix["del_bases"] / a)],
            [f"mate{m}_aligned_n_rate", fmt(nalign[m][0] / nalign[m][1])],
        ]
        tot = sum(v[0] for (mm, _), v in by_q.items() if mm == m)
        mis = sum(v[1] for (mm, _), v in by_q.items() if mm == m)
        summary.append([f"mate{m}_raw_mismatch_rate", fmt(mis / tot)])
    summary += [
        ["overlap_pairs", ov["pairs"]],
        ["overlap_positions", pos],
        ["overlap_concordant_nonref", ov["concordant_nonref"]],
        ["overlap_discordant_both_nonref", ov["discordant_both_nonref"]],
        ["concordant_nonref_rate_in_overlap", fmt(concordant)],
        ["variant_rate", fmt(snp)],
        ["overlap_indel_positions", ov["indel_positions"]],
        ["overlap_indel_concordant_events", ov["indel_concordant"] // 2],
        ["overlap_indel_discordant_events", ov["indel_discordant"]],
        ["indel_error_rate_from_overlap", fmt(ov["indel_discordant"] / (2 * ov["indel_positions"])) if ov["indel_positions"] else "nan"],
        ["indel_variant_rate_from_overlap", fmt(ov["indel_concordant"] / 2 / ov["indel_positions"]) if ov["indel_positions"] else "nan"],
    ]
    write_tsv(os.path.join(outdir, "sam_summary.tsv"), ["key", "value"], summary)


# ---------------------------------------------------------------- indels

# Indel errors (#30) from the overlap of the two mates of a proper pair.
# Both mates read the same molecule there, so an indel of the sample (or of
# library preparation) is in both and an indel in one mate only is a
# sequencing error. Indels are left-normalised against the reference (which
# is reconstructed from SEQ, CIGAR and MD) before they are compared, so the
# same indel placed differently in a repeat by the aligner matches.
#
# Biases: only the overlap is measured, the cycles from (insert - read
# length) to the end of both mates, so late cycles are over-represented and
# the first cycles come only from short inserts (indel_cycles.tsv gives the
# rate by cycle block; indel_summary.tsv the rate over the overlap). Indels
# within INDEL_MARGIN of either mate's alignment end are not compared (the
# aligner may soft-clip them), errors that make a mate unmappable or clip it
# (long indels, MAPQ < 30) are missed, and an error in both mates at one
# place counts as a variant. Left out as alignment artefacts: indels of the
# other mate within INDEL_NEAR bases (the same event placed differently),
# mismatches of the other mate within CLEAN bases (the same difference
# aligned as substitutions), an insertion and a deletion of one mate within
# INDEL_NEAR bases (mismatches aligned as two gaps), indels in a repeat a
# mate ends in, and discordant indels of different pairs within HOTSPOT
# bases (collapsed repeats). Reads generated without indel errors
# (errors: substitutions), measured the same way, give the method's floor.
INDEL_CYCLE_BLOCKS = [(0, 30), (30, 60), (60, 90), (90, 120), (120, 10**6)]
INDEL_NEAR = 10  # an indel of the other mate this close is the same event
HOTSPOT = 50  # discordant indels of two pairs this close are a misaligned repeat
CLEAN = 5  # the other mate must match the reference this far either side of an error
# The model's repeat classes (internal/genomics/illumina, IndelParams):
# homopolymer runs by length, short tandem repeats (units of STR_UNITS
# bases, at least two copies) by copies, and every other place (background,
# per base). The bins are [lo, hi) and must match the Go model's.
# indel_classes.tsv has one row per run length (copies) up to HP_CAP
# (STR_CAP), indel_repeats.tsv the coarser HP_BINS and STR_BINS.
HP_CAP, STR_CAP = 30, 20
HP_EXACT = [(h, h + 1) for h in range(1, HP_CAP)] + [(HP_CAP, 10**6)]
HP_BINS = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 12), (12, 15), (15, 20), (20, 10**6)]
STR_UNITS = range(2, 7)
STR_EXACT = [(c, c + 1) for c in range(2, STR_CAP)] + [(STR_CAP, 10**6)]
STR_BINS = [(2, 3), (3, 5), (5, 7), (7, 10), (10, 10**6)]
SIZE_MAX = 10  # sizes of SIZE_MAX or more are pooled


def bin_of(bins, n):
    for i, (lo, hi) in enumerate(bins):
        if lo <= n < hi:
            return i
    return None


def bin_name(lo, hi):
    if hi >= 10**6:
        return f"{lo}+"
    return str(lo) if hi == lo + 1 else f"{lo}-{hi - 1}"


def ref_segment(rec):
    """The reference bases of rec's alignment span (from SEQ, CIGAR and MD), or None."""
    flags = md_flags(rec.md)
    dels = [d[1:] for _, d, _ in MD_RE.findall(rec.md) if d]
    out, qi, k, di = [], 0, 0, 0
    for n, op in CIGAR_RE.findall(rec.cigar):
        n = int(n)
        if op in "M=X":
            for _ in range(n):
                if k >= len(flags):
                    return None
                out.append(flags[k] or rec.seq[qi])
                qi += 1
                k += 1
        elif op in "IS":
            qi += n
        elif op == "D":
            if di >= len(dels) or len(dels[di]) != n:
                return None
            out.append(dels[di])
            di += 1
        elif op == "N":
            return None
    return "".join(out)


def indel_events(rec):
    """Yield (op, ref_pos, length, inserted bases, cycle, query index) of rec's
    indels. The cycle (0-based, sequencing orientation) is that of the first
    inserted base, or of the base read after a deletion."""
    L = len(rec.seq)
    rev = rec.flag & 0x10
    rp, qi = rec.pos, 0
    for n, op in CIGAR_RE.findall(rec.cigar):
        n = int(n)
        if op in "M=X":
            rp += n
            qi += n
        elif op == "I":
            yield "I", rp, n, rec.seq[qi:qi + n], (L - qi - n if rev else qi), qi
            qi += n
        elif op == "D":
            yield "D", rp, n, "", (L - qi if rev else qi), qi
            rp += n
        elif op == "S":
            qi += n
        elif op == "N":
            rp += n


def unit_of(s):
    """The shortest unit u with s = u * k."""
    for n in range(1, len(s) + 1):
        if len(s) % n == 0 and s[:n] * (len(s) // n) == s:
            return s[:n]
    return s


def normalise(op, p, n, ins, ref, r0):
    """Left-normalise an indel at 1-based p (ref[i - r0] is position i): return
    (p, bases) with bases the deleted or inserted sequence."""
    if op == "D":
        while p - 1 - r0 >= 0 and p + n - 1 - r0 < len(ref) and ref[p - 1 - r0] == ref[p + n - 1 - r0]:
            p -= 1
        return p, ref[p - r0:p + n - r0]
    s = ins
    while p - 1 - r0 >= 0 and ref[p - 1 - r0] == s[-1]:
        s = s[-1] + s[:-1]
        p -= 1
    return p, s


def tract(ref, i, u):
    """Copies of unit u in ref from index i."""
    c = 0
    while ref[i + c * len(u):i + (c + 1) * len(u)] == u:
        c += 1
    return c


def classify(op, s, c_at):
    """The model class of a normalised indel of bases s: (class, copies,
    size). c_at(u) is the copies of unit u at the indel. A run of one base
    (a deletion from it, or an insertion of its base) is "hp" with the run's
    length and the size in bases; a tandem repeat of a unit of STR_UNITS
    bases with at least two copies (the deleted copy included) is "str" with
    its copies and the size in units; anything else is "bg" (background)
    with the size in bases."""
    u = unit_of(s)
    c = c_at(u)
    if len(u) == 1 and c >= 1:
        return "hp", c, len(s), u
    if len(u) in STR_UNITS and c >= 2:
        return "str", c, len(s) // len(u), u
    return "bg", 0, len(s), u


def repeat_tracts(ref, a, b):
    """Yield (class, copies) of the homopolymer runs and short tandem repeat
    tracts lying wholly in ref[a:b] (maximal runs; for each unit length the
    leftmost start of a tract, tracts of one unit length not overlapping)."""
    i = a
    if 0 < i < len(ref) and ref[i - 1] == ref[i]:
        while i < b and ref[i] == ref[i - 1]:
            i += 1
    while i < b:
        j = i
        while j < len(ref) and ref[j] == ref[i]:
            j += 1
        if ref[i] in "ACGT" and j <= b:
            yield "hp", j - i
        i = j
    for k in STR_UNITS:
        nxt = a
        for i in range(a, b - 2 * k + 1):
            if i < nxt:
                continue
            u = ref[i:i + k]
            if ref[i + k:i + 2 * k] != u or unit_of(u) != u or any(ch not in "ACGT" for ch in u):
                continue
            if i >= k and ref[i - k:i] == u:
                continue  # inside a tract that starts before the window
            c = tract(ref, i, u)
            nxt = i + c * k
            if nxt <= b:
                yield "str", c


def poisson_ci(k, conf=0.95):
    """Exact (Garwood) confidence interval of a Poisson mean given count k."""
    a = (1 - conf) / 2

    def cdf(k, mu):  # P(X <= k)
        if k < 0:
            return 0.0
        if mu <= 0:
            return 1.0
        lm = math.log(mu)
        return min(1.0, sum(math.exp(i * lm - mu - math.lgamma(i + 1)) for i in range(k + 1)))

    def solve(f, lo, hi):
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid):
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    hi0 = k + 20 * math.sqrt(k + 1) + 20
    lower = 0.0 if k == 0 else solve(lambda mu: 1 - cdf(k - 1, mu) < a, 0.0, hi0)
    upper = solve(lambda mu: cdf(k, mu) > a, 0.0, hi0)
    return lower, upper


def rate_cols(k, n):
    """k events in n opportunities: rate and its exact 95 % interval."""
    if n <= 0:
        return ["nan", "nan", "nan"]
    lo, hi = poisson_ci(k)
    return [fmt(k / n), fmt(lo / n), fmt(hi / n)]


def indel_stats(outdir, stream):
    t = {
        "pairs": 0, "proper_usable_pairs": 0, "overlap_pairs": 0, "positions": 0,
        "skipped_ref": 0, "excluded_near_other_mate": 0, "excluded_repeat_at_edge": 0,
        "excluded_other_mate_mismatch": 0, "excluded_gap_pair": 0,
    }
    # discordant events: dicts with mate, op, cls, copies, size, bases, cycle, quals, chrom, pos, read
    disc = []
    conc = {}  # (op, class) -> concordant events (counted once)
    cyc_pos = {}  # (mate, block) -> positions
    tracts_n = {}  # (class, bin) -> runs or tracts in the windows (counted once; both mates read each)
    qual_bins = {}  # (mate, phred) -> overlap bases

    def block(c):
        for i, (lo, hi) in enumerate(INDEL_CYCLE_BLOCKS):
            if lo <= c < hi:
                return i
        return len(INDEL_CYCLE_BLOCKS) - 1

    def pair_indels(r1, r2):
        s1, e1, _ = indels(r1)
        s2, e2, _ = indels(r2)
        lo, hi = max(s1, s2) + INDEL_MARGIN, min(e1, e2) - INDEL_MARGIN
        if hi <= lo:
            return
        g1, g2 = ref_segment(r1), ref_segment(r2)
        if g1 is None or g2 is None:
            t["skipped_ref"] += 1
            return
        r0 = min(s1, s2)
        ref = [""] * (max(e1, e2) - r0)
        for g, s in ((g1, s1), (g2, s2)):
            for i, b in enumerate(g):
                ref[s - r0 + i] = ref[s - r0 + i] or b
        ref = "".join(ref)
        if len(ref) != max(e1, e2) - r0:
            t["skipped_ref"] += 1
            return
        t["overlap_pairs"] += 1
        t["positions"] += hi - lo
        for cls, c in repeat_tracts(ref, lo - r0, hi - r0):
            k = (cls, min(c, HP_CAP if cls == "hp" else STR_CAP))
            tracts_n[k] = tracts_n.get(k, 0) + 1
        mism = {1: set(), 2: set()}  # reference positions of each mate's mismatches
        for rec in (r1, r2):
            m = rec.mate()
            for rp, _, cyc, _, q, refb in aligned_bases(rec):
                if refb:
                    mism[m].add(rp)
                if lo <= rp < hi:
                    k = (m, block(cyc))
                    cyc_pos[k] = cyc_pos.get(k, 0) + 1
                    k = (m, q)
                    qual_bins[k] = qual_bins.get(k, 0) + 1
        ev = {}
        for rec in (r1, r2):
            out = {}
            for op, p, n, ins, cyc, qi in indel_events(rec):
                np_, s = normalise(op, p, n, ins, ref, r0)
                if op == "I":
                    qs = [ord(c) - 33 for c in rec.qual[qi:qi + n]]
                else:
                    qs = [ord(c) - 33 for c in rec.qual[max(qi - 1, 0):qi + 1]]
                out[(op, np_, s)] = (p, cyc, qs)
            ev[rec.mate()] = out
        for m, other in ((1, 2), (2, 1)):
            for key, (p, cyc, qs) in ev[m].items():
                op, np_, s = key
                span = len(s) if op == "D" else 0
                if not (lo <= min(p, np_) and max(p, np_) + span <= hi):
                    continue  # the event must lie inside both mates' alignments
                cls, c, size, u = classify(op, s, lambda u: tract(ref, np_ - r0, u))
                if cls != "bg" and np_ + c * len(u) > hi:
                    # a mate ends in the repeat: it cannot show the indel
                    t["excluded_repeat_at_edge"] += 1
                    continue
                if key in ev[other]:
                    if m == 1:
                        conc[(op, cls)] = conc.get((op, cls), 0) + 1
                    continue
                # An indel of the other mate nearby is the same event
                # represented differently, not an error.
                if any(abs(o[1] - np_) <= INDEL_NEAR for o in ev[other]):
                    t["excluded_near_other_mate"] += 1
                    continue
                # An insertion and a deletion of one mate close together are
                # a cluster of mismatches aligned as a pair of gaps (reads
                # generated without indel errors have them at low-quality
                # calls).
                if any(o[0] != op and abs(o[1] - np_) <= INDEL_NEAR for o in ev[m]):
                    t["excluded_gap_pair"] += 1
                    continue
                # Mismatches of the other mate there are the same difference
                # aligned as substitutions.
                if any(np_ - CLEAN <= x < np_ + span + CLEAN for x in mism[other]):
                    t["excluded_other_mate_mismatch"] += 1
                    continue
                disc.append({"mate": m, "op": op, "cls": cls, "copies": c, "size": size, "bases": s, "cycle": cyc,
                             "quals": qs, "chrom": r1.rname, "pos": np_, "read": r1.qname})

    def pair(group):
        t["pairs"] += 1
        prim = {}
        for rec in group:
            if not (rec.flag & 0x900):
                prim[rec.mate()] = rec
        r1, r2 = prim.get(1), prim.get(2)
        if r1 and r2 and r1.usable() and r2.usable() and r1.flag & 0x2 and r1.rname == r2.rname:
            t["proper_usable_pairs"] += 1
            pair_indels(r1, r2)

    group, name = [], None
    for line in stream:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] != name:
            if group:
                pair(group)
            group, name = [], f[0]
        group.append(Rec(f))
    if group:
        pair(group)

    # Hotspots: discordant indels of different pairs within HOTSPOT bases of
    # each other are misalignments in collapsed repeats (at this coverage two
    # errors of independent pairs that close are not expected).
    disc.sort(key=lambda d: (d["chrom"], d["pos"]))
    hot = set()
    for i in range(1, len(disc)):
        a, b = disc[i - 1], disc[i]
        if a["chrom"] == b["chrom"] and b["pos"] - a["pos"] <= HOTSPOT and a["read"] != b["read"]:
            hot.update((i - 1, i))
    t["excluded_hotspot"] = len(hot)
    disc = [d for i, d in enumerate(disc) if i not in hot]
    pos = t["positions"]
    mate_bases = 2 * pos  # each window position is read by both mates
    ins = [d for d in disc if d["op"] == "I"]
    dels = [d for d in disc if d["op"] == "D"]
    summary = [[k, "", v, "", ""] for k, v in t.items()]
    summary.append(["mate_bases", "", mate_bases, "", ""])
    for label, evs in (("indel", disc), ("ins", ins), ("del", dels)):
        summary.append([f"{label}_events", "", len(evs), "", ""])
        summary.append([f"{label}_rate_per_base"] + [len(evs)] + rate_cols(len(evs), mate_bases))
        nb = sum(len(d["bases"]) for d in evs)
        summary.append([f"{label}_bases_per_base"] + [nb] + rate_cols(nb, mate_bases))
        for m in (1, 2):
            k = sum(1 for d in evs if d["mate"] == m)
            summary.append([f"mate{m}_{label}_rate_per_base"] + [k] + rate_cols(k, pos))
        for lab, sel in (("1", lambda n: n == 1), ("2", lambda n: n == 2), ("3+", lambda n: n >= 3)):
            k = sum(1 for d in evs if sel(len(d["bases"])))
            summary.append([f"{label}_length{lab}_rate_per_base"] + [k] + rate_cols(k, mate_bases))
    nc = sum(conc.values())
    summary.append(["concordant_events", "", nc, "", ""])
    summary.append(["concordant_rate_per_position"] + [nc] + rate_cols(nc, pos))
    write_tsv(os.path.join(outdir, "indel_summary.tsv"), ["key", "events", "value", "ci_low", "ci_high"], summary)

    # lengths (bases), errors and the sample's indels (concordant)
    rows = []
    for op in "ID":
        evs = [d for d in disc if d["op"] == op]
        for n in range(1, SIZE_MAX + 1):
            k = sum(1 for d in evs if min(len(d["bases"]), SIZE_MAX) == n)
            rows.append([op, n if n < SIZE_MAX else f"{SIZE_MAX}+", k, fmt(k / len(evs)) if evs else "nan"])
    write_tsv(os.path.join(outdir, "indel_lengths.tsv"), ["op", "length", "events", "fraction"], rows)

    # the model's classes: rate per opportunity (a run, a tract or a base,
    # read once by each mate), and the sizes
    for name, hb, sb in (("indel_classes.tsv", HP_EXACT, STR_EXACT), ("indel_repeats.tsv", HP_BINS, STR_BINS)):
        rows = []
        for op in "ID":
            for cls, bins in (("hp", hb), ("str", sb)):
                for i, (lo, hi) in enumerate(bins):
                    n = 2 * sum(v for (c2, c), v in tracts_n.items() if c2 == cls and lo <= c < hi)
                    k = sum(1 for d in disc if d["op"] == op and d["cls"] == cls and bin_of(bins, d["copies"]) == i)
                    rows.append([op, cls, bin_name(lo, hi), n, k] + rate_cols(k, n))
            k = sum(1 for d in disc if d["op"] == op and d["cls"] == "bg")
            rows.append([op, "bg", "", mate_bases, k] + rate_cols(k, mate_bases))
        write_tsv(os.path.join(outdir, name), ["op", "class", "bin", "opportunities", "events", "rate", "ci_low", "ci_high"], rows)
    rows = []
    for op in "ID":
        for cls in ("hp", "str", "bg"):
            # hp sizes apart for short (< 10) and long runs
            groups = [("", lambda d: True)]
            if cls == "hp":
                groups = [("<10", lambda d: d["copies"] < 10), ("10+", lambda d: d["copies"] >= 10)]
            for gname, sel in groups:
                evs = [d for d in disc if d["op"] == op and d["cls"] == cls and sel(d)]
                for n in range(1, SIZE_MAX + 1):
                    k = sum(1 for d in evs if min(d["size"], SIZE_MAX) == n)
                    rows.append([op, cls, gname, n if n < SIZE_MAX else f"{SIZE_MAX}+", k, fmt(k / len(evs)) if evs else "nan"])
    write_tsv(os.path.join(outdir, "indel_sizes.tsv"), ["op", "class", "runs", "size", "events", "fraction"], rows)
    rows = [[op, cls, conc.get((op, cls), 0)] for op in "ID" for cls in ("hp", "str", "bg")]
    write_tsv(os.path.join(outdir, "indel_concordant.tsv"), ["op", "class", "events"], rows)

    # cycles
    rows = []
    for m in (1, 2, "both"):
        for b, (lo, hi) in enumerate(INDEL_CYCLE_BLOCKS):
            mates = (1, 2) if m == "both" else (m,)
            n = sum(cyc_pos.get((mm, b), 0) for mm in mates)
            ki = sum(1 for d in ins if d["mate"] in mates and block(d["cycle"]) == b)
            kd = sum(1 for d in dels if d["mate"] in mates and block(d["cycle"]) == b)
            rows.append([m, bin_name(lo + 1, hi + 1), n, ki] + rate_cols(ki, n) + [kd] + rate_cols(kd, n))
    write_tsv(os.path.join(outdir, "indel_cycles.tsv"),
              ["mate", "cycles", "bases", "ins", "ins_rate", "ins_low", "ins_high", "del", "del_rate", "del_low", "del_high"], rows)

    # qualities at the errors: inserted bases, and the bases either side of a deletion
    rows = []
    for m in (1, 2, "both"):
        mates = (1, 2) if m == "both" else (m,)
        tot = sum(v for (mm, _), v in qual_bins.items() if mm in mates)
        ni = sum(len(d["quals"]) for d in ins if d["mate"] in mates)
        nd = sum(len(d["quals"]) for d in dels if d["mate"] in mates)
        for q in sorted({q for (mm, q) in qual_bins if mm in mates}):
            n = sum(qual_bins.get((mm, q), 0) for mm in mates)
            qi_ = sum(d["quals"].count(q) for d in ins if d["mate"] in mates)
            qd = sum(d["quals"].count(q) for d in dels if d["mate"] in mates)
            rows.append([m, q, n, fmt(n / tot), qi_, fmt(qi_ / ni) if ni else "nan", qd, fmt(qd / nd) if nd else "nan"])
    write_tsv(os.path.join(outdir, "indel_quality.tsv"),
              ["mate", "phred", "overlap_bases", "fraction", "inserted_bases", "inserted_fraction", "deletion_flank_bases", "deletion_flank_fraction"], rows)

    # every error, for inspection
    write_tsv(os.path.join(outdir, "indel_events.tsv"), ["read", "chrom", "pos", "mate", "op", "bases", "class", "copies", "size", "cycle", "quals"],
              [[d["read"], d["chrom"], d["pos"], d["mate"], d["op"], d["bases"], d["cls"], d["copies"], d["size"], d["cycle"] + 1,
                ",".join(map(str, d["quals"]))] for d in disc])


# ---------------------------------------------------------------- structure

# Reads are grouped by their number of lower-bin bases (Q11 and Q25 on
# NovaSeq 6000; STRATA, [lo, hi)), a stand-in for the read class that both
# real and generated reads have.
STRATA = [(0, 1), (1, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 10**6)]
LAGS = [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50]
# Run (and below-top segment) length bins, [lo, hi).
RUN_BINS = [1, 2, 3, 4, 5, 10, 20, 40, 80, 10**6]
# Cycle blocks of the per-stratum low-call profile (0-based [lo, hi); the
# last two are the cycles before the final one and the final cycle).
SHAPE_BLOCKS = [(0, 1), (1, 3), (3, 10), (10, 30), (30, 60), (60, 90), (90, 120), (120, 140)]
TRANS_BLOCK = 30  # cycle blocks of the transition table
QUAL_BLOCKS = 10  # the classifier's equal cycle blocks (internal/testing)
NOVASEQ_BINS = "2,11,25,37"  # the default bins of structure_stats


def stratum(n):
    for i, (lo, hi) in enumerate(STRATA):
        if lo <= n < hi:
            return i
    return len(STRATA) - 1


def bin_label(lo, hi):
    return f"{lo}-{hi - 1}" if hi < 10**6 else f">={lo}"


def structure_stats(outdir, paths, bins=NOVASEQ_BINS):
    """How the qualities of a read set are arranged along the read (#36).

    bins are the run's quality values, comma-separated in increasing order:
    the no-call, the lower bins (the low calls below) and the top bin (Q2;
    Q11 and Q25; Q37 on NovaSeq 6000). Writes structure.tsv, one row per
    statistic: section, mate, key, value. Sections:
      trans1      P(q[c+1] | q[c]) pooled over cycles (key from>to);
      trans2      P(q[c+2] | q[c], q[c+1]) (key q0q1>q2), for q0, q1 a lower
                  bin or the top bin (second order: is the chain order 1?);
      trans_block P(q[c+1] | q[c]) per block of TRANS_BLOCK cycles (key
                  from>to@first-last), low bins only;
      trans_stratum P(q[c+1] | q[c]) within the reads of each stratum (reads
                  with n lower-bin bases, STRATA; key from>to@n), low bins;
      runs        maximal runs of one bin per read, by length (key bin@len);
      segments    maximal runs of bins below the top bin per read, by
                  length, the share of them ending at the last cycle and
                  their median start cycle;
      dips        isolated low calls per read: top, x, top (key x);
      changes     quality changes per read by type (key from>to), and the
                  mean fraction of adjacent cycles that differ
                  (qual_change_frac, the classifier's feature);
      changes_per_low  changes per lower-bin base within each stratum;
      lag_excess  within each stratum, P(low at c+k | low at c) / P(low at
                  c+k) for low = a lower bin (key n@k): 1 for cycles that
                  are independent given the stratum;
      shape       within each stratum, the low-call fraction of cycle blocks
                  relative to the stratum's mean (key n@first-last): a
                  common shape for every stratum means the read classes
                  share one per-cycle curve;
      strata      the share of reads in each stratum;
      block_sd    the standard deviation over reads of the mean quality of
                  each of QUAL_BLOCKS equal cycle blocks, and of the
                  longest and the final run below Q20 (classifier features).
    """
    vals = [int(x) for x in bins.split(",")]
    if len(vals) < 3 or vals != sorted(set(vals)):
        raise SystemExit(f"structure: bins {bins}: want 3 or more increasing values")
    BINS = "".join(chr(33 + v) for v in vals)
    LOW, TOP = BINS[1:-1], BINS[-1]
    LT = LOW + TOP
    rows = []
    for mate, path in enumerate(paths, start=1):
        reads = 0
        t1 = {}
        t2 = {}
        tb = {}
        ts = {}
        runs = {}
        seg_len = {}
        seg_end = {}
        seg_start = {}
        dips = {ch: 0 for ch in LOW}
        changes = {}
        change_frac = 0.0
        ch_low = {}  # stratum -> [changes, lows]
        nstrat = [0] * len(STRATA)
        # lag excess: per stratum, per lag: [pairs both low, lows at c with c+k < L]
        lag_pairs = {}
        lag_from = {}
        low_by_cycle = {}  # stratum -> per-cycle low counts
        bsum = [0.0] * QUAL_BLOCKS
        bsq = [0.0] * QUAL_BLOCKS
        longest = [0.0, 0.0]
        tail = [0.0, 0.0]
        maxlen = 0
        for _, q in fastq_records(path):
            reads += 1
            L = len(q)
            maxlen = max(maxlen, L)
            lows = [c for c, ch in enumerate(q) if ch in LOW]
            n = len(lows)
            s = stratum(n)
            nstrat[s] += 1
            lc = low_by_cycle.setdefault(s, [])
            while len(lc) < L:
                lc.append(0)
            for c in lows:
                lc[c] += 1
            for a, b in zip(q, q[1:]):
                k = a + b
                t1[k] = t1.get(k, 0) + 1
            for c in range(L - 1):
                if q[c] in LOW:
                    k = (c // TRANS_BLOCK, q[c], q[c + 1])
                    tb[k] = tb.get(k, 0) + 1
                    k = (s, q[c], q[c + 1])
                    ts[k] = ts.get(k, 0) + 1
            for a, b, c3 in zip(q, q[1:], q[2:]):
                k = a + b + c3
                t2[k] = t2.get(k, 0) + 1
            nch = 0
            for ch, g in itertools.groupby(q):
                k = (ch, sum(1 for _ in g))
                runs[k] = runs.get(k, 0) + 1
            c = 0
            while c < L:
                if q[c] != TOP:
                    e = c
                    while e < L and q[e] != TOP:
                        e += 1
                    ln = e - c
                    seg_len[ln] = seg_len.get(ln, 0) + 1
                    if e == L:
                        seg_end[ln] = seg_end.get(ln, 0) + 1
                    seg_start.setdefault(ln, []).append(c)
                    c = e
                else:
                    c += 1
            for a, b, c3 in zip(q, q[1:], q[2:]):
                if a == TOP and c3 == TOP and b in dips:
                    dips[b] += 1
            for a, b in zip(q, q[1:]):
                if a != b:
                    nch += 1
                    k = a + b
                    changes[k] = changes.get(k, 0) + 1
            if L > 1:
                change_frac += nch / (L - 1)
            v = ch_low.setdefault(s, [0, 0])
            v[0] += nch
            v[1] += n
            ls = set(lows)
            for k in LAGS:
                kk = (s, k)
                lag_from[kk] = lag_from.get(kk, 0) + sum(1 for c in lows if c + k < L)
                lag_pairs[kk] = lag_pairs.get(kk, 0) + sum(1 for c in lows if c + k in ls)
            for b in range(QUAL_BLOCKS):
                lo, hi = b * L // QUAL_BLOCKS, (b + 1) * L // QUAL_BLOCKS
                m = sum(ord(ch) - 33 for ch in q[lo:hi]) / max(hi - lo, 1)
                bsum[b] += m
                bsq[b] += m * m
            run = best = 0
            for ch in q:
                if ord(ch) - 33 < 20:
                    run += 1
                    best = max(best, run)
                else:
                    run = 0
            longest[0] += best
            longest[1] += best * best
            tail[0] += run
            tail[1] += run * run
        m = str(mate)

        def add(section, key, value):
            rows.append([section, m, key, fmt(value)])

        for a in BINS:
            tot = sum(t1.get(a + b, 0) for b in BINS)
            for b in BINS:
                if tot:
                    add("trans1", f"Q{ord(a) - 33}>Q{ord(b) - 33}", t1.get(a + b, 0) / tot)
        for a in LT:
            for b in LT:
                tot = sum(t2.get(a + b + x, 0) for x in BINS)
                for x in LT:
                    if tot:
                        add("trans2", f"Q{ord(a) - 33}Q{ord(b) - 33}>Q{ord(x) - 33}", t2.get(a + b + x, 0) / tot)
        for blk in sorted({k[0] for k in tb}):
            lo, hi = blk * TRANS_BLOCK + 1, min((blk + 1) * TRANS_BLOCK, maxlen - 1)
            for a in LOW:
                tot = sum(tb.get((blk, a, b), 0) for b in BINS)
                for b in LT:
                    if tot:
                        add("trans_block", f"Q{ord(a) - 33}>Q{ord(b) - 33}@{lo}-{hi}", tb.get((blk, a, b), 0) / tot)
        for si, (lo, hi) in enumerate(STRATA):
            for a in LOW:
                tot = sum(ts.get((si, a, b), 0) for b in BINS)
                for b in LT:
                    if tot:
                        add("trans_stratum", f"Q{ord(a) - 33}>Q{ord(b) - 33}@{bin_label(lo, hi)}", ts.get((si, a, b), 0) / tot)
        for ch in BINS:
            for lo, hi in zip(RUN_BINS, RUN_BINS[1:]):
                nr = sum(v for (c2, ln), v in runs.items() if c2 == ch and lo <= ln < hi)
                add("runs", f"Q{ord(ch) - 33}@{bin_label(lo, hi)}", nr / reads)
        for lo, hi in zip(RUN_BINS, RUN_BINS[1:]):
            ns = sum(v for ln, v in seg_len.items() if lo <= ln < hi)
            add("segments", f"per_read@{bin_label(lo, hi)}", ns / reads)
            if ns:
                add("segments", f"ending_at_last_cycle@{bin_label(lo, hi)}", sum(v for ln, v in seg_end.items() if lo <= ln < hi) / ns)
                starts = sorted(x for ln, xs in seg_start.items() if lo <= ln < hi for x in xs)
                add("segments", f"median_start_cycle@{bin_label(lo, hi)}", starts[len(starts) // 2] + 1)
        add("segments", "per_read", sum(seg_len.values()) / reads)
        for ch, v in dips.items():
            add("dips", f"Q{ord(ch) - 33}", v / reads)
        for a in BINS:
            for b in BINS:
                if a != b:
                    add("changes", f"Q{ord(a) - 33}>Q{ord(b) - 33}", changes.get(a + b, 0) / reads)
        add("changes", "qual_change_frac", change_frac / reads)
        for si, (lo, hi) in enumerate(STRATA):
            v = ch_low.get(si)
            if v and v[1]:
                add("changes_per_low", bin_label(lo, hi), v[0] / v[1])
            add("strata", bin_label(lo, hi), nstrat[si] / reads)
            lc = low_by_cycle.get(si)
            if not lc or not sum(lc):
                continue
            L = len(lc)
            mean = sum(lc) / L
            for k in LAGS:
                # P(low at c+k | low at c) / P(low at c', c' >= k)
                frm = lag_from.get((si, k), 0)
                later = sum(lc[k:]) / (nstrat[si] * (L - k))
                if frm and later:
                    add("lag_excess", f"{bin_label(lo, hi)}@{k}", lag_pairs[(si, k)] / frm / later)
            blocks = SHAPE_BLOCKS + [(SHAPE_BLOCKS[-1][1], L - 1), (L - 1, L)]
            for a, b in blocks:
                if b > a:
                    add("shape", f"{bin_label(lo, hi)}@{a + 1}-{b}", sum(lc[a:b]) / (b - a) / mean)
        for b in range(QUAL_BLOCKS):
            mu = bsum[b] / reads
            add("block_sd", f"mean_qual_block_{b + 1}/{QUAL_BLOCKS}", math.sqrt(max(bsq[b] / reads - mu * mu, 0)))
        for name, v in (("lowq_longest_run", longest), ("lowq_tail_run", tail)):
            mu = v[0] / reads
            add("block_sd", f"{name}_mean", mu)
            add("block_sd", f"{name}_sd", math.sqrt(max(v[1] / reads - mu * mu, 0)))
    write_tsv(os.path.join(outdir, "structure.tsv"), ["section", "mate", "key", "value"], rows)


class FastaSlices:
    """Reference bases by coordinate, read through the .fai index from a
    memory map (no copy of the genome in memory)."""

    def __init__(self, path):
        self.fai = {}
        with open(path + ".fai", encoding="ascii") as f:
            for line in f:
                name, length, off, lb, lw = line.split("\t")[:5]
                self.fai[name] = (int(length), int(off), int(lb), int(lw))
        self.file = open(path, "rb")
        self.mm = mmap.mmap(self.file.fileno(), 0, access=mmap.ACCESS_READ)

    def bases(self, chrom, start, end):
        """Upper-cased bases [start, end) (0-based) of chrom."""
        length, off, lb, lw = self.fai[chrom]
        end = min(end, length)
        a = off + (start // lb) * lw + start % lb
        b = off + (end // lb) * lw + end % lb
        return self.mm[a:b].replace(b"\n", b"").replace(b"\r", b"").upper()


def gc_percent(b):
    """illumina.GCPercent: the share of G+C among A/C/G/T bases in whole
    percent, rounded half up; None without A/C/G/T bases."""
    gc = b.count(b"G") + b.count(b"C")
    acgt = gc + b.count(b"A") + b.count(b"T")
    if acgt == 0:
        return None, 0
    return (200 * gc + acgt) // (2 * acgt), acgt


def gc_stats(outdir, ref_path, stream):
    ref = FastaSlices(ref_path)
    hist = [0] * 101
    pairs = 0
    lsum = lsq = 0.0
    for line in stream:
        if line.startswith("@"):
            continue
        f = line.split("\t", 10)
        flag = int(f[1])
        if flag & 0x900 or not flag & 0x40:
            continue
        pairs += 1
        if not flag & 0x2 or flag & 0xC or int(f[4]) < MIN_MAPQ or f[6] != "=" or int(f[8]) == 0:
            continue
        tlen = int(f[8])
        # TLEN is the signed outer span; the leftmost mate's is positive.
        start = int(f[3]) - 1 if tlen > 0 else int(f[7]) - 1
        if f[2] not in ref.fai or start < 0:
            continue
        b = ref.bases(f[2], start, start + abs(tlen))
        k, acgt = gc_percent(b)
        if k is None or acgt < 0.9 * abs(tlen):
            continue
        hist[k] += 1
        lsum += abs(tlen)
        lsq += tlen * tlen
    n = sum(hist)
    mean = sum(k * v for k, v in enumerate(hist)) / n if n else 0
    sd = math.sqrt(sum(v * (k - mean) ** 2 for k, v in enumerate(hist)) / n) if n else 0
    write_tsv(os.path.join(outdir, "fragment_gc.tsv"), ["gc_percent", "fragments"], [[k, v] for k, v in enumerate(hist)])
    write_tsv(os.path.join(outdir, "gc_summary.tsv"), ["key", "value"],
              [["pairs", pairs], ["fragments", n], ["mean_gc_percent", fmt(mean)], ["sd_gc_percent", fmt(sd)],
               ["mean_length", fmt(lsum / n if n else 0)],
               ["sd_length", fmt(math.sqrt(max(lsq / n - (lsum / n) ** 2, 0)) if n else 0)]])


# ---------------------------------------------------------------- gcquality

# illumina.GCQuality's bins: lower edges of the read GC bins (the last to 1).
GQ_EDGES = (0.0, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75)
GQ_RUN = re.compile(r"A{%d,}|T{%d,}" % (HPE_MIN, HPE_MIN))
GQ_COMP = str.maketrans("ACGTN", "TGCAN")


def gq_bin(seq):
    """illumina.GCQuality's bin of bases seq (GQ_EDGES), None without
    A/C/G/T."""
    gc = seq.count("G") + seq.count("C")
    acgt = gc + seq.count("A") + seq.count("T")
    if acgt == 0:
        return None
    f = gc / acgt
    i = 0
    while i + 1 < len(GQ_EDGES) and f >= GQ_EDGES[i + 1]:
        i += 1
    return i


def gcquality_stats(outdir, ref_path, fit_path, stream):
    lower, _ = read_classes(fit_path)
    heads = read_heads(fit_path)
    low_chars = [chr(33 + q) for q in lower]
    ref = FastaSlices(ref_path)
    # the top value: the one of FIT.tsv's error_q<q> parameters above the
    # lower bins
    with open(fit_path, encoding="ascii") as f:
        tops = [int(m.group(1)) for m in (re.match(r"error_q(\d+)\t", l) for l in f) if m]
    top = chr(33 + max(tops))
    bins = {}  # (mate, run, bin) -> [reads, below top, n_b..., reads with 10 or more below top]
    share = {}  # (mate, bin) -> reads
    qsum, qn = [0, 0, 0], [0, 0, 0]  # per mate: quality sum, calls
    lowcounts = {}  # (mate, calls below top) -> reads
    below30 = []  # per pair: the mates' calls below Q30
    pairs = used = 0
    recs = []

    def pair(a, b):
        nonlocal used
        if a[1] & 0x40 == b[1] & 0x40:
            return
        for f in (a, b):
            if not f[1] & 0x2 or f[1] & 0xC or f[4] < MIN_MAPQ or f[6] != "=" or f[8] == 0 or abs(f[8]) < len(f[9]):
                return
        tlen = abs(a[8])
        start = min(a[3], b[3]) - 1
        if a[2] not in ref.fai or start < 0:
            return
        frag = ref.bases(a[2], start, start + tlen).decode("ascii")
        if len(frag) < tlen or sum(frag.count(x) for x in "ACGT") < 0.9 * tlen:
            return
        used += 1
        for f in (a, b):
            mate = 1 if f[1] & 0x40 else 2
            n = len(f[9])
            q = f[10]
            if f[1] & 0x10:  # the read is the fragment's end, reverse complemented
                true = frag[tlen - n:].translate(GQ_COMP)[::-1]
                q = q[::-1]
            else:
                true = frag[:n]
            g = gq_bin(true)
            if g is None:
                continue
            run = 1 if GQ_RUN.search(true) else 0
            h = heads[mate]
            c = tuple(q.count(ch, h) for ch in low_chars)
            below = sum(1 for ch in q if ch != top)
            v = bins.get((mate, run, g))
            if v is None:
                v = bins[(mate, run, g)] = [0, 0] + [0] * len(c) + [0]
            v[0] += 1
            v[1] += below
            for i, x in enumerate(c):
                v[2 + i] += x
            v[-1] += below >= 10

    for line in stream:
        if line.startswith("@"):
            continue
        f = line.split("\t", 11)
        flag = int(f[1])
        if flag & 0x900:
            continue
        rec = (f[0], flag, f[2], int(f[3]), int(f[4]), f[5], f[6], int(f[7]), int(f[8]), f[9], f[10])
        s, q = rec[9], rec[10]
        mate = 1 if flag & 0x40 else 2
        qsum[mate] += sum(q.encode("ascii")) - 33 * len(q)
        qn[mate] += len(q)
        k = (mate, sum(1 for ch in q if ch != top))
        lowcounts[k] = lowcounts.get(k, 0) + 1
        if flag & 0x10:
            s = s.translate(GQ_COMP)[::-1]
        if not GQ_RUN.search(s):
            g = gq_bin(s)
            if g is not None:
                k = (1 if flag & 0x40 else 2, g)
                share[k] = share.get(k, 0) + 1
        if recs and recs[0][0] == rec[0]:
            pairs += 1
            pair(recs[0], rec)
            a, b = (recs[0], rec) if recs[0][1] & 0x40 else (rec, recs[0])
            below30.append((sum(1 for ch in a[10] if ch < "?"), sum(1 for ch in b[10] if ch < "?")))
            recs = []
        else:
            recs = [rec]
    nl = len(lower)
    write_tsv(os.path.join(outdir, "gcquality_bins.tsv"),
              ["mate", "run", "gc_bin", "gc_from", "reads", "mean_below_top"] + [f"mean_q{x}" for x in lower] + ["p10"],
              [[m, r, g, GQ_EDGES[g], v[0], fmt(v[1] / v[0])] + [fmt(x / v[0]) for x in v[2:2 + nl]] + [fmt(v[-1] / v[0])]
               for (m, r, g), v in sorted(bins.items())])
    write_tsv(os.path.join(outdir, "gcquality_share.tsv"), ["mate", "gc_bin", "gc_from", "reads"],
              [[m, g, GQ_EDGES[g], n] for (m, g), n in sorted(share.items())])
    write_tsv(os.path.join(outdir, "gcquality_lowcounts.tsv"), ["mate", "below_top", "reads"],
              [[m, c, n] for (m, c), n in sorted(lowcounts.items())])
    corr = statistics.correlation(*zip(*below30)) if len(below30) > 2 else 0
    write_tsv(os.path.join(outdir, "gcquality_summary.tsv"), ["key", "value"],
              [["pairs", pairs], ["pairs_used", used], ["mean_q_r1", fmt(qsum[1] / max(qn[1], 1))],
               ["mean_q_r2", fmt(qsum[2] / max(qn[2], 1))], ["mate_corr_below_q30", fmt(corr)]])


# ---------------------------------------------------------------- readthrough

READ2_FAILURE_G = 0.8  # share of G calls that makes a read 2 a failure
READTHROUGH_PREFIX = 16  # read-through bases each mate is checked against
READTHROUGH_MIN_CHECK = 6  # fewest bases checked: F up to L - 6 is detected
READTHROUGH_LEARN = 30  # overlap a pair needs to teach the read-through
READTHROUGH_SEED = 12  # bases of the learned read-through start
RC_TABLE = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(RC_TABLE)[::-1]


def mismatches(a, b):
    """Positions where a and b differ, neither an N (over the shorter)."""
    return sum(1 for x, y in zip(a, b) if x != y and x != "N" and y != "N")


def inserts_agree(s1, r2, f):
    """Whether read 1's first f bases are the last f of r2 (read 2 reverse
    complemented): at most a tenth differ, at least one allowed."""
    return mismatches(s1[:f], r2[len(r2) - f:]) <= max(1, f // 10)


def consensus_of(rows, n):
    out = []
    for j in range(n):
        c = {}
        for r in rows:
            if len(r) > j:
                c[r[j]] = c.get(r[j], 0) + 1
        out.append(max(sorted(c), key=c.get) if c else "N")
    return "".join(out)


def g_tail(s):
    return len(s) - len(s.rstrip("G"))


def readthrough_stats(outdir, paths):
    pairs = list(zip(fastq_records(paths[0]), fastq_records(paths[1])))
    if not pairs:
        raise SystemExit("readthrough: no reads")
    # Learn each mate's read-through start from pairs that overlap over
    # READTHROUGH_LEARN or more bases: tandem repeats overlap too, but
    # their continuations differ, so the most common start is the adapter.
    learned = ([], [])
    for (s1, _), (s2, _) in pairs:
        n = min(len(s1), len(s2))
        r2 = revcomp(s2[:n])
        for f in range(n - READTHROUGH_SEED, READTHROUGH_LEARN - 1, -1):
            if inserts_agree(s1, r2, f):
                learned[0].append(s1[f:])
                learned[1].append(s2[f:])
                break
    starts = []
    for m in (0, 1):
        c = {}
        for t in learned[m]:
            c[t[:READTHROUGH_SEED]] = c.get(t[:READTHROUGH_SEED], 0) + 1
        if not c:
            raise SystemExit("readthrough: no overlapping pairs to learn the read-through from")
        seed = max(sorted(c), key=c.get)
        rows = [t for t in learned[m] if mismatches(t[:READTHROUGH_SEED], seed) <= 2]
        starts.append(consensus_of(rows, READTHROUGH_PREFIX))
    # Detect short pairs.
    short, short_idx = [], set()
    for i, ((s1, q1), (s2, q2)) in enumerate(pairs):
        n = min(len(s1), len(s2))
        r2 = revcomp(s2[:n])
        for f in range(n - READTHROUGH_MIN_CHECK, -1, -1):
            k = min(READTHROUGH_PREFIX, n - f)
            if mismatches(s1[f:f + k], starts[0][:k]) > k // 5 or mismatches(s2[f:f + k], starts[1][:k]) > k // 5:
                continue
            if f > 0 and not inserts_agree(s1, r2, f):
                continue
            short.append((f, (s1, q1), (s2, q2)))
            short_idx.add(i)
            break
    n_reads = len(pairs)
    length = max(len(s1) for (s1, _), _ in pairs)
    values = sorted({ord(ch) - 33 for (_, q1), (_, q2) in pairs for ch in set(q1 + q2)})
    mate_rows = []
    for m in (0, 1):
        tails = [rec[m + 1][0][rec[0]:] for rec in short]
        cons = consensus_of(tails, length)
        for j in range(length):
            counts = {(v, a): 0 for v in values for a in (True, False)}
            covered = 0
            for f, *mates in short:
                seq, qual = mates[m]
                if f + j >= len(seq):
                    continue
                covered += 1
                v = ord(qual[f + j]) - 33
                counts[(v, seq[f + j] == cons[j])] = counts.get((v, seq[f + j] == cons[j]), 0) + 1
            mate_rows.append([m + 1, j, cons[j], covered] + [counts[(v, a)] for v in values for a in (True, False)])
    write_tsv(os.path.join(outdir, "readthrough_mate.tsv"),
              ["mate", "offset", "consensus", "covered"] + [f"{'agree' if a else 'differ'}_q{v}" for v in values for a in (True, False)],
              mate_rows)
    cons = {m: "".join(r[2] for r in mate_rows if r[0] == m + 1) for m in (0, 1)}
    read_rows = []
    for f, *mates in short:
        for m in (0, 1):
            seq = mates[m][0]
            tail = seq[f:]
            differ = sum(1 for j, b in enumerate(tail) if b != "N" and b != cons[m][j])
            read_rows.append([m + 1, f, len(tail), differ, tail.count("N")])
    write_tsv(os.path.join(outdir, "readthrough_reads.tsv"), ["mate", "insert", "cycles", "differ", "no_calls"], read_rows)
    fail = {}
    failures = 0
    fail_reads = []
    for i, pair in enumerate(pairs):
        s2, q2 = pair[1]
        if i in short_idx or s2.count("G") < READ2_FAILURE_G * len(s2):
            continue
        failures += 1
        fail_reads.append([len(s2), len(s2) - s2.count("G") - s2.count("N")])
        for c, (b, q) in enumerate(zip(s2, q2)):
            key = (c, b, ord(q) - 33)
            fail[key] = fail.get(key, 0) + 1
    write_tsv(os.path.join(outdir, "readthrough_read2_failure_reads.tsv"), ["cycles", "not_g"], fail_reads)
    write_tsv(os.path.join(outdir, "readthrough_read2_failures.tsv"),
              ["cycle"] + [f"{b}_q{v}" for b in "ACGTN" for v in values],
              [[c] + [fail.get((c, b, v), 0) for b in "ACGTN" for v in values] for c in range(length)])
    by_f = [0] * length
    for f, *_ in short:
        by_f[f] += 1
    write_tsv(os.path.join(outdir, "readthrough_inserts.tsv"), ["insert", "pairs"], [[f, c] for f, c in enumerate(by_f)])
    tail20 = [sum(1 for pair in pairs if g_tail(pair[m][0]) >= 20) for m in (0, 1)]
    write_tsv(os.path.join(outdir, "readthrough_summary.tsv"), ["key", "value"], [
        ["pairs", n_reads], ["read_length", length], ["learned_from", len(learned[0])],
        ["start_read1", starts[0]], ["start_read2", starts[1]],
        ["short_pairs", len(short)], ["short_fraction", fmt(len(short) / n_reads)],
        ["max_insert_detected", length - READTHROUGH_MIN_CHECK],
        ["g_tail20_read1", fmt(tail20[0] / n_reads)], ["g_tail20_read2", fmt(tail20[1] / n_reads)],
        ["read2_failures", failures], ["read2_failure_fraction", fmt(failures / n_reads)],
        ["quality_values", ",".join(str(v) for v in values)],
    ])


SRC_SAT = frozenset(("GAATG", "AATGG", "ATGGA", "TGGAA", "GGAAT", "CATTC", "CCATT", "TCCAT", "TTCCA", "ATTCC"))
SRC_SAT_SHARE = 0.25
SRC_TEL = re.compile(r"(?:TTAGGG){4}|(?:CCCTAA){4}")
SRC_MT_K, SRC_MT_STEP, SRC_MT_HITS = 25, 10, 3
SRC_KMERS = ["".join(p) for p in itertools.product("ACGT", repeat=4)]


def sources_stats(outdir, chrm_path, stream):
    with open(chrm_path, encoding="ascii") as f:
        mt = "".join(line.strip() for line in f if not line.startswith(">")).upper()
    k = SRC_MT_K
    mt_kmers = set()
    for seq in (mt, mt.translate(GQ_COMP)[::-1]):
        circ = seq + seq[:k - 1]  # the genome is circular
        mt_kmers.update(circ[i:i + k] for i in range(len(seq)))
    reads = {1: [0, 0, 0, 0], 2: [0, 0, 0, 0]}  # reads, satellite, telomeric, mitochondrial
    kmers = {1: collections.Counter(), 2: collections.Counter()}
    chroms = collections.Counter()
    for line in stream:
        if line.startswith("@"):
            continue
        f = line.split("\t", 10)
        flag = int(f[1])
        if flag & 0x900:
            continue
        mate = 2 if flag & 0x80 else 1
        s = f[9]
        if flag & 0x10:
            s = s.translate(GQ_COMP)[::-1]
        if not flag & 0x4 and int(f[4]) >= MIN_MAPQ:
            chroms[f[2]] += 1
        v = reads[mate]
        v[0] += 1
        n5 = len(s) - 4
        sat = n5 > 0 and sum(1 for i in range(n5) if s[i:i + 5] in SRC_SAT) >= SRC_SAT_SHARE * n5
        v[1] += sat
        v[2] += SRC_TEL.search(s) is not None
        v[3] += sum(1 for i in range(0, len(s) - k + 1, SRC_MT_STEP) if s[i:i + k] in mt_kmers) >= SRC_MT_HITS
        if not sat:
            kmers[mate].update(s[i:i + 4] for i in range(len(s) - 3))
    write_tsv(os.path.join(outdir, "sources_reads.tsv"), ["mate", "reads", "satellite", "telomeric", "mitochondrial"],
              [[m] + v for m, v in sorted(reads.items())])
    write_tsv(os.path.join(outdir, "sources_chroms.tsv"), ["contig", "reads"], sorted(chroms.items()))
    write_tsv(os.path.join(outdir, "sources_kmers.tsv"), ["mate", "kmer", "count"],
              [[m, km, kmers[m][km]] for m in (1, 2) for km in SRC_KMERS])


# The NovaSeq 6000 well lattice of illumina.Well (readnames.go).
NAMES_X0, NAMES_DX, NAMES_Y0, NAMES_DY = 1009.035, 9.040525, 1000.0, 15.65743


def read_name_fields(header):
    """The seven fields of an Illumina 1.8+ read name in a FASTQ header."""
    for tok in header[1:].split():
        f = tok.split("/")[0].split(":")
        if len(f) == 7:
            return f
    return None


def names_stats(outdir, path):
    reads = repeats = ordered = odd = near = 0
    ident = [None, None, None, None]
    tiles = collections.defaultdict(lambda: [0, set()])
    xs, ys = collections.Counter(), collections.Counter()
    seen, prev = set(), None
    with open(path, encoding="ascii") as f:
        for i, line in enumerate(f):
            if i % 4:
                continue
            fld = read_name_fields(line.rstrip("\n"))
            if fld is None:
                raise SystemExit(f"{path}: read {i // 4 + 1} has no Illumina name: {line.strip()}")
            for k in range(4):
                ident[k] = fld[k] if ident[k] in (None, fld[k]) else "mixed"
            tile, x, y = int(fld[4]), int(fld[5]), int(fld[6])
            reads += 1
            key = (fld[3], tile, x, y)
            repeats += key in seen
            seen.add(key)
            ordered += prev is not None and (int(fld[3]), tile, y, x) > prev
            prev = (int(fld[3]), tile, y, x)
            tiles[tile][0] += 1
            tiles[tile][1].add(y)
            xs[x] += 1
            ys[y] += 1
            xi, yj = round((x - NAMES_X0) / NAMES_DX), round((y - NAMES_Y0) / NAMES_DY)
            odd += (xi + yj) % 2 == 1
            near += abs(x - round(NAMES_X0 + xi * NAMES_DX)) <= 1 and abs(y - round(NAMES_Y0 + yj * NAMES_DY)) <= 1
    rows = [["reads", reads], ["instrument", ident[0]], ["run", ident[1]], ["flowcell", ident[2]],
            ["lane", ident[3]], ["tiles", len(tiles)], ["first_tile", min(tiles)], ["last_tile", max(tiles)],
            ["x_min", min(xs)], ["x_max", max(xs)], ["x_distinct", len(xs)],
            ["y_min", min(ys)], ["y_max", max(ys)], ["y_distinct", len(ys)],
            ["repeated_share", fmt(repeats / reads)], ["ordered_share", fmt(ordered / max(reads - 1, 1))],
            ["odd_lattice_share", fmt(odd / reads)], ["near_lattice_share", fmt(near / reads)]]
    write_tsv(os.path.join(outdir, "names_summary.tsv"), ["statistic", "value"], rows)
    write_tsv(os.path.join(outdir, "names_tiles.tsv"), ["tile", "reads", "rows"],
              [[t, v[0], len(v[1])] for t, v in sorted(tiles.items())])
    write_tsv(os.path.join(outdir, "names_x.tsv"), ["x", "reads"], sorted(xs.items()))
    write_tsv(os.path.join(outdir, "names_y.tsv"), ["y", "reads"], sorted(ys.items()))


def main(argv):
    if len(argv) < 3:
        raise SystemExit(__doc__)
    cmd, outdir = argv[1], argv[2]
    os.makedirs(outdir, exist_ok=True)
    if cmd == "fastq" and len(argv) == 5:
        fastq_stats(outdir, argv[3:5])
    elif cmd == "context" and len(argv) == 6:
        context_stats(outdir, argv[3:5], argv[5])
    elif cmd == "pairs" and len(argv) == 6:
        pair_stats(outdir, argv[3:5], argv[5])
    elif cmd == "sam" and len(argv) == 3:
        sam_stats(outdir, sys.stdin)
    elif cmd == "gc" and len(argv) == 4:
        gc_stats(outdir, argv[3], sys.stdin)
    elif cmd == "indels" and len(argv) == 3:
        indel_stats(outdir, sys.stdin)
    elif cmd == "readthrough" and len(argv) == 5:
        readthrough_stats(outdir, argv[3:5])
    elif cmd == "channel" and len(argv) == 6:
        channel_stats(outdir, argv[3:5], argv[5])
    elif cmd == "homopolymer" and (len(argv) == 6 or len(argv) == 7 and argv[6] == "classes"):
        homopolymer_stats(outdir, argv[3:5], argv[5], len(argv) == 7)
    elif cmd == "gcquality" and len(argv) == 5:
        gcquality_stats(outdir, argv[3], argv[4], sys.stdin)
    elif cmd == "names" and len(argv) == 4:
        names_stats(outdir, argv[3])
    elif cmd == "sources" and len(argv) == 4:
        sources_stats(outdir, argv[3], sys.stdin)
    elif cmd == "structure" and len(argv) in (5, 6):
        structure_stats(outdir, argv[3:5], *argv[5:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
