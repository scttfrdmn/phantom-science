# Scientific Validation Methodology

This document describes the statistical and simulation models in Phantom
Science: what each computes, where it is implemented, which test checks it,
and what has not been validated. Every number quoted here comes from a test
or command named next to it.

Tests use the `!release` build tag. To run the ones cited below:

```bash
CGO_ENABLED=0 go test -tags '!release' -v ./internal/genomics/population/ \
    ./internal/genomics/authenticity/statistics/ ./internal/testing/ \
    ./internal/genomics/nanopore/errmodel/
```

---

## 1. Real versus synthetic: the goal and its status

The aim is synthetic data that a classifier cannot tell from real data. Two
distributions P (real) and Q (synthetic) are indistinguishable when

    TV(P, Q) = ½ · Σ |P(x) − Q(x)| = 0

where TV is the total variation distance. The best classifier then has an
accuracy of exactly 50%.

`cmd/run_e2e_tests` measures this with classifiers on three feature sets:

- **sequence:** 4-mer counts, Multinomial Naive Bayes (Section 4.5);
- **quality:** a per-read quality profile (quality histogram, mean quality
  of 10 cycle blocks, low-quality runs, quality changes between cycles, N
  fraction, mean quality per called base), L2 logistic regression;
- **combined:** a stacked classifier on the cross-fitted sequence log-odds
  and the quality features.

Each comparison trains on half of each read set and reports accuracy on the
other half. Every feature set is calibrated in the same run:

- **Null:** two independent draws from the engine; must lie within 0.5 ± 4σ.
- **GC control:** one draw GC-skewed to 0.70 (`testing.GCSkewed`); the
  sequence-aware sets must exceed 0.9.
- **Quality control:** the same seed with the other quality model (binned or
  linear); the quality-aware sets must exceed 0.9.
- **Real versus real:** with `-real-fastq FILE`, alternate halves of the real
  file; must lie within the null band.

With `-reference FASTA [-region]` the generated reads are sampled from that
genome, as `generate --reference` does.

**Measured against real reads** (2026-10-20, `run_e2e_tests -platforms
novaseq -reads 200000 -real-fastq` on the first 200,000 R1 reads of NovaSeq
6000 run DRR276626; 200,000 reads held out, band ±0.0045; real versus real
100,000 held out, ±0.0063):

| Features | Null | Real vs real | Uniform bases | `-reference` hg38, 0.11.0 | `-reference` hg38, base-dependent qualities (#35) |
|---|---|---|---|---|---|
| sequence (4-mer NB) | 0.500 | 0.498 | 0.946 | 0.518 | 0.519 |
| quality (LR) | 0.502 | 0.498 | 0.580 | 0.586 | **0.524** |
| combined | 0.502 | 0.499 | 0.951 | 0.586 | **0.527** |

Read 2 and pairs (`run_e2e_tests -real-fastq2`, paired `-reference`
output against real `DRR276626_2`): read-2 quality 0.543, combined 0.538;
the `pair` feature set (both mates' quality features and how they go
together) 0.593, with a pair-set null of 0.500.

**These numbers are realism for the fitted run only.** The model was fitted
to DRR276626 and measured against it. Measured against three held-out
NovaSeq 6000 runs from other centres and library preps
(`scripts/acceptance/illumina_heldout.sh`; ERR15600747, SureSelect QXT;
DRR394916, TruSeq PCR-free; DRR260182, TruSeq Nano; 200,000 pairs each,
measured 2026-10-23), compared with how far the real runs are from each
other (all six pairs of the four runs):

| Feature set | Generated vs held-out runs (min / median / max) | Real run vs real run (min / median / max) |
|---|---|---|
| read-1 sequence | 0.512 / 0.514 / 0.532 | 0.509 / 0.520 / 0.531 |
| read-1 quality | 0.619 / 0.672 / 0.762 | 0.573 / 0.646 / 0.767 |
| read-2 quality | 0.664 / 0.722 / 0.727 | 0.553 / 0.630 / 0.729 |
| pair | 0.718 / 0.770 / 0.807 | 0.618 / 0.677 / 0.780 |

Real-versus-real within each run (alternate halves) was 0.497–0.503 in all
28 comparisons.

- **Sequence** meets the realistic target: generated reads are as close to
  each run as real runs are to each other.
- **Qualities** behave like a copy of DRR276626. Generated reads are as far
  from each held-out run as DRR276626 itself is (read-1 quality 0.762 vs
  0.767, 0.672 vs 0.677, 0.619 vs 0.627). Real runs differ a great deal
  (0.57–0.77), and DRR276626 is the best of the four: mean Q 36.2 against
  34.6–35.6.
- **Pairs** were worse than DRR276626 on every run (+0.03 to +0.04): real
  mates' low-quality counts are correlated (0.28–0.53) and the model's mates
  were independent. The mates now share a quality class (a 6 × 6 joint class
  table fitted to DRR276626): count correlation −0.003 → 0.293 (real 0.282),
  both-mates-poor ratio 1.01 → 3.87 (real 3.95), and the pair classifier on
  DRR276626 0.593 → 0.551, with similar drops on every held-out run.

**Run profiles.** Since 0.15.0 the default profile is `novaseq6000-pooled` (below), the closest to unfitted runs; in 0.13.0–0.14.0 it was DRR394916; the DRR276626 figures above apply to `--illumina-profile novaseq6000-drr276626`. Three runs are fitted with the same pipeline and shipped as
profiles; DRR260182, SRR30646135 (NIST GIAB) and ERR12737258 (MRC WIMM) are
never fitted and serve as held-out runs. Pair classifier, profile × run
(`results/heldout/profile_matrix.tsv`; real run vs real run 0.581–0.780,
median 0.675):

| Profile | DRR276626 | DRR394916 | ERR15600747 | DRR260182 | SRR30646135 | ERR12737258 |
|---|---|---|---|---|---|---|
| drr276626 | **0.551** | 0.742 | 0.777 | 0.678 | 0.752 | 0.690 |
| drr394916 | 0.757 | **0.570** | 0.654 | 0.655 | 0.640 | 0.648 |
| err15600747 | 0.796 | 0.662 | **0.583** | 0.698 | 0.703 | 0.707 |
| pooled (DRR394916+DRR276626+ERR15600747) | 0.692 | 0.600 | 0.628 | **0.598** | 0.650 | **0.615** |

Each profile is close to its own run, and against every other run it scores
about what its real run scores (within −0.003 to +0.037). Choosing the
profile nearest a held-out run in mean quality picks DRR394916 for all three,
scoring 0.640–0.655: within the range of the other real runs against those
runs, above their median. Limitation: read-2 G calls are poorer in DRR394916
and ERR15600747 than their profiles make them (mean Q 0.20 and 0.33 lower).

**Pooled profile (#36).** `novaseq6000-pooled` is fitted by the same
pipeline to the three fitted runs together (200,000 pairs of each, 600,000 in
all), so its read classes span the runs. Against the three held-out runs
(`results/heldout/profile_spread.tsv`) its medians are read-1 quality 0.568,
read-2 quality 0.590 and pair 0.615. For drr394916 (the default in
0.13.0–0.14.0) they are
0.606, 0.627 and 0.648; drr276626 and err15600747 are higher still. The
pooled medians are also below the real-run-vs-real-run medians (0.619, 0.601,
0.675), so generated reads are closer to an unfitted run than a typical real
run is. It is best on DRR260182 and ERR12737258. On SRR30646135 drr394916 is
slightly closer (pair 0.640 vs 0.650). Against each fitted run it is further
than that run's own profile (pair 0.600–0.692 vs 0.551–0.583). Limitations:
three held-out runs; mixing runs raises the mates' coupling (below-Q30
count correlation 0.56 in the pooled reads, against 0.37–0.58 in the fitted
runs and 0.59–0.62 in the held-out runs); its inserts (lognormal 465 ± 140) are the
pooled libraries', larger than the held-out runs'.

**HiSeq X Ten and HiSeq 2000 (#39, #43): the latent quality model.** The
read classes of the NovaSeq profiles cannot carry these runs. Binned HiSeq X
profiles (0.18.0) scored 0.858–0.890 against their own runs: HiSeq X read 2
is 40–82 % lower-bin calls in late cycles, so the classes, which multiply
per-cycle curves, saturate, and real qualities wander in runs along a read
where the classes switch between bins at random. HiSeq 2000 writes 38
unbinned values (Q2, Q5–Q41). The HiSeq profiles instead give each read a
latent quality at each cycle (`internal/genomics/illumina/latent.go`),

    z(c) = a·U(g) + b·h·c/100 + x(c) + e(c) + δ(context) + γ(GC bin),

and write the value whose interval of the cycle's thresholds holds it:
- g and h are the read's standard normal level and slope; U is the level's
  quantile function on a grid; the mates' (g, h) are correlated by a fitted
  4 × 4 correlation;
- x is an AR(1) process along the read and e white noise;
- δ shifts z by the cycle's 4-base context, γ the read by its GC.

Each cycle draws one uniform, which decides a no-call (the cycle's rate),
a copy of the previous value (a probability per value, only to a cycle that
writes that value and the same top value as the cycle before) or z cut at
the cycle's thresholds. The poorest reads never write the top value
(`TopCap`: 15–17 % of HiSeq 2000 reads 1 never reach Q41; the latent process
alone would take them there now and then), and a failed read ends in
no-calls (`TailRate`, `TailStart`: 0.13–0.9 % of a HiSeq 2000 run's
reads 2, the mates failing together). Measured on the values' normal scores
(each value replaced by the standard normal quantile of the middle of its
share at the cycle), this is the runs' structure: in hiseq2000-pooled's reads 1 the
scores of cycles 1 and 40 apart correlate 0.76 and 0.46, a read's mean score
varies with SD 0.64 and its slope with SD 0.88 per 100 cycles, the residual
correlates 0.45 at lag 1, and the mates' mean scores correlate 0.72; HiSeq X
reads are more alike (hiseqx-pooled: 0.60 and 0.37, SD 0.39 and 0.33,
residual 0.33, mates 0.65).

**Fit.** `fit_latent.py` (`illumina_calibrate.sh MODEL=latent`, numpy)
fits the scalars by indirect inference: Gauss-Newton steps on the
correlations along a read (lags 1–40), the SD and correlation of the reads'
mean and slope, the residual's lags 1–5 and the mates' correlations,
measured on reads simulated from the model with the run's bases; an
iteration more than 1.25 times worse than the best returns to the best with
half the step. U is fitted to the quantiles of the reads' mean scores, the
copy probabilities to P(same | value), δ and γ to the mean score by context
and by GC bin, TopCap to the share of reads without the top value, and the
thresholds cycle by cycle so that each cycle's shares are the run's. The
largest error over the fitted statistics is 0.012–0.015 (HiSeq X) and
0.020–0.024 (HiSeq 2000). `latent_calibration_test.go` checks every
profile against its run's tables in `results/profiles/`: shares per cycle,
calls below the top value per read, repeat rates, mean quality and the
structure. A refit from the committed tables gives identical profiles.

**HiSeq X Ten runs.** Three HGDP runs are fitted singly and pooled:
ERR1289419, ERR1407995 and ERR1344066 (PRJEB6463, Wellcome Sanger Institute,
PCR-free, 2×151, HCS 3.3.39 / RTA 2.7.1), 200,000 pairs each from 500
windows over chr1–22 of the submitted CRAM (HGDP's ENA FASTQ are in
coordinate order). They write Q0, 7, 11, 22, 27, 32, 37 and 42 (Q42 is
76–84 % of read-1 calls) and no Q42 in cycles 1–5. Held out: the HGDP runs
ERR1451383, ERR1252291, ERR1305579 and ERR1349880, and ERR1391648
(PRJEB13761, Duke-NUS, another centre and pipeline, which writes no-calls
as Q2), its first 200,000 pairs from ENA. Other HiSeq X software writes
other values: RTA 2.7.6 writes Q0/8/12/22/27/32/37/41, and RTA 2.2.1 writes
Q0/12/22/27/32/37/41.

Pair classifier, profile × run (`results/heldout-hiseqx/profile_matrix.tsv`;
own run in bold):

| Profile | ERR1289419 | ERR1407995 | ERR1344066 | ERR1451383 | ERR1252291 | ERR1305579 | ERR1349880 | ERR1391648 |
|---|---|---|---|---|---|---|---|---|
| hiseqx-err1289419 | **0.638** | 0.656 | 0.669 | 0.692 | 0.640 | 0.662 | 0.723 | 0.909 |
| hiseqx-err1407995 | 0.649 | **0.624** | 0.709 | 0.743 | 0.648 | 0.697 | 0.772 | 0.894 |
| hiseqx-err1344066 | 0.697 | 0.736 | **0.634** | 0.627 | 0.693 | 0.676 | 0.653 | 0.921 |
| hiseqx-pooled | **0.647** | **0.663** | **0.652** | 0.676 | 0.642 | 0.666 | 0.707 | 0.906 |

Real run vs real run: 0.572–0.766 between the HGDP runs (median 0.639),
0.883–0.924 against ERR1391648; 0.671 over all 28 pairs.

**Verdict (HiSeq X).**
- Each profile is closest to its own run: pair 0.624–0.638 (read-1 quality
  0.576–0.595), against 0.858–0.890 for 0.18.0's binned profiles, and still
  further than the NovaSeq profiles from theirs (0.551–0.583).
- Against the never-fitted HGDP runs `hiseqx-pooled` scores 0.676
  (ERR1451383), 0.642 (ERR1252291), 0.666 (ERR1305579) and 0.707
  (ERR1349880), each within the other HGDP runs' scores against that run
  (0.574–0.733, 0.572–0.736, 0.590–0.665 and 0.594–0.766; ERR1305579 at the
  top, 0.0004 above it), and 0.906 against ERR1391648, within the 0.883–0.924
  of every other run against it. Over the five held-out runs its medians are
  0.640 (read-1 quality), 0.638 (read-2 quality) and 0.676 (pair), at the
  real-run medians (0.640, 0.611, 0.671).
- Unlike HiSeq 2000, the single-run profile nearest a HGDP run in mean
  quality (`profile_matching.tsv`) is closer than the pooled one: 0.627
  (hiseqx-err1344066 for ERR1451383), 0.640, 0.662 and 0.653, against
  0.642–0.707; for ERR1391648 it is further (0.921 against 0.906).

**HiSeq 2000 runs.** Three Illumina Platinum Genomes runs are fitted singly
and pooled: ERR194147, ERR194159 and ERR194160 (PRJEB3381, Illumina
Cambridge, 2×101, nominal insert 300). They were submitted as
coordinate-sorted BAM, so their ENA FASTQ start with chrM; 200,000 pairs of
each are taken from windows spread evenly over the run's paired SRA spots
(`illumina_sample_sra.sh`, `fastq-dump -N/-X`). They write at most Q34 in
cycles 1–3, Q37 to cycle 8 and Q39 to cycle 13, and never Q41 past about
cycle 90; the thresholds carry the caps. Held out: the Platinum runs
ERR194161, ERR194146 and ERR194158, and ERR1019034 (PRJEB9586, SGDP,
Harvard Medical School, 2×100, also sampled from SRA), whose pipeline
writes Q2 over the end of 12–17 % of reads (mostly called bases: CASAVA's
read-segment quality indicator), which no profile models.

Pair classifier, profile × run (`results/heldout-hiseq2000/profile_matrix.tsv`;
own run in bold):

| Profile | ERR194147 | ERR194159 | ERR194160 | ERR194161 | ERR194146 | ERR194158 | ERR1019034 |
|---|---|---|---|---|---|---|---|
| hiseq2000-err194147 | **0.598** | 0.662 | 0.653 | 0.648 | 0.684 | 0.670 | 0.855 |
| hiseq2000-err194159 | 0.693 | **0.644** | 0.689 | 0.696 | 0.693 | 0.694 | 0.849 |
| hiseq2000-err194160 | 0.661 | 0.668 | **0.627** | 0.664 | 0.700 | 0.675 | 0.863 |
| hiseq2000-pooled | **0.621** | **0.630** | **0.631** | 0.633 | 0.677 | 0.643 | 0.852 |

Real run vs real run: 0.584–0.672 between the Platinum runs (median 0.631),
0.803–0.824 against ERR1019034; 0.647 over all 21 pairs.

**Verdict (HiSeq 2000).**
- Each profile is closest to its own run: pair 0.598–0.644 (read-1 quality
  0.537–0.584), further than the NovaSeq profiles from theirs (0.551–0.583).
- Against the never-fitted Platinum runs `hiseq2000-pooled` scores 0.633
  (ERR194161) and 0.643 (ERR194158), within the other Platinum runs' scores
  against them (0.584–0.668 and 0.618–0.672), and 0.677 (ERR194146), 0.005
  above theirs (0.642–0.672; the classifier's SE is 0.0045). Over the four
  held-out runs its medians are 0.627 (read-1 quality), 0.594 (read-2
  quality) and 0.660 (pair), at the real-run medians (0.626, 0.587, 0.647)
  rather than below them as `novaseq6000-pooled`'s are.
- Against ERR1019034 it scores 0.852, outside the real runs' 0.803–0.824.
  The cause is that centre's software, not the instrument: CASAVA's
  read-segment quality control indicator writes Q2 over the poor end of
  12–17 % of its reads, mostly over called bases, and the Platinum runs
  have no such mark. The acceptance (#43) is therefore met against the
  held-out runs of the fitted runs' pipeline, not against this one; the
  mark is #54, an option off by default, because it belongs to a pipeline
  and not to an instrument profile.
- Choosing the profile nearest a held-out run in mean quality
  (`profile_matching.tsv`) picks the pooled one for ERR194161 and
  hiseq2000-err194159 for the others, which scores 0.693 and 0.694 against
  ERR194146 and ERR194158 (pooled: 0.677 and 0.643) and 0.849 against
  ERR1019034 (0.852): use `hiseq2000-pooled` for runs no profile was fitted
  to.

**What separates generated from real.** Real HiSeq X reads 2 have more,
shorter runs of calls below Q20 than generated ones (3.9–4.4 runs per 100
bases against 3.5–4.0, the largest effect in every single-run profile's
pair classifier), and generated read-2 A and T calls are 0.3–0.4 better.
Generated HiSeq 2000 reads vary more within a read than real ones (read 2
SD of quality 4.13–4.22 against 3.83–3.87, the largest effect in every
profile's pair classifier),
and hiseq2000-pooled's reads 1 have the pooled runs' no-call tails (0.08 %
N) where a single run may have far fewer (ERR194147: 0.002 %). Mean quality
and the Q30 fraction match (hiseq2000-pooled read 1 36.71 and 93.5 %
against 36.74 and 93.6 % in its pooled runs).

**Indel errors where mates overlap** (`results/indels-hiseqx/`,
`results/indels-hiseq2000/`). HiSeq X: only 0.9–2.8 % of pairs overlap,
because the inserts are long; the pool of 3,000,000 pairs (51,926
overlapping) has insertions 5.4e-6 per base (95 % 3.1–8.8e-6, 16 events) and
deletions 6.8e-6 (4.1–10.4e-6, 20 events). HiSeq 2000: the pool of 69,473
overlapping pairs has insertions 5.35e-6 (3.35–8.10e-6, 22 events) and
deletions 1.19e-5 (8.8e-6–1.58e-5, 49 events). HiSeq X's rates match the
NovaSeq pool's within their wide intervals; HiSeq 2000's deletions are 1.6
times the NovaSeq pool's (7.5e-6, 6.5–8.7e-6). The indel model is the NovaSeq one, its shape
fitted to each instrument's pool and its rates scaled to each run.

**Limitations.**
- One centre and project for each instrument's fitted runs: HGDP's, from
  2015–2016, and the Platinum Genomes', from 2012. One held-out run of each
  instrument is from another centre; differences between pipelines are
  larger than a profile's own error (every HGDP run scores 0.88–0.92
  against Duke-NUS's ERR1391648), and CASAVA's Q2 mark is not modelled
  (#54).
- The latent profiles have none of the NovaSeq profiles' further effects
  (homopolymer, GC quality, channel strengths, library GC bias, read-through
  and read-2 failures).
- Reads are `read_length` long (the configs' 150; the HiSeq 2000 runs are
  101 cycles): longer reads than the runs' take the last cycle's thresholds
  and are not validated. Reads are named as NovaSeq 6000 names them (#53).

**Indel errors (#30).** Measured where the two mates of a proper pair
overlap: an indel in one mate only, after left-normalisation, is a sequencing
error (`scripts/acceptance/illumina_indels.sh`). Alignment artefacts (mates
ending inside the repeat, nearby indels or mismatches in the other mate,
insertion–deletion pairs, repeats collapsed across pairs) are left out; reads
generated without indel errors and measured the same way show a floor of
3.2e-7 per base. Exact Poisson 95 % intervals, per mate-base:

| Set | Pairs | Insertions | Deletions |
|---|---|---|---|
| pool of the three fitted runs | 3,000,000 | 4.6e-6 (3.8–5.5), 118 | 7.5e-6 (6.5–8.7), 194 |
| DRR394916 | 4,000,000 | 6.5e-6 (4.3–9.5), 28 | 9.1e-6 (6.5–12.5), 39 |
| DRR276626 | 4,000,000 | 6.8e-6 (5.0–9.1), 47 | 8.7e-6 (6.7–11.3), 60 |
| ERR15600747 | 1,000,000 | 4.5e-6 (3.6–5.4), 102 | 7.8e-6 (6.7–9.0), 178 |
| DRR260182 (held out) | 1,000,000 | 4.8e-6 (4.1–5.7), 145 | 4.4e-6 (3.7–5.2), 132 |
| SRR30646135 (held out) | 1,000,000 | 5.4e-6 (3.0–8.8), 15 | 7.5e-6 (4.6–11.5), 21 |
| ERR12737258 (held out) | 1,000,000 | 4.6e-6 (3.6–5.7), 79 | 5.2e-6 (4.2–6.4), 90 |

The pool has 1.21e-5 indel errors per base (95 % 1.08–1.35e-5), 0.4 % of the
sequencing errors in the overlap (substitutions 3.4e-3). 47 % are of one
base, 21 % of two, 32 % of three or more. They concentrate in repeats: a
homopolymer run of 20 bases or more loses a base in 3.9 % of reads, a single
base in 0.0005 %. The rates do not depend measurably on cycle (χ² over five
blocks, p = 0.32 and 0.33) or mate (p = 0.78 and 0.83). 25 % of inserted
bases and 47 % of bases next to a deletion are Q11, against 3 % of all bases.

The model is a log-linear slip per homopolymer run (×1.48 per base of run
length) and per short tandem repeat (unit 2–6, ×1.7 per copy), plus a
background, with the measured sizes and qualities; the shape is fitted to the
pool by Poisson maximum likelihood and the rates scaled to each profile's run,
then raised by the measurement's recovery on generated reads (×1.18
insertions, ×1.06 deletions, from novaseq6000-err15600747). Reads generated
with the model and measured the same way: novaseq6000-pooled insertions
4.6e-6 (3.4–6.1) and deletions 7.4e-6 (5.9–9.2), against 4.6e-6 and 7.5e-6
real; novaseq6000-err15600747 5.2e-6 and 7.8e-6, against 4.5e-6 and 7.8e-6.
Against the held-out runs the pooled model's insertions are within the
intervals (×1.09–1.27 of the model's); deletions are ×0.66 (DRR260182) and
×0.81 (ERR12737258), outside, and ×1.13 (SRR30646135), inside.

Limitations: only the overlap is measured (late cycles of short-insert
pairs); runs and tiles differ (0.9–1.6e-5 per base); the shape and quality
distributions are the pool's, mostly ERR15600747's (89 % of overlap
positions), and only the rates are per profile; the recovery correction is
one factor per kind, about ±10 %; errors at the same place in both mates are
not modelled. The earlier estimate of 7e-5 per base (25 events, one run)
counted mates ending inside long homopolymers and alignment artefacts.
Results: `scripts/acceptance/calibrate/illumina/results/indels/`.

Results: `scripts/acceptance/calibrate/illumina/results/heldout/`
(`classifier_spread.tsv`, `profile_spread.tsv`, `classifier_matrix.tsv`,
`calibration_stats.tsv`).

In the same runs the GC control scored 0.973–0.994 and the quality control
1.000.

- **Uniform bases** are separated by composition: CpG 4-mers are about ten
  times more frequent than in human DNA.
- **Reads sampled from hg38** are close to real by 4-mer content (0.518).
  What remains: satellite-type 4-mers (GGAA, ATTC, TGGA) and CpG 4-mers are
  more frequent in real reads, and so is poly-G in read 2.
- **Where the reads come from (#36).** The runs' 200,000 pairs each were
  aligned to GRCh38 against pairs generated (`novaseq6000-pooled`) from
  GRCh38's primary chromosomes and from T2T-CHM13v2.0
  (`scripts/acceptance/illumina_sources.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/sources/`):
  - Satellites. Reads of which a quarter or more of the 5-mers are HSat2
    or HSat3 repeat units ((GAATG)n and rotations, either strand) are
    0.86–1.56 % of the runs' reads, 0.05 % of reads from GRCh38 (which
    holds few of the arrays) and 2.4 % from CHM13 (which holds all of
    them, in one genome's copy numbers). Satellite copy number varies
    between people, and all six runs are below CHM13's.
  - Mitochondria. 0.02–0.35 % of the runs' reads align to chrM. Reads
    generated by length (sex none) have 0.0015 % or less: neither
    reference has the mitochondrial genome's hundreds of copies per cell.
    Since 0.19.0 a sample has them (see Sample composition below).
  - Sex chromosomes. Relative to the autosomes and over reads generated
    from GRCh38 (so that mappability cancels), chrX has depth 0.48–0.50 in
    the four runs with a Y (chrY 0.53–0.75), 1.19 in SRR30646135 (chrY
    0.06, female) and 0.63 in DRR260182 (chrY 0.08). Generated by length,
    a sample has X and Y at the autosomes' depth, two copies of each; see
    Sample composition below.
  - Effect. The runs' 4-mer frequencies, in reads that are not satellite,
    are 0.010 (read 1) and 0.014 (read 2) from reads generated from GRCh38
    and 0.011 and 0.014 from CHM13 (total variation distance; the two
    references' reads are 0.0065 apart). TCGA, ATCG, CGAA and TTCG are
    1.11–1.26 times as frequent in real reads as in GRCh38's and 0.92–1.00
    times as in CHM13's, so their excess is satellite; CGCG's (1.28 times
    GRCh38's, 1.16 times CHM13's) is not. GGGG is 1.4 (read 1) and 2.0
    (read 2) times as frequent as in either: poly-G. Every
    classifier moves by −0.0052 to +0.0054 between the references, within
    its noise, so the reference does not separate generated reads from
    real ones; the sample's composition (satellite copy number,
    mitochondria, sex chromosomes) is a model of its own.
- **Sample composition (#48).** Reads from a whole reference with a chrX
  are a female (default) or male sample's: each contig is drawn with
  probability proportional to its A/C/G/T length times the sample's copies
  of it (two of each autosome and other contig; chrX 2 and chrY 0, or 1
  and 1), and the mitochondrial genome (the reference's chrM, or the
  built-in rCRS) at 581 copies per cell. The copy number is fitted, not
  modelled: the mean mitochondrial share of the default profile's three
  runs (DRR276626 0.30 %, DRR394916 0.12 %, ERR15600747 0.10 %; all male),
  less the 0.0005 % of GRCh38 reads that match chrM, gives
  c = s/(1 − s) · (2A + X + Y)/M = 580.6, with A, X, Y and M the A/C/G/T
  of GRCh38's autosomes, chrX and chrY (2,756,331,041, 154,893,029,
  26,415,043) and the rCRS (16,568). Measured on 200,000 pairs of each,
  aligned to GRCh38 and counted at MAPQ 30 or more, relative to the
  autosomes and over reads generated by length
  (`scripts/acceptance/illumina_composition.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/composition/`):

  | Set | chrX | chrY | Mitochondrial reads, read 1 |
  |---|---|---|---|
  | Generated, female | 1.008 | 0 | 0.162 % |
  | Generated, male | 0.502 | 0.475 | 0.175 % |
  | Male runs (4) | 0.481–0.501 | 0.531–0.751 | 0.019–0.301 % |
  | SRR30646135, DRR260182 (no Y) | 1.186, 0.631 | 0.064, 0.082 | 0.347 %, 0.166 % |

  A male's chrX is the runs'. The male runs' chrY is 0.06–0.08 above the
  generated male's (0.28 in DRR276626), as much as the runs without a Y
  have: reads that align to chrY whether or not the sample has one (from
  sequence the reference's chrX lacks, or other DNA), which no copy
  number gives and which are not modelled. The one clear female run has
  more chrX (1.19) than two copies give; one run does not show why.
  Mitochondrial copy number varies between people and tissues: the runs'
  shares span 0.02–0.35 %, and the default is their profile's mean.
  `--sex none` gives the reads of 0.18.0 byte for byte (200,000 pairs
  from GRCh38 compared with the v0.18.0 binary's).
- **Read names (#46).** Generated Illumina reads are named as a NovaSeq
  6000 names them, `<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>`,
  with x and y a well of the patterned flow cell's lattice. The lattice
  is measured, not modelled: the union of the x and y of the first
  200,000 reads of five NovaSeq 6000 runs is 3,539 x positions from 1009
  to 32994 (steps of 9 or 10) and 2,304 y positions from 1000 to 37059
  (steps of 15 or 16), every read of every run is on it, and every read's
  x index and y index sum to an odd number (4,076,928 wells per tile)
  (`scripts/acceptance/illumina_names.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/names/`; DRR394916's
  submitted FASTQ has lost its names). Tiles are numbered as the NovaSeq
  6000 system guide gives them (surface, swath, tile; SP imaged on the
  bottom surface only). Reads fill tiles in order at a density set by
  the run's size: no fewer than 39,000 a tile (ERR15600747's full tiles
  hold 38,596–39,346, a 39th of an SP lane) and no more than the flow
  cell's rated output per tile. Names add no draw to the read streams:
  with the names removed, output is byte-identical to before.
- **Library GC bias (#36).** Measured per fragment, on the reference
  bases between the outer ends of each proper pair (MAPQ ≥ 30), against
  reads generated without the bias at the run's insert sizes and aligned
  the same way, so that mappability and the filter cancel
  (`scripts/acceptance/illumina_gcbias.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/gcbias/`):
  - The libraries differ. DRR276626 kept fragments of 60–66 % GC 1.4
    times as often as fragments of 30 %. ERR15600747 (SureSelect QXT) kept
    54–57 % fragments 1.7 times as often as 20 % ones. PCR-free DRR394916
    is flat (±3 %) from 26 to 65 %, keeps fewer fragments above that, and
    more below 22 %. All three drop above about 66 %.
  - The bias is the smoothed ratio of the two fragment-GC distributions:
    local-linear in log ratio, inverse-variance weights, bandwidth by
    leave-one-out cross-validation, 2–4 %. A fragment is kept with that
    ratio over its maximum, and redrawn at the same insert size otherwise.
  - Closed loop: generated fragments are within 0.009–0.010 of their run
    (total variation distance; two samples of one distribution are about
    0.009 apart), against 0.012–0.049 without the bias. Against its own
    run, the sequence classifier falls by 0.007–0.009 for DRR276626 and
    ERR15600747, and by at most 0.002 for DRR394916. Each run's mean read
    GC is reproduced: DRR276626 0.4146 generated against 0.4144 real.
  - Not general: fitted to the three runs pooled and applied to the three
    never-fitted runs, each at its own insert sizes (fragment GC spreads
    more in short fragments), the bias brought ERR12737258 closer (0.027
    to 0.016) but DRR260182 (0.016 to 0.027) and SRR30646135 (0.015 to
    0.019) further. So `novaseq6000-pooled` has no GC bias, and a profile's
    bias applies only when the profile is named, as its insert sizes do.
    Real runs are 0.019–0.077 apart.
  - CpG is still short. Read-1 CpG observed/expected is 0.258–0.270 in
    the six runs and 0.243–0.254 in reads generated from hg38, with or
    without the bias (`read_cpg.tsv`). The fragment GC bias does not move
    it, so CpG enrichment stays open in #36.
- **Adapter read-through and read-2 failures (#36).** Poly-G in read 2
  comes mostly from two sources, measured without alignment
  (`scripts/acceptance/illumina_readthrough.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/readthrough/`):
  - Short inserts. When the insert F is shorter than the read, each mate
    reads it, then the adapter, index and flow-cell primer, then dark
    cycles, which two-colour chemistry calls G. Each run's read-through
    start is learned from pairs whose mates overlap (TruSeq
    `AGATCGGAAGAGCACA` in five runs, Agilent SureSelect QXT
    `CTGTCTCTTGATCACA` in ERR15600747). A pair is short when both mates
    continue with it after the same F bases (at most k/5 mismatches over
    k = min(16, L − F)) and read 1's first F bases are read 2's last F
    reverse complemented (at most max(1, F/10) mismatches). Inserts up to
    L − 6 are detected. Tandem repeats also make mates overlap, but have
    no common continuation, so the most common one is the adapter's. Short
    pairs are 0.17 % (DRR276626), 0.29 % (DRR394916) and 2.1 %
    (ERR15600747) of pairs.
  - Failed reads 2: a read 2 that is not short and is 80 % or more G,
    0.13–0.28 % of the profile runs' pairs.
  - Model: the short inserts are smoothed by a Gaussian kernel (bandwidth
    by leave-one-out likelihood), and the inserts too long to detect take
    the mean density of the last ten detected ones. The read-through bases
    are the short pairs' consensus. Each offset after the insert has a
    joint table of quality and agreement with the consensus, pooled where
    fewer than 30 pairs cover it. Reads differ in how noisy their
    read-through is (91 % of ERR15600747's short reads with room for it end
    in 20 or more G, a few are noisy throughout), so a read draws one of two
    Poisson noise classes, fitted by EM, that scale its chance of
    differing while keeping each quality's share. A failed read 2 is drawn
    from the per-cycle table of the run's failed reads 2 (base × quality,
    smoothed over 5 cycles), with noise classes on its calls other than G.
  - Closed loop: generated reads have their run's shares of short pairs
    and failed reads 2 (two-sample z below 3), and each quality's share of
    read-through calls within 0.01. They reproduce 54–69 % of the run's
    reads 2 ending in 20 or more G and 23–56 % of its reads 1, against
    none without the features. Against its own run, the pair classifier
    falls by 0.006–0.016 and the read-2 quality classifier by 0.007–0.014.
  - Not modelled: poly-G tails of neither kind (0.03–0.1 % of reads, some
    of them a recurring contaminant-like sequence), read 1 tails in about
    15 % of pairs with a failed read 2, and adapter dimers (0.5 % of
    SRR30646135's pairs). The insert bases of a short pair get the mate's
    qualities and substitution errors, but no indel errors.
- **Channel strengths (#36).** A read's low calls fall unevenly on its
  bases, more than counting and context give
  (`scripts/acceptance/illumina_channels.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/channels/`):
  - Measure: per read, the chi-square of its Q11 and Q25 calls over its
    four bases against what its base counts give, and the variance of
    their share on C and G over its binomial value, by stratum of low
    calls (5–19, 20–39, 40–79, 80 or more). In the pooled runs the mean
    chi-square is 4.9–6.2 for reads with 5–79 low calls, against 2.2–3.3 in
    reads generated without the effect. The variance ratio is 1.7–3.1,
    against 0.7–0.9. The mates' lean to C correlates 0.146, against 0.003.
  - Cause: on the NovaSeq's two-colour chemistry A shows in both dye
    channels, C in red only, T in green only and G in neither. A cluster
    that shows one channel weakly has its low calls on the bases that
    need it. The lean also moves with the read's GC (in the best class of
    pooled read 1 the green slope is −7.5 per unit GC).
  - Model (`illumina.ChannelEffect`): each read draws (g, r) = slope ·
    (GC − 0.4) + L z, with z two standard normals correlated ρ between
    the mates, and L the Cholesky factor of the class's covariance. Its
    lower-bin probabilities at C, G and T are multiplied by
    exp(o_C + s g), exp(o_G + s (g + r)) and exp(o_T + s r), with A at 1.
    Each bin's factors are divided by their mean over the read's bases,
    weighted by its context factors, so the read keeps its expected low
    calls.
  - Fit, by indirect inference against the reads generated without the
    effect (`fit_channel.py`): the excess within-GC-bin covariance gives
    L, and a weighted least-squares fit to the excess log rate ratios gives
    the offsets and slopes. Three rounds of generate-and-refine then
    correct each parameter by what the generated reads show. Real GC-rich
    reads are poorer, but a class's level does not depend on GC, so the
    class offsets and each mate's overall rates per base cannot both
    match. The offsets of all a mate's classes are shifted together until
    its overall rates do. The effect moves low calls between bases, and so
    makes a Q11 or Q25 cycle repeat less often at the next one: the
    stickiness is refitted with it (`ChannelStick`).
  - Closed loop (pooled): mean chi-square 4.7–6.7, variance ratio 1.6–3.5,
    mates 0.133. Generated reads overshoot the run's unevenness at 20–79
    low calls and fall short at 80 or more. Each base's low-call rate is
    within 0.03 (log ratio to A) of the run's, or no further than without
    the effect. Read 2's G gets the run's poorer calls: 0.110 against the
    run's 0.109, and 0.103 without. Repeats of each lower bin at the next
    cycle are within 0.002. Over the context test's reads, read 2's mean Q
    of G is within 0.04 of the run's for the pooled profile and DRR394916
    (0.20 without) and within 0.18 for ERR15600747 (0.33 without).
  - Classifiers (`classifier_channels.tsv`, with minus without):
    - Against its own run, the pair classifier falls by 0.022
      (DRR394916), 0.012 (DRR276626) and 0.021 (ERR15600747).
    - `novaseq6000-pooled` against the never-fitted runs falls by 0.014
      (DRR260182), 0.006 (SRR30646135) and 0.015 (ERR12737258).
    - `novaseq6000-pooled` against its own three runs moves by −0.005 to
      +0.001.
    - Fitting the classes without the shared shift gained more: −0.014
      to −0.019 against the never-fitted runs. But each base's overall
      rates were then off the run's.
  - Costs:
    - Read 1's G calls of ERR15600747 are 0.10 off the run's mean Q
      (0.04 without).
    - Read 2's P(Q25) by context follows the run a little less closely
      (r 0.77–0.91, from 0.81–0.94).
    - Generation takes about 5 % more CPU.
- **Homopolymer effect (#36).** After a run of A or T of 8 or more, the
  real reads' low calls rise and stay high to the read's end
  (`scripts/acceptance/illumina_homopolymer.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/homopolymer/`):
  - Measure: each cycle near a run is compared with the same cycle of
    reads without a run of 8 or more, by run length (8–9, 10–11, 12–13,
    14–15, 16–19, 20 or more), offset (20 to 1 before the read's first
    run, inside it, 1 to 81 or more after it) and lower bin. In the pooled
    runs, 11–20 cycles after a run of 20 or more P(Q11) is 0.41 higher
    (read 2: 0.46) and P(Q25) 0.12; after a run of 12 or 13, P(Q11) is 0.08
    higher (read 2: 0.11). The first cycle after a run of 20 or more is the
    worst (Q11 +0.64). The addition is nearly the same in runs whose own
    rates differ 4.5 times, so the model adds it, not multiplies: the
    cluster's strands fall out of phase on the run, whatever the cluster's
    quality.
  - Model (`illumina.HomopolymerEffect`): a cycle is governed by the
    longest run that ended before it; its lower-bin probabilities get
    Add[length][offset][bin] times the read's strength. The expected
    addition at the runs' rates of A/T runs (Rate) is taken from the
    cycle's mean fractions, so reads of human composition keep the
    profile's per-cycle fractions. Strengths: per length bin, 32 equally
    likely values of a gamma of mean 1 and the fitted variance (2–22 after
    runs of 8 or 9, 0.04–0.13 after 20 or more), one index per read, so a
    read that loses much after one run loses much after any. The lower
    bins' stickiness is refitted with the effect (`Stick`).
  - Read classes: the profile's classes were fitted to all reads, whose
    spread includes the loss of reads with runs, which the effect adds
    again. Reads without a run take classes refitted to the run's reads
    without one (Poisson-mixture EM over the same lower bins). Reads with
    one take other weights of the same classes (`RunWeight`), fitted to
    their cycles more than 20 before the run: real reads with a run are
    poorer as a whole (DRR276626 read 2: P(10 or more low calls in 40 such
    cycles) 0.027, against 0.014 in reads without a run of the same GC).
    The cycles' base fractions are scaled so that the mix at the runs'
    rates keeps the per-cycle fractions. The mates' joint class weights
    (`PairParams.HomopolymerJoint`) of pairs without a run are fitted by EM
    to those pairs. For a pair with a run in one or both mates they are a
    mixture: with probability β (0.16–0.32) a mate with a run takes its
    class from its own weights, independent of its mate, and otherwise
    the pair draws jointly; β is the least that keeps the weights
    non-negative. Raking the joint to the run weights alone passed the
    loss on to the mate and coupled the pairs too much.
  - Fit: indirect inference against reads generated from GRCh38 without
    the effect (`fit_homopolymer.py`), then three rounds of
    generate-and-refine.
  - Closed loop (pooled, 11–20 cycles after the run, Q11): generated reads
    add 0.414 and 0.458 after a run of 20 or more (runs 0.410 and 0.459),
    and 0.067 and 0.112 after 12 or 13 (0.080 and 0.114). Against the
    never-fitted runs, the pooled profile's additions are 0.007–0.011 from
    theirs on average over length, offset and bin, against 0.080–0.083
    without the effect. Mean Q is within 0.03 of the runs'. The
    distribution of low calls per read is no further from the run's than
    without the effect (+0.002). Over pairs without a run the mates
    correlate within 0.016 of the run (pooled 0.645 against 0.641; 0.566
    without the effect); over all pairs 0.552 against 0.559 (0.566).
  - Classifiers (`classifier_homopolymer.tsv`, with minus without): every
    change is from −0.0055 to +0.0044, within the classifiers' noise
    (about ±0.0045). Against its own run, the pair classifier moves by
    +0.0014 (DRR394916), +0.0044 (DRR276626) and −0.0005 (ERR15600747);
    `novaseq6000-pooled` against the never-fitted runs by +0.0037
    (DRR260182), −0.0021 (SRR30646135) and +0.0027 (ERR12737258).
  - Costs and limits:
    - Read 2's cycles 81 or more after a run of 8 or 9 get about twice
      the run's loss (Q11 0.025–0.034 against 0.009–0.016).
    - Runs of 30 or more are 3.7 times as common in DRR276626's reads 2 as
      in reads from GRCh38 (447 against 122) and poorer. Poor reads seem
      to make or lengthen runs, which the model's errors do not: in real
      data part of the loss near a run is the cause of the run, and the
      model gives all of it to the run.
    - The loss before a run is largest for runs starting at cycles 60–79;
      its cause is not settled.
    - Runs of C or G are left out: real reads are poor before them
      already, as if poor reads made them.
    - The mates' strengths are independent.
    - The effect follows the read's true bases: reads of uniform bases
      have fewer runs, and are 0.1–0.14 better in mean Q than the
      profile's.
    - Generation takes about 12 % more CPU.
- **GC quality effect (#36).** Real reads that are GC-rich or GC-poor are
  poorer (`scripts/acceptance/illumina_gcquality.sh`; results in
  `scripts/acceptance/calibrate/illumina/results/gcquality/`):
  - Measure: each read's true GC is the share of G and C in GRCh38 over its
    span of a proper pair's fragment (minimap2 -ax sr, both mates MAPQ 30
    or more, insert at least the read length). The called bases would
    count the G calls of failing reads and the adapter of short inserts,
    and make poor reads look GC-rich. Over the reads without a run of A or
    T of 8 or more, the mean calls below the top value by GC bin (0, 0.15,
    0.2, then steps of 0.05 to 0.75 or more), relative to GC 0.40–0.45, is
    the statistic: aligned real reads are better than generated ones at
    every GC, because their poor artefacts (clipped, unmapped) do not
    align, so only the curve's shape is compared. At GC 0.75 or more, read
    1 has 2.28 (DRR394916), 2.52 (DRR276626) and 1.29 (ERR15600747) times
    as many low calls as at 0.40–0.45 (read 2: 1.59, 2.04, 1.08), and the
    never-fitted runs 1.43 (DRR260182), 1.94 (ERR12737258) and 1.83
    (SRR30646135); at 0.15–0.20, the fitted runs 1.12–1.20. Generated
    without the effect, GC-rich reads have slightly fewer (0.86–0.99): the
    classes' context factors make them better.
  - Model (`illumina.GCQuality`): a read without a run takes the class
    weights of its GC bin, the homopolymer effect's run-free weights
    tilted toward the poorer classes, W[g][k] ∝ Weight[k]·exp(β[g]·L[k])
    with L[k] class k's mean low calls, then raked (iterative proportional
    fitting) so that over the GC distribution of the run-free reads they
    average to Weight: reads of human GC keep the profile's per-cycle
    fractions, and β of the reference bin is 0. A read with a run keeps
    RunWeight. The mates' joint class weights are tilted by both mates'
    factors, J'[k1][k2] ∝ J[k1][k2]·f1[k1]·f2[k2] with f = W[g]/Weight, so
    the coupling is kept. The read's GC bin is that of its true bases;
    the effect draws no extra random values.
  - Fit: indirect inference. β[g] moves by log(R[g]/M[g]) over a slope of
    log M in β, R the run's curve (the mean of the runs' for the pooled
    profile) and M that of reads generated without the effect (fit) or
    with the current fit (refine, three rounds). The first step takes the
    tilt's own slope at β = 0 (the variance of L over its mean); generated
    reads responded 1.5–2.5 times as much (the tilt is convex in β, and
    the mates' joint weights pass each mate's tilt to the other), so the
    refine rounds take the secant of the last two measurements, bounded to
    0.5–4 times the tilt's slope. With the tilt's slope alone the rounds
    oscillated (drr276626 read 1 at GC 0.75 or more: 8.0 after the fit, 1.7
    after one round and 2.25 after three, against the run's 2.52).
  - Closed loop (mean over the GC bins with 200 reads or more of |relative
    curve − run's|): 0.006 and 0.015 (pooled, read 1 and 2), 0.004 and
    0.013 (drr394916), 0.010 and 0.031 (drr276626), 0.009 and 0.006
    (err15600747), against 0.05–0.29 without the effect. The pooled
    profile against the never-fitted runs: 0.055 and 0.053 (ERR12737258;
    0.185 and 0.109 without), 0.047 and 0.095 (SRR30646135; 0.150 and
    0.110), 0.119 and 0.090 (DRR260182; 0.098 and 0.076). Mean Q moves by
    0.015 or less, the distribution of low calls per read by 0.0016 or
    less, and the mates' correlation below Q30 by 0.005 or less.
  - Classifiers (`classifier_gcquality.tsv`, with minus without): every
    change is from −0.0022 to +0.0032, within the classifiers' noise.
  - Costs and limits:
    - The curve is one per profile, and runs differ: DRR260182's GC-rich
      reads are poorer by less than the pooled runs' and its reads of GC
      0.50–0.60 are better, so the pooled effect takes it 0.02 further
      from its curve; ERR12737258's and SRR30646135's GC-poor reads are
      barely poorer, if at all (0.93–1.05), where the pooled runs' are
      1.15–1.18.
    - GC 0.75 or more is one bin of about 250 reads per run.
    - Reads with a run of A or T take RunWeight whatever their GC.
    - Generation takes about 7 % more CPU.
- **Qualities now depend on the read's bases (#35)**, which brought the
  quality classifier from 0.586 to 0.524. Real NovaSeq qualities depend on
  the base's context more than on the base itself (R1 P(Q25) 0.047 after TT,
  0.019 after CA; quality drops after GG), and the effect differs between
  good and poor reads, so the model multiplies each read class's Q11/Q25
  probabilities by factors of the 4-base context (two bases before, the
  base, one after), fitted to DRR276626.
- **What still separates qualities:** the arrangement of low calls along
  the read (#36; `scripts/acceptance/calibrate/illumina/results/heldout/structure_compare.tsv`).
  In all six runs:
  - good reads (1–4 calls below Q37) rarely repeat a Q11: P(Q11 | Q11)
    0.005–0.009, against 0.022–0.070 in the profiles;
  - Q11 is followed by Q25 more often, especially in cycles 1–30: 0.12–0.15,
    against 0.06–0.10;
  - good reads have their low calls at the read's end, while poor reads
    plateau after cycle 60; the model gives every read the same shape;
  - low calls cluster 2–20 cycles apart, and long low segments start
    mid-read (median cycle about 105, 9% reaching the end).

  Per-class cycle curves with a fitted carry between bins reproduce all of
  this except long runs. They improve each profile against its own run
  (read 2 −0.007 to −0.014, pair −0.008 to −0.013) but not against the
  never-fitted runs taken together (medians: read 1 +0.010, read 2 −0.006,
  pair +0.004), so they are not used. Each profile becomes closer to a copy
  of its own run, and real runs differ that much from each other. Part of
  the remaining per-read signal is in per-base mean quality and read-level
  effects (GC-rich, homopolymer and poly-G reads are poorer in real data;
  the homopolymer and GC quality effects above now model runs of A or T
  and GC).
  Read 2 also shows poly-G 4-mers in real data.
- A single region biases composition (chr22: sequence 0.618), so the
  whole-genome reference is the meaningful comparison.

The data is not yet indistinguishable from real reads, and these numbers
say by how much and why.

---

## 2. HMM sequence model

`phantom-science train` builds a model and `generate --hmm-model-path` draws
bases from it. Without a model, bases are uniform random.

### States and transitions

The hidden states are all (k−1)-mers over {A, C, G, T}. For k = 4 (the
default) there are 4³ = 64 states. T[s][b] = P(next base = b | state s), so
each state has 4 transition probabilities. Each state also has a 42-entry
emission vector for Phred qualities 0 to 41.

### Training

Training is a single counting pass, not iterative EM.

- `train` reads each VCF record's REF allele and first ALT allele and
  concatenates them. It does not read a reference genome, so the sequence
  context around variants is not learned.
- The adaptive model (`--model-type adaptive`, the default) streams that
  sequence in 100 KB chunks. Each chunk is prefixed with the last k−1 bases
  of the previous one, so chunked training equals training on the whole
  sequence. It counts each (k−1)-mer context followed by its next base.
- Both models estimate P(b | s) = (c(s,b) + 1) / (c(s) + 4), a pseudocount of
  1 per base, so unseen transitions keep a small probability. The start
  state is drawn from the smoothed (k−1)-mer frequencies. `markov_test.go`
  checks every cell against a direct tally.
- The k-mer model (`--model-type kmer`, k from 2 to 8) holds the sequence in
  memory and trains with `TrainFromReferenceGenome`.
- A VCF carries no base qualities, so emissions are not learned from it.

A model trained on little data mostly reproduces the smoothed counts. Before
0.10.0, missing normalisation and an off-by-one context made a model trained
on three short alleles generate reads of a single repeated base; now the same
input gives balanced bases (A 14890, C 14775, G 15186, T 15149 of 60,000).

### Generation-time reweighting in the adaptive model

`AdaptiveHMMModel` (`internal/genomics/authenticity/adaptive_hmm_model.go`)
still reweights transitions during generation for sequence complexity and
against homopolymer runs of 5 or more. These are modelling choices; no test
compares their effect with real data. The GC-content and CpG targets of
earlier versions were removed.

---

## 3. Population genetics: structured coalescent

`internal/genomics/population` simulates unlinked loci under a
multi-population coalescent with exponential growth, bottlenecks and
population splits (`SimulateJointPanel`). Coalescence uses the diploid rate,
with E[T₂] = 2N generations for a pair of lineages
(`TestStructured_ConstantN_PairwiseCoalescence`).

### Presets

`PresetDemography` (`presets.go`) models four 1000 Genomes populations as one
tree, with no migration and no admixture:

| Population | Ne | Growth per generation (last 204 generations) | Bottleneck | Split |
|---|---|---|---|---|
| YRI | 12,300 | 1.66% | 1000 for 20 generations from 2000 | root |
| CEU | 11,418 | 0.38% | 2000 for 400 generations from 1600 | from YRI, 2800 generations ago |
| CHB | 9,025 | 0.48% | 1500 for 100 generations from 1800 | from CEU, 1800 generations ago |
| MXL | 8,500 | 0.45% | 1200 for 100 generations from 1500 | from CHB, 600 generations ago |

Mutation rate 1.25 × 10⁻⁸ per bp per generation. Loci are simulated without
recombination, so the coalescent produces no linkage disequilibrium within a
locus. Other codes map to the closest preset as proxies: LWK, GWD and AFR to
YRI; GBR, TSI and EUR to CEU; JPT, CHS, EAS and ASN to CHB; PUR and AMR to
MXL. MXL is a Native-American-like branch, and its European and African
admixture is not modelled. `presets.go` documents where each parameter comes
from and which were calibrated.

### What the tests check

`presets_test.go` simulates YRI, CEU and CHB together (50 diploids each, 2000
loci of 10 kb). From one run on 2026-10-18:

| Check | Test | Result |
|---|---|---|
| π ordering YRI > CEU, CHB (at 4σ) | `TestPresets_DiversityOrdering` | π = 6.04, 5.62, 5.81 × 10⁻⁴ per bp |
| WC F_ST YRI–CEU in 0.10–0.16 | `TestPresets_FSTLiteratureRanges` | 0.143 ± 0.004 |
| WC F_ST YRI–CHB in 0.09–0.15 | same | 0.136 ± 0.003 |
| WC F_ST CEU–CHB in 0.06–0.12 | same | 0.096 ± 0.002 |
| Two samples of one population: F_ST < 0.02 | `TestPresets_SamePopulationNullFST` | 0.000 |

The literature ranges are the ones recorded in
`internal/population/fst_analysis.py` (removed after v0.9.0). Split times and bottleneck durations
were calibrated to fall inside them, so these checks confirm the calibration
rather than test it independently.

### Where it is used

`NewPopulationPanel` and `NewJointPanels` build variant panels (sites,
frequencies, genotypes) from one seeded simulation. `generate` and `train` do
not use the coalescent. Their `--population` flag only names a model file.
Trio generation in `scenario` uses it: `internal/population` runs
`SimulateJointPanel` with the scenario population's preset over one locus
spanning the scenario region and reads each haplotype's derived alleles from
`JointSite.Carriers`.

---

## 4. Statistics

### 4.1 Jensen-Shannon divergence

    JS(P ‖ Q) = ½ KL(P ‖ M) + ½ KL(Q ‖ M)    where M = (P + Q) / 2
    KL(P ‖ Q) = Σ P(x) log₂(P(x) / Q(x))

Range [0, 1] in bits (the default base is 2).

Implementation: `internal/genomics/authenticity/statistics/jensen_shannon.go`.
Tests: `jensen_shannon_test.go`.

### 4.2 F_ST (Weir and Cockerham 1984)

Inputs: allele frequency pⱼ and diploid sample size nⱼ for each of r
populations.

    N   = Σ nⱼ                                  total individuals
    p̄   = Σ nⱼ·pⱼ / N                           weighted mean frequency
    nᶜ  = (N − Σ nⱼ²/N) / (r−1)                 size-correction factor

    MSG = Σ nⱼ·(pⱼ − p̄)² / (r−1)               mean square between populations
    MSW = Σ nⱼ·pⱼ·(1−pⱼ) / (N−r)               mean square within populations

    F_ST = (MSG − MSW) / (MSG + (nᶜ−1)·MSW)

The result is clamped to [0, 1]. `Valid` is false when MSG ≤ 0 (no
between-population variance). `ComputeMultiLocusFST` averages valid loci.

Implementation: `statistics/fst.go`. Tests: `fst_test.go`.

### 4.3 Hardy-Weinberg equilibrium test

Inputs: genotype counts n_AA, n_Aa, n_aa (N individuals).

    p̂    = (2·n_AA + n_Aa) / (2·N)
    E_AA = N·p̂²,  E_Aa = 2·N·p̂·(1−p̂),  E_aa = N·(1−p̂)²

    χ² = Σ (O − E)² / E    (1 degree of freedom)
    p  = erfc(√(χ²/2))     (exact for 1 df)

Implementation: `statistics/hwe.go`. Tests: `hwe_test.go`.

### 4.4 Linkage disequilibrium (r², D, D′)

Inputs: phased haplotype counts n_AB, n_Ab, n_aB, n_ab (N haplotypes).

    p_A = (n_AB + n_Ab) / N,    q_a = 1 − p_A
    p_B = (n_AB + n_aB) / N,    q_b = 1 − p_B

    D    = n_AB/N − p_A·p_B
    r²   = D² / (p_A·q_a·p_B·q_b)
    D_max = min(p_A·q_b, q_a·p_B)    if D > 0
          = max(−p_A·p_B, −q_a·q_b)  if D ≤ 0
    D′   = D / D_max                  (range [−1, 1])

Implementation: `statistics/ld.go`. Tests: `ld_test.go`.

### 4.5 Multinomial Naive Bayes classifier

Features: a 256-element 4-mer count vector. A sequence of length L gives L−3
counts.

    θ_{c,k} = (count_k(c) + α) / (Σⱼ count_j(c) + α·256)    with α = 1
    class   = argmax_c  [ log P(c) + Σₖ xₖ · log θ_{c,k} ]

`CrossValidate` runs k-fold stratified cross-validation and returns the mean
and standard deviation of the per-fold accuracy.

Implementation: `internal/testing/naive_bayes.go`. Tests:
`naive_bayes_test.go`.

### 4.6 1-Wasserstein distance (supplementary)

`CompareDistributions` reports it next to the JS divergence. It integrates
|CDF_P − CDF_Q| over the N k-mers sorted lexicographically and divides by
N − 1. This is a Wasserstein distance with uniform cost on lexicographic rank,
not an earth-mover distance with Hamming cost between k-mers. Use the JS
divergence for biological comparisons.

---

## 5. Nanopore models

### 5.1 Basecaller error and quality model

`internal/genomics/nanopore/errmodel` (since 0.8.0) applies per-base errors
in one pass over the true sequence. Each base is deleted with probability
Del + homopolymer excess, substituted with probability Sub, and followed by an
inserted base with probability Ins:

| Tier | Sub | Ins | Del | Homopolymer excess cap | Modal read Q |
|---|---|---|---|---|---|
| sup | 0.8% | 0.8% | 1.0% | 4% | 20 |
| hac | 1.6% | 1.4% | 2.0% | 6% | 15 |
| fast | 5.0% | 3.5% | 6.5% | 10% | 10 |

The homopolymer excess grows with run length L as cap · (1 − exp(−(L−1)/4)).
Read quality is the ONT mean Q, −10·log10(mean(10^(−q/10))). These values are
taken from the project roadmap and published ranges (sources are in the
package comment). They are not fitted to real data, and no test compares
the output with real basecalls. `errmodel_test.go` checks that the realised
rates, homopolymer deletions and qualities match the parameters
(`TestRatesPerTier`, `TestHomopolymerDeletions`, `TestQualities`).

### 5.2 Read lengths

`internal/genomics/readlen` samples fixed, log-normal (from N50 and median,
or mean and SD), gamma or empirical lengths, with optional truncation.
After generation, reads are checked against the configured distribution
(bounds and a 4σ test on the mean). A standalone `validate` reports length
statistics (count, min, max, mean, N50), since it does not know the intended
distribution.

### 5.3 Raw signal

`internal/genomics/signal` reimplements squigulator's algorithm: k-mer
pore-model levels, gamma dwell, level and white noise, baseline drift,
stalls, skips, an adapter leader, poly-A/T plateaus and int16 digitisation.
The pore models are ONT's published tables, scaled to pA with the fixed
standardisation in Dorado's `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` config
(mean 93.6924 pA, stdev 23.5067 pA).

`scripts/acceptance/dorado_identity.sh` basecalls the signal with Dorado
SUP and aligns the calls to the source sequences. Measured on 2026-10-18
with Dorado 2.1.2:

| Signal | Median identity |
|---|---|
| Real R10.4.1 reads (`ont-open-data/pgx_as_2025.07`, against GRCh38) | 98.52% |
| squigulator 0.5.0 | 91.47% |
| `signal`, default DNA profile | 90.79% |
| `signal`, the 0.8.0 DNA profile | 88.05% |

The DNA profile's dwell, stall, skip and noise values were chosen in these
runs: short dwells and skips cost accuracy, and the real dwell tail is
reproduced by stalls on a low-variance gamma dwell (mean dwell 13.0
samples/base, CV 0.89; real 13.1, CV 1.08). `dorado_identity.sh` therefore
passes signal within one point of squigulator on the same truth rather than
at a fixed identity.

**Where the gap comes from** (#28; `scripts/acceptance/calibrate/`, 2000
reads per condition, bootstrap 95% CIs; results in
`scripts/acceptance/calibrate/results/dna.tsv`, measured 2026-10-20):

| Condition | Median identity [95% CI] |
|---|---|
| Real reads (4120 aligned to GRCh38) | 98.54 [98.52, 98.58] |
| `signal`, uniform random input | 90.80 [90.76, 90.82] |
| `signal`, GRCh38 pseudo-reads | 91.75 [91.67, 91.82] |
| squigulator, GRCh38 | 93.74 [93.68, 93.80] |
| squigulator with ONT's `9mer_levels_v1`, GRCh38 | 91.63 [91.52, 91.76] |
| `signal` with squigulator's levels, GRCh38 | 93.81 [93.74, 93.87] |
| `level_tau` 0.5 / 1 / 2 / 4 | 91.49 / 91.29 / 87.77 / 72.90 |

- **Composition, +1.0 point:** real-genome input against uniform random
  bases.
- **The level table, +2.1 points:** squigulator's R10 levels instead of
  ONT's `9mer_levels_v1`; squigulator loses the same with ONT's table. This
  was all of squigulator's lead over `signal`.
- **Ruled out:** level smoothing between k-mers (`level_tau`, worse at every
  τ, so it is 0 by default), per-sample noise matched to real reads, a level
  shift, and a per-k-mer stdv.
- **Remaining ~4.6 points:** the k-mer level model itself, which squigulator
  shares. Real per-base levels fit either table at r 0.70–0.72, against 0.85
  for synthetic signal; CpG k-mers sit 3.8 pA lower in native (methylated)
  DNA. Closing this needs a level table fitted by a resquiggler; refitting
  ONT's table from Dorado's move boundaries made identity worse (77.5%).

**RNA004** (`rna004_130bps_4khz`, Dorado `rna004_130bps_sup@v5.3.0`, the six
100-nt control constructs of `ont-open-data/rna-modbase-validation_2025.03`,
`results/rna.tsv`): the profile is calibrated against the real reads
(adapter 0.7 s at 62 pA, scaling 17/80 pA from Dorado's model config, 3.0 pA
noise through `model_stdv`, no white noise, drift or skips). Real reads
reach 97.67% median identity; calibrated `signal` 72.92% [72.09, 73.75]
(72% of reads align), up from 63.41% (62%); squigulator 82.86%. The main
missing piece is a per-k-mer stdv, which ONT's RNA004 table does not carry:
with squigulator's per-k-mer-stdv table, 97% of reads align and identity is
77.8%. Synthetic RNA004 signal is not yet basecalled like real signal.

### 5.4 cDNA transcriptome

`scripts/acceptance/transcriptome_bambu.sh` runs Pychopper, minimap2 and
Bambu on simulated cDNA reads and scores them against the simulation's
truth. On GRCh38 chr22 with GENCODE v49 (200,000 reads, novel rate 0.2,
2026-10-18): Bambu transcript counts correlate with the true read counts at
Pearson 0.872 (log1p) and Spearman 0.832; Bambu (NDR 1) reports novel
isoforms with precision 0.90 against the injected exon skips, and recovers
55% of the injected exon-skip isoforms that hold at least 5 reads and 5% of
their gene's reads.

---

## 6. Summary

| Model or metric | Implemented | Validated against | Not validated |
|---|---|---|---|
| JS divergence, F_ST, HWE, LD, Wasserstein | yes | unit tests of the formulas | — |
| Naive Bayes classifier | yes | null and GC-skew calibration | real vs synthetic accuracy |
| HMM sequence model | yes | unit tests | resemblance to real sequence |
| Structured coalescent presets | yes | literature F_ST ranges, π ordering (calibrated) | LD, admixture, other populations |
| Illumina qualities and errors | run profiles: NovaSeq 6000 (read classes), HiSeq X Ten and HiSeq 2000 (latent model) | fitted runs and never-fitted runs of each instrument (classifiers, calibration statistics, indel errors where mates overlap) | other instruments and software; HiSeq read names and lengths (#53); CASAVA's Q2 mark (#54) |
| ONT error and quality model | yes | parameter round trip | real basecalls |
| Raw signal | yes | BLOW5 format (slow5tools, blue-crab); Dorado identity against squigulator; gap to real reads attributed (composition, level table, level model) | DNA identity ~6.8 points below real; RNA004 ~25 points below real |
| cDNA transcriptome | yes | Bambu counts and novel-isoform discovery | real cDNA libraries |

---

## 7. References

1. Weir, B.S. & Cockerham, C.C. (1984). Estimating F-statistics for the
   analysis of population structure. *Evolution* 38(6), 1358–1370.
2. Lewontin, R.C. (1964). The interaction of selection and linkage.
   *Genetics* 49(1), 49–67.
3. Hill, W.G. & Robertson, A. (1968). Linkage disequilibrium in finite
   populations. *Theoretical and Applied Genetics* 38(6), 226–231.
4. Bird, A.P. (1980). DNA methylation and the frequency of CpG in animal DNA.
   *Nucleic Acids Research* 8(7), 1499–1504.
5. Lander, E.S. et al. (2001). Initial sequencing and analysis of the human
   genome. *Nature* 409, 860–921.
6. Wigginton, J.E., Cutler, D.J. & Abecasis, G.R. (2005). A note on exact
   tests of Hardy-Weinberg equilibrium. *Am. J. Hum. Genet.* 76, 887–893.
7. McCallum, A. & Nigam, K. (1998). A comparison of event models for Naive
   Bayes text classification. *AAAI Workshop on Learning for Text
   Categorization.*
8. Tennessen, J.A. et al. (2012). Evolution and functional impact of rare
   coding variation from deep sequencing of human exomes. *Science* 337,
   64–69.
9. Gravel, S. et al. (2011). Demographic history and rare allele sharing
   among human populations. *PNAS* 108(29), 11983–11988.
10. Delahaye, C. & Nicolas, J. (2021). Sequencing DNA with nanopores:
    Troubles and biases. *PLoS One* 16, e0257521.
11. squigulator, the nanopore signal simulator whose algorithm
    `internal/genomics/signal` reimplements:
    https://github.com/hasindu2008/squigulator
