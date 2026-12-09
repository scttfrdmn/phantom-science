# Acceptance scripts

These scripts check phantom-science output against the real tools of the
nanopore ecosystem. They need external software, so they are run by hand,
not in CI. Each one checks for its tools before doing any work and says what
is missing.

| Script | Checks | Issue | Status |
|---|---|---|---|
| `slow5_validate.sh` | BLOW5/SLOW5 files pass slow5tools and convert to pod5 | #15 | Passed: 132/132 checks with slow5tools 1.5.0 and blue-crab 0.6.0 (recorded in #15) |
| `dorado_identity.sh` | Dorado basecalls of synthetic signal match the source sequences | #14 | Passed: 90.79% median identity against a squigulator baseline of 91.47% (threshold 90.46%), Dorado 2.1.2 SUP v5.2.0 |
| `calibrate/` | Ablation of the synthetic-vs-real basecalling gap, DNA R10.4.1 and RNA004 | #28 | Run 2026-10-20: results in `calibrate/results/` (see below) |
| `transcriptome_bambu.sh` | Bambu quantification and novel-isoform discovery on simulated cDNA | #13 | Completed on GRCh38 chr22 / GENCODE v49: count Pearson 0.872, Spearman 0.832; novel precision 0.90, recall 0.55 |
| `pycoqc.sh` | PycoQC reads a generated `sequencing_summary.txt` | #16 | Passed: PycoQC 2.5.2 counted all 537 reads |
| `illumina_heldout.sh` | The Illumina run profiles (three single-run, one pooled) against three held-out NovaSeq 6000 runs and against real-run-vs-real-run distances | #35, #36 | Run 2026-10-25: results in `calibrate/illumina/results/heldout/` (see below) |
| `illumina_heldout.sh`, HiSeq | The HiSeq X Ten and HiSeq 2000 run profiles (latent quality model) against their runs, never-fitted runs of the same instrument and real-run-vs-real-run distances | #39, #43 | Run 2026-12-08: results in `calibrate/illumina/results/heldout-hiseqx/` and `heldout-hiseq2000/` (see below) |
| `illumina_indels.sh` | Illumina indel error rates where mates overlap (three fitted runs, their pool, three held-out runs), the fit of the indel model, and the closed loop on generated reads | #30 | Run 2026-10-25: results in `calibrate/illumina/results/indels/` (see below) |
| `illumina_gcbias.sh` | Library GC bias: fragment GC of real pairs against reads generated without the bias, each profile's fit, the closed loop, the never-fitted runs at their own insert sizes, and the classifiers | #36 | Run 2026-12-04: results in `calibrate/illumina/results/gcbias/` (see below) |
| `illumina_readthrough.sh` | Adapter read-through of short inserts and read-2 failures: each run's share and calls, each profile's fit, the closed loop, and the classifiers | #36 | Run 2026-12-04: results in `calibrate/illumina/results/readthrough/` (see below) |
| `illumina_channels.sh` | Channel strengths: how unevenly each read's low calls fall on its bases and how alike the mates are, against reads generated without the effect; each profile's fit and refinement, the closed loop, and the classifiers on the profiles' runs and the never-fitted ones | #36 | Run 2026-12-04: results in `calibrate/illumina/results/channels/` (see below) |
| `illumina_homopolymer.sh` | Homopolymer effect: the low calls before, inside and after runs of A or T against reads without one, by run length and distance; each profile's fit (additions, strengths, stickiness, the read classes of reads with and without a run, the mates' joint weights) and refinement, the closed loop, and the classifiers on the profiles' runs and the never-fitted ones | #36 | Run 2026-12-05: results in `calibrate/illumina/results/homopolymer/` (see below) |
| `illumina_gcquality.sh` | GC quality: the low calls of reads without a run of A or T by their true GC (aligned with minimap2) against reads generated without the effect; each profile's fit of GC-dependent class weights and refinement, the closed loop, and the classifiers on the profiles' runs and the never-fitted ones | #36 | Run 2026-12-06: results in `calibrate/illumina/results/gcquality/` (see below) |
| `illumina_sources.sh` | Where reads come from: satellite (HSat2/HSat3), telomeric and mitochondrial reads, the depth of chrX and chrY and the 4-mers of the other reads in six runs, against reads generated from GRCh38's primary chromosomes and from T2T-CHM13v2.0; and the classifiers from each reference | #36 | Run 2026-12-06: results in `calibrate/illumina/results/sources/` (see below) |
| `illumina_composition.sh` | Sample composition: chrX and chrY depth and mitochondrial reads of reads generated from GRCh38 as a female, a male and by length (`--sex none`), against the six runs of `illumina_sources.sh`; the fit of the default mtDNA copy number | #48 | Run 2026-12-07: results in `calibrate/illumina/results/composition/` (see below) |
| `illumina_names.sh` | Read names: the run identity, tiles, reads per tile and well positions in the names of five NovaSeq 6000 runs, and the well lattice `generate` names reads with | #46 | Run 2026-12-06: results in `calibrate/illumina/results/names/` (see below) |
| `../fetch-pore-model.sh` | Downloads an ONT k-mer pore model for `signal` | #14 | Used for the end-to-end example below |

Until a script has been run, the feature it checks has only the repository's
own tests behind it. S3 output (#16) is tested only against a fake uploader,
not against real AWS.

Commands below are run from the repository root. Build the binary first with
`make build` or `CGO_ENABLED=0 go build -o phantom-science .`.

## fetch-pore-model.sh

Downloads an ONT k-mer level table from
[nanoporetech/kmer_models](https://github.com/nanoporetech/kmer_models). The
tables are not shipped with phantom-science; read ONT's licence in that
repository before you use or share them.

- Tools: `curl` or `wget`.
- Models: `dna_r10.4.1_e8.2_400bps` (default), `dna_r10.4.1_e8.2_260bps`, `rna004`
  (`--list` prints them).
- Output: `DEST_DIR/<model>/9mer_levels_v1.txt`. The path is printed on
  stdout. `DEST_DIR` defaults to
  `${PHANTOM_PORE_MODEL_DIR:-$HOME/.cache/phantom-science/pore-models}`.
  `KMER_MODELS_REF` selects a branch, tag or commit (default `master`).
- Pass: the file has exactly 262144 well-formed 9-mer rows. Exits 1 if the
  download fails or the table is malformed, 2 for an unknown model or no
  downloader.

```sh
model=$(scripts/fetch-pore-model.sh dna_r10.4.1_e8.2_400bps)
```

These are two-column tables in standardised units. `phantom-science signal`
detects that and scales them to pA with the profile's scaling.

## slow5_validate.sh (#15)

Validates BLOW5/SLOW5 files with the reference tools. For each file it runs
`slow5tools quickcheck`, `view` (full decode), `stats`, `index` and `get`
(first and last read). It then re-encodes the file to zlib + svb-zd and
checks the records come out unchanged. Every directory holding more than
one `.blow5` file must also `merge` into one valid file. If blue-crab is
installed, each BLOW5 file also goes BLOW5 -> pod5 -> BLOW5, and that round
trip must keep every read ID and sample. Zstd files are re-encoded to zlib
first, because the PyPI blue-crab build cannot read zstd.

- Tools: `slow5tools` (required; build with `make zstd=1`,
  https://github.com/hasindu2008/slow5tools), `blue-crab` and `pod5`
  (optional; `pip install blue-crab`, Python 3.8-3.12). You can give paths
  with `SLOW5TOOLS`, `BLUECRAB` and `POD5`. slow5tools has no `s2p` command.
  BLOW5 -> pod5 conversion is blue-crab's.
- Without arguments it first writes sample files with
  `go test -run TestWriteSampleFiles ./internal/genomics/slow5/`, so it also
  needs `go`.
- Exit status: 0 all checks passed; 1 a check failed; 2 slow5tools missing;
  3 slow5tools checks passed but the pod5 step was skipped (no blue-crab).

```sh
scripts/acceptance/slow5_validate.sh                 # writer sample files
scripts/acceptance/slow5_validate.sh sig/            # output of `phantom-science signal`
SLOW5TOOLS=/opt/slow5tools/slow5tools BLUECRAB=$VENV/bin/blue-crab \
    scripts/acceptance/slow5_validate.sh sig/*.blow5
```

## dorado_identity.sh (#14)

Converts synthetic BLOW5 to pod5 (`blue-crab s2p`; if slow5tools is present
it first re-encodes to zlib + svb-zd). It then basecalls with Dorado
(`--emit-moves`), aligns the calls to the truth with minimap2 (`map-ont`, or
`splice -uf -k14` with `--rna`) and reports median, mean and aggregate
identity (PAF matches / alignment block length, primary alignments) and
mean query coverage. It also prints a dwell histogram from the move tables.
With `--real-pod5` it compares dwell and pA level distributions against
real data, e.g. a pod5 file from `s3://ont-open-data/pgx_as_2025.07`
(PromethION FLO-PRO114M, 5 kHz).

- Tools: `blue-crab`, `dorado`, `minimap2`, `samtools`, `awk` (required).
  `slow5tools` and `squigulator` are optional. The level comparison also
  needs python3 with `pod5` and `numpy`.
- Arguments: `--blow5 FILE` (one file) and `--truth FASTA|FASTQ` (required).
  Optional: `--model` (default `sup`), `--real-pod5`, `--outdir` (default
  `./dorado_identity_out`), `--threads` (default 8), `--device`, `--rna`,
  `--squigulator [PATH]`, `--tolerance` (default 1.0 points),
  `--min-identity` (default 90.5%).
- Pass: median identity at or above the threshold and below 99.9% (at or
  above 99.9% means the noise model is too clean). Exits 0 on pass, 1 on
  fail, 2 on usage or tool errors.
- Threshold: synthetic signal from ONT's k-mer level tables cannot reach the
  identity of real reads. On 2026-10-18, with Dorado 2.1.2 and
  `dna_r10.4.1_e8.2_400bps_sup@v5.2.0`, real R10.4.1 reads
  (`pgx_as_2025.07`, 348 reads at MAPQ >= 20 against GRCh38) reached 98.52%
  median identity, and squigulator 0.5.0, the algorithm `signal`
  reimplements, reached 91.47% on the same truth as phantom-science. The
  pass threshold is therefore relative to squigulator: with
  `--squigulator`, the script simulates the same truth with squigulator,
  basecalls it the same way, and passes `signal` output within `--tolerance`
  points of it. Without it, `--min-identity` applies (90.5%: that baseline
  minus one point).
- Measured with the default `dna_r10.4.1_e8.2_400bps_5khz` profile, on the
  end-to-end example below (158 reads, seed 1): median identity 90.79%;
  dwell from Dorado's moves mean 13.03 samples/base, CV 0.886 (real: 13.12,
  CV 1.077 over 5,325 reads); signal mean 93.8 pA, SD 23.8 (real: 97.8 pA,
  SD 24.3).
- `signal --profile-set NAME=VALUE` overrides profile parameters for
  calibration runs; the overrides are recorded in the manifest.
- `signal` writes one BLOW5 file per `--reads-per-file` reads (default 4000).
  Either pass one chunk, raise `--reads-per-file` so the run fits in one
  file, or merge the chunks first:
  `slow5tools merge sig/ -o sig.blow5`.

## calibrate/ (#28)

Measures where the identity gap between synthetic and real signal comes
from. Each condition is a truth read set plus a simulator (`signal` with
`--profile-set` overrides, squigulator, or a real pod5). `eval.sh` converts
the signal to pod5, basecalls it with Dorado (`--emit-moves`), aligns the
calls to the truth with minimap2 and appends one row to a results TSV:
median identity with a bootstrap 95% CI over reads (1000 resamples), Dorado
move-table dwell statistics, signal statistics measured the same way on
synthetic and real reads (robust per-sample noise, lag-1 autocorrelation
of first differences, per-base level spread, and the correlation of
per-base levels with the k-mer table), the git SHA, the `TOOLS.lock`
sha256, the device and the date. Intermediates are deleted once a row is
written.

- Files: `conditions.tsv` (DNA) and `conditions_rna.tsv` (RNA004) list the
  conditions and pin the inputs by sha256; `run_conditions.sh` runs them in
  order and skips rows already in the results; `make_inputs.py` builds the
  truth sets (`regions.tsv` pins the 2000 GRCh38 regions); `measure.py`
  scores one condition; `squig_table.py` recovers squigulator's built-in
  level tables from `--ideal`/`--ideal-time` signal of a de Bruijn
  sequence; `fit_table.py` and `kmer_noise.py` compare per-k-mer levels and
  noise between real and synthetic reads.
- Tools: those of `dorado_identity.sh` plus squigulator, `pod5` and numpy
  (the blue-crab venv). Paths default to the `/tmp/ps-accept` layout; see
  the script headers.
- Inputs: DNA, 2000 GRCh38 pseudo-reads of 2-8 kb (10.0 Mb, GC 40.9%) and
  2000 uniform random reads of the same lengths from `generate`; real reads
  from `pgx_as_2025.07` (all 5325, MAPQ >= 20 against GRCh38). RNA004, 1200
  reads of the 6 control constructs of `rna-modbase-validation_2025.03`
  and the first 3000 reads of its `control_rep1.pod5`.

DNA, Dorado 2.1.2 `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` on Metal
(`results/dna.tsv`; the profile is the `dna_r10.4.1_e8.2_400bps_5khz`
preset unless stated):

| Condition | Median identity [95% CI] |
|---|---|
| Real reads | 98.54% [98.52, 98.58] |
| Uniform random reads | 90.80% [90.76, 90.82] |
| GRCh38 reads | 91.75% [91.67, 91.82] |
| squigulator 0.5.0, uniform / GRCh38 | 91.50% / 93.74% |
| squigulator with ONT's table, GRCh38 | 91.63% |
| GRCh38, squigulator's levels (constant stdv) | 93.81% [93.74, 93.87] |
| ... and no stalls | 93.96% [93.90, 94.00] |
| GRCh38, squigulator's levels and per-k-mer stdv | 92.88% |
| `level_tau` 0.5 / 1 / 2 / 4 samples | 91.49% / 91.29% / 87.77% / 72.90% |
| `level_tau` 8 | 254 of 2000 reads aligned |
| `level_noise_scale` 1.2 / 0.5 | 91.59% / 5 of 2000 aligned |
| +5.2 pA level shift (`model_shift` 98.921) | 91.71% |
| ONT's table refit to real reads (`fit_table.py`) | 77.54% |

- Composition is worth about 1 point with ONT's table (2 with
  squigulator's levels), and the level table about 2 points; everything
  else is worth at most 0.2 points or makes identity worse. Level smoothing
  lowers identity even at τ = 0.5 samples, where the autocorrelation of
  first differences already matches real reads (+0.046 vs +0.048).
- The remaining 4.6 points are shared with squigulator and are the k-mer
  level model: real per-base levels fit the tables at r = 0.70 (ONT) and
  0.72 (squigulator) against 0.85 for synthetic signal, and CpG k-mers sit
  3.8 pA lower in native, methylated DNA. Refitting the table from
  Dorado's move segmentation made things worse; that needs a resquiggler.
- Dwell from Dorado's moves: real 13.12 samples/base, CV 1.08; the preset
  gives 13.12, CV 0.94. Without stalls the CV drops to 0.61, so stalls stay.
- squigulator's built-in R10 table is a different table from ONT's
  `9mer_levels_v1` (r = 0.994, 2.6 pA RMS apart after a linear fit). Its
  RNA004 table is ONT's `rna004` table at 17.57 x + 84.04 pA with a
  per-k-mer stdv. Pass either to `signal --pore-model` after recovering it
  with `squig_table.py`.

RNA004, Dorado 2.1.2 `rna004_130bps_sup@v5.3.0` (`results/rna.tsv`;
aligned with `minimap2 -x map-ont -k5 -w1 -m10 -s15 -n2`, because at
`-k10 -w5` only about 1% of synthetic reads of the 100-nt constructs
align). Columns: aligned reads, median identity of aligned reads, and the
median over all reads of matched bases / construct length:

| Condition | Aligned | Median identity | Matched |
|---|---|---|---|
| Real reads | 99.9% | 97.67% [97.65, 97.70] | 0.84 |
| squigulator 0.5.0 | 97.9% | 82.86% | 0.39 |
| Old `rna004_130bps_4khz` preset | 61.7% | 63.41% | 0.12 |
| Calibrated preset (`rna_cal`) | 72.1% | 72.92% [72.09, 73.75] | 0.28 |
| ... with squigulator's per-k-mer stdv | 96.8% | 77.78% | 0.62 |

The calibrated values (adapter 0.7 s at 62 pA, Dorado's 17/80 pA scaling,
3.0 pA per-sample noise and no white noise or drift, dwell CV 0.31, no
skips) are measured on the real reads; `rna_preset` reruns the committed
preset without overrides and reproduces `rna_cal` exactly. Within the CIs,
speed (115 instead of 130 bps: 72.08%), no stalls (73.33%, but dwell CV
0.60 against 1.15 for real reads) and level smoothing (`level_tau` 0.5:
73.17%) do not change identity. The main measured lever is a per-k-mer
stdv, which ONT's RNA004 table does not carry.

```sh
scripts/acceptance/calibrate/run_conditions.sh --inputs          # DNA
scripts/acceptance/calibrate/run_conditions.sh \
    --conditions scripts/acceptance/calibrate/conditions_rna.tsv \
    --results scripts/acceptance/calibrate/results/rna.tsv       # RNA004
```

## illumina_heldout.sh (#35)

```sh
scripts/acceptance/illumina_heldout.sh hg38.primary.fa   # or no argument: downloads UCSC hg38
```

Streams the first 200,000 read pairs of each run in `RUNS` from ENA
(rejecting runs without binned `#,:F` qualities): the fitted runs DRR276626,
DRR394916 and ERR15600747 and the held-out runs DRR260182, SRR30646135 and
ERR12737258. For each profile in `PROFILES` (`NAME=RUN`, or
`NAME=RUN+RUN+...` for a pooled profile, whose runs all count as its own) it
runs `run_e2e_tests` paired against each run (real vs real, real vs
generated), and for every pair of runs `-real-only -real-fastq-b`, and
compares calibration statistics (`illumina_stats.py`, minimap2 alignments,
`heldout_compare.py`) of every run with the generated reads. Results, with
the md5 of the streamed reads, are in `calibrate/illumina/results/heldout/`:
`classifier_matrix.tsv`, `classifier_spread.tsv`, `profile_matrix.tsv`,
`profile_matching.tsv`, `profile_spread.tsv`, `calibration_stats.tsv`,
`cycle_delta.tsv`, `structure_compare.tsv`, `runs.tsv`, `run.tsv`, and per
read set `sets/NAME/`.
About 45 minutes on 12 cores; 9 GB for the minimap2 index.

## illumina_indels.sh (#30)

```sh
scripts/acceptance/illumina_indels.sh hg38.primary.fa
```

Measures indel errors where the two mates of a proper pair overlap: an
indel in one mate only, after left-normalisation against the reference
(rebuilt from SEQ, CIGAR and MD), is a sequencing error; one in both is the
sample's (`illumina_stats.py indels`). Left out as alignment artefacts:
mates that end inside the repeat, an indel of the other mate within 10
bases or the other mate's mismatches there (the same difference aligned
another way), an insertion and a deletion of one mate within 10 bases
(mismatches aligned as two gaps), and errors of different pairs within 50
bases (misaligned repeats). Errors are counted per homopolymer run by its
length, per short tandem repeat (2-6 base units) by its copies and per
base, with exact Poisson 95 % intervals. Only the overlap is measured (from
cycle insert − read length to the end of both mates, so early cycles come
only from short inserts), and indels within 10 bases of an alignment end
are not compared.

The runs of `RUNS` (default DRR394916 and DRR276626, 4,000,000 pairs each,
whose long inserts rarely overlap, and ERR15600747, 1,000,000) and
`HELDOUT` (DRR260182, SRR30646135, ERR12737258, 1,000,000 each; no profile
is fitted to them) are streamed from ENA and aligned with minimap2; the
pool is the first 1,000,000 pairs of each fitted run. `fit_indels.py` fits
the model's shape to the pool and each profile's insertion and deletion
rates to its run. With `RECOVERY` (default
`novaseq6000-err15600747=2000000`) it builds phantom-science with that
model, generates reads from the reference (seed `SEED` + 1), measures them
(`recovery-PROFILE`) and refits with the rates multiplied by the run's
measured rate over the generated reads' (×1.18 insertions, ×1.06
deletions). It writes `internal/genomics/illumina/profile_indels.go` and
`indel_fit.tsv` (the fits, the held-out runs against the pooled model, the
recovery, and tests of a cycle or mate dependence). Then the closed loop:
reads generated with each profile of `GENERATED` (default
`novaseq6000-pooled=3000000 novaseq6000-err15600747=2000000`) measured
the same way (`generated-PROFILE`, checked by
`TestCalibration_IndelClosedLoop`), and of `FLOOR` without indel errors
(`floor-PROFILE`: what the method finds where there is nothing). Results,
with the md5 of the streamed and generated reads, are in
`calibrate/illumina/results/indels/`: `summary.tsv` (every set's rates),
`indel_fit.tsv`, `runs.tsv`, `run.tsv` and per set `indel_*.tsv`
(summary, classes by repeat, coarser `indel_repeats.tsv`, lengths, sizes,
cycles, qualities, the sample's indels, every error in `indel_events.tsv`).
About 70 minutes on 12 cores with the downloads; 9 GB for the minimap2
index.

| Set | Pairs | Insertions per base (95 %), errors | Deletions per base (95 %), errors |
|---|---|---|---|
| pool (3 × 1,000,000) | 3,000,000 | 4.6·10⁻⁶ (3.8-5.5), 118 | 7.5·10⁻⁶ (6.5-8.7), 194 |
| DRR394916 | 4,000,000 | 6.5·10⁻⁶ (4.3-9.5), 28 | 9.1·10⁻⁶ (6.5-12.5), 39 |
| DRR276626 | 4,000,000 | 6.8·10⁻⁶ (5.0-9.1), 47 | 8.7·10⁻⁶ (6.7-11.3), 60 |
| ERR15600747 | 1,000,000 | 4.5·10⁻⁶ (3.6-5.4), 102 | 7.8·10⁻⁶ (6.7-9.0), 178 |
| DRR260182 (held out) | 1,000,000 | 4.8·10⁻⁶ (4.1-5.7), 145 | 4.4·10⁻⁶ (3.7-5.2), 132 |
| SRR30646135 (held out) | 1,000,000 | 5.4·10⁻⁶ (3.0-8.8), 15 | 7.5·10⁻⁶ (4.6-11.5), 21 |
| ERR12737258 (held out) | 1,000,000 | 4.6·10⁻⁶ (3.6-5.7), 79 | 5.2·10⁻⁶ (4.2-6.4), 90 |
| generated, novaseq6000-pooled | 3,000,000 | 4.6·10⁻⁶ (3.4-6.1), 50 | 7.4·10⁻⁶ (5.9-9.2), 81 |
| generated, novaseq6000-err15600747 | 2,000,000 | 5.2·10⁻⁶ (4.6-6.0), 230 | 7.8·10⁻⁶ (7.0-8.7), 342 |
| generated without indel errors (floor) | 2,000,000 | 1.1·10⁻⁷ (0.4-2.7), 5 | 2.0·10⁻⁷ (0.9-3.9), 9 |

## HiSeq X Ten and HiSeq 2000 profiles (#39, #43)

```sh
# a profile of the latent quality model (fit_latent.py needs numpy)
ACCESSION=ERR1289419 INSTRUMENT="HiSeq X Ten" MODEL=latent SAMPLING=cram \
    PROFILE=hiseqx-err1289419 scripts/acceptance/illumina_calibrate.sh hg38.primary.fa
ACCESSION=ERR194147 INSTRUMENT="Illumina HiSeq 2000" MODEL=latent SAMPLING=sra \
    PROFILE=hiseq2000-err194147 scripts/acceptance/illumina_calibrate.sh hg38.primary.fa
# pooled: ACCESSION="ERR194147 ERR194159 ERR194160" ID=hiseq2000pooled
#   RESULTS=.../results/profiles/hiseq2000-pooled GO_OUT=internal/genomics/illumina/profile_hiseq2000_pooled.go

# held out
RUNS="ERR194147 ERR194159 ERR194160 ERR194161 ERR194146 ERR194158 ERR1019034" \
PROFILES="hiseq2000-err194147=ERR194147 hiseq2000-err194159=ERR194159 hiseq2000-err194160=ERR194160 hiseq2000-pooled=ERR194147+ERR194159+ERR194160" \
INSTRUMENT="Illumina HiSeq 2000" SAMPLING=sra MAX_BINS=41 BINS=2,5,6,...,41 \
RESULTS=scripts/acceptance/calibrate/illumina/results/heldout-hiseq2000 \
    scripts/acceptance/illumina_heldout.sh hg38.primary.fa
```

`MODEL=latent` fits the latent quality model (`fit_latent.py`,
`internal/genomics/illumina/latent.go`) instead of the read classes; the
class, context, mate-coupling and structure steps are skipped.
`fit_latent.py` writes `latent.tsv` (the model), `latent_fit.tsv` (each
fitted statistic, real and model) and `latent_reads.tsv` (the tables the
Go tests draw reads from), and `fit_illumina.py` the profile's Go file.
HGDP's HiSeq X runs (PRJEB6463) are taken from 500 windows over chr1–22 of
their submitted CRAM (`SAMPLING=cram`, `illumina_sample_cram.sh`), because
their ENA FASTQ are in coordinate order. The Platinum Genomes HiSeq 2000
runs (PRJEB3381) were submitted as coordinate-sorted BAM without an index
and their ENA FASTQ start with chrM, so `SAMPLING=sra`
(`illumina_sample_sra.sh`, needs `fastq-dump` of NCBI sra-tools) takes the
pairs from windows spread evenly over the run's paired SRA spots
(`fastq-dump -N/-X`; the end of the paired spots is found by bisection,
because the SRA loader puts unpaired reads last); the windows and the SRA
file are recorded in `sampling_ACCESSION.tsv` and `sra_ACCESSION.tsv`. A run
submitted as FASTQ (ERR1391648) is streamed from ENA either way. With the
reads downloaded, each held-out run takes about an hour on 14 cores.

Pair classifier of `hiseq2000-pooled` against the never-fitted runs, and
the other real runs' scores against them (`results/heldout-hiseq2000/`):

| Run | hiseq2000-pooled | Real runs (Platinum) |
|---|---|---|
| ERR194161 | 0.633 | 0.584–0.668 |
| ERR194158 | 0.643 | 0.618–0.672 |
| ERR194146 | 0.677 | 0.642–0.672 |
| ERR1019034 (SGDP, another pipeline) | 0.852 | 0.803–0.824 |

ERR1019034's software marks the poor end of 12–17 % of reads with Q2
(CASAVA's read-segment quality control indicator), which the Platinum runs
do not have; the profiles do not model it (#54), so the acceptance holds
against the held-out runs of the fitted runs' pipeline.

And of `hiseqx-pooled` (`results/heldout-hiseqx/`, which replaces the
binned profiles' results of 0.18.0):

| Run | hiseqx-pooled | Real runs (HGDP) |
|---|---|---|
| ERR1451383 | 0.676 | 0.574–0.733 |
| ERR1252291 | 0.642 | 0.572–0.736 |
| ERR1305579 | 0.666 | 0.590–0.665 |
| ERR1349880 | 0.707 | 0.594–0.766 |
| ERR1391648 (Duke-NUS, another pipeline) | 0.906 | 0.883–0.924 |

Against their own runs the single-run profiles score 0.598–0.644 (HiSeq
2000) and 0.624–0.638 (HiSeq X); see `docs/SCIENTIFIC_VALIDATION.md`.

## illumina_gcbias.sh (#36)

```sh
scripts/acceptance/illumina_gcbias.sh hg38.primary.fa
```

Measures the library GC bias of the runs of `RUNS` (the profiles' three
runs and the three never-fitted ones; the first 200,000 pairs of each,
streamed from ENA). The method (`illumina_stats.py gc`):
- a fragment is the reference between the outer ends of a proper pair
  (MAPQ ≥ 30), and its GC is the share of G+C to a whole percent;
- each profile's reads are generated from the reference without the bias
  (`gc_bias none`), at the profile's insert sizes, then aligned and
  measured the same way;
- the ratio of the two distributions is the bias, since mappability and the
  filter act on both alike.

`fit_gc.py` smooths the log ratio (local-linear, bandwidth chosen by
leave-one-out cross-validation) and writes
`internal/genomics/illumina/profile_gc.go`, then:
- **Closed loop:** reads generated with each fit, measured the same way
  (`generated-PROFILE`).
- **Held-out runs:** each never-fitted run generated at its own read length
  and insert sizes, without the bias and with the `HELDOUT_PROFILES` fits
  (`matched-RUN-*`). Fragment GC spreads more in short fragments, so only
  these compare a bias with a run it was not fitted to.
- **Shipping:** `profile_gc.go` is written again with the `SHIP` profiles
  only.
- **Classifiers:** `run_e2e_tests` on each shipped single-run profile
  against its run, compared with `illumina_heldout.sh`'s committed results.
- **Reads:** read 1's GC and CpG observed/expected for each run and each
  profile's `nobias` and `generated` sets.

Results are in `calibrate/illumina/results/gcbias/`:
- `gc_fit.tsv`: every fit, and whether it is shipped;
- `gc_compare.tsv`: each set's mean and SD of fragment GC, and its total
  variation distance to every run;
- `gc_spread.tsv` and `gc_heldout.tsv`;
- `classifier_own_run.tsv` and `classifiers/`;
- `read_cpg.tsv`;
- `runs.tsv` (ENA metadata, md5 of the reads) and `run.tsv`;
- per set, `fragment_gc.tsv` and `gc_summary.tsv`.

Each `TestCalibration_GC*` test checks that the profiles agree with these
tables. A run takes about 25 minutes on 14 cores once the reads are
downloaded (ENA streamed each file in 2 to 10 minutes), and the minimap2
index needs 9 GB.

| Set | Distance to its run(s), no bias | With the bias |
|---|---|---|
| novaseq6000-drr394916 (DRR394916, PCR-free) | 0.012 | 0.010 |
| novaseq6000-drr276626 (DRR276626) | 0.035 | 0.009 |
| novaseq6000-err15600747 (ERR15600747, SureSelect QXT) | 0.049 | 0.010 |
| novaseq6000-pooled fit (three runs; not shipped) | 0.030 | 0.008 |

| Never-fitted run (own inserts) | No bias | Pooled fit |
|---|---|---|
| DRR260182 (TruSeq Nano, 293 ± 61) | 0.016 | 0.027 |
| SRR30646135 (429 ± 94) | 0.015 | 0.019 |
| ERR12737258 (317 ± 61) | 0.027 | 0.016 |

Two samples of one distribution, at these sizes, are about 0.009 apart;
real runs are 0.019 to 0.077 apart.

The bias leaves CpG where it was: CpG observed/expected is 0.258 to 0.270
in the runs' reads and 0.243 to 0.254 in generated reads, with or without
the bias.

## illumina_readthrough.sh (#36)

```sh
scripts/acceptance/illumina_readthrough.sh hg38.primary.fa
```

Measures the short-insert pairs and failed reads 2 of the runs of `RUNS`
(the profiles' three runs and the three never-fitted ones; the first
200,000 pairs of each, streamed from ENA). No alignment is needed
(`illumina_stats.py readthrough`):
- each run's read-through start is the most common 12-mer after the
  overlap of pairs whose mates overlap by 30 bases or more, extended to the
  consensus of 16;
- a pair is short when both mates continue with that start after the same
  F bases, and read 1's first F bases are read 2's last F reverse
  complemented; inserts up to the read length − 6 are detected;
- a read 2 that is not short and is 80 % or more G has failed.

`fit_readthrough.py fit` fits each profile of `PROFILES` to its run and
writes `internal/genomics/illumina/profile_readthrough.go`. Then:
- **Closed loop:** reads generated from the reference with each profile,
  with both features off (`nobias-PROFILE`) and on (`generated-PROFILE`),
  measured the same way (`fit_readthrough.py compare`).
- **Classifiers:** `run_e2e_tests` on each profile against its run,
  compared with `illumina_heldout.sh`'s committed results.

Results are in `calibrate/illumina/results/readthrough/`:
- `readthrough_fit.tsv`: each fit (share, bandwidth, start, noise classes,
  read-2 failures), and whether it is shipped;
- `readthrough_compare.tsv`: each set's share of short pairs (Wilson 95 %
  interval), mean short insert, distance of its short inserts to the run's,
  read-through calls by quality and agreement, reads ending in 20 or more
  G and failed reads 2;
- `classifier_own_run.tsv` and `classifiers/`;
- `runs.tsv` (ENA metadata, md5 of the reads) and `run.tsv`;
- per set, `readthrough_summary.tsv` and the inserts, call, read and
  failure tables.

`TestCalibration_ReadThroughIsTheFit` and
`TestCalibration_ReadThroughClosedLoop` check the profiles against these
tables. A run takes about 45 minutes on 14 cores once the reads are
downloaded.

| Profile (run) | Short pairs, run / generated | Failed reads 2, run / generated | Reads 2 ending in 20 G, run / generated / without |
|---|---|---|---|
| novaseq6000-drr394916 (DRR394916) | 0.29 % / 0.29 % | 0.26 % / 0.25 % | 0.23 % / 0.16 % / 0 |
| novaseq6000-drr276626 (DRR276626) | 0.17 % / 0.17 % | 0.13 % / 0.13 % | 0.12 % / 0.08 % / 0 |
| novaseq6000-err15600747 (ERR15600747, SureSelect QXT) | 2.06 % / 2.06 % | 0.28 % / 0.28 % | 0.41 % / 0.23 % / 0 |

The never-fitted runs have 0.11–0.61 % short pairs and 0.005–0.38 %
failed reads 2 (`sets/RUN/readthrough_summary.tsv`).

## transcriptome_bambu.sh (#13)

Simulates ONT cDNA reads with `phantom-science transcriptome` from a genome
and annotation. It runs the standard long-read pipeline on them: Pychopper,
then `minimap2 -ax splice -uf -k14`, then Bambu. It then scores Bambu
against the simulation's truth (`counts.tsv`, `novel_isoforms.tsv`).

- Tools: `pychopper` >= 2.7, `minimap2` >= 2.22, `samtools` >= 1.10,
  `Rscript` with Bioconductor `bambu` >= 3.0. It also needs `go` to build
  phantom-science, unless `PHANTOM` points at a binary.
- Environment (defaults): `READS` (200000), `SEED` (1), `NOVEL_RATE` (0.2),
  `TIER` (sup), `KIT` (PCS114), `THREADS` (8), `NDR` (1), `MIN_NOVEL_READS`
  (5), `MIN_GENE_FRACTION` (0.05), `PHANTOM`.
- Output: `OUTDIR/acceptance.tsv` and stdout. It reports the Pearson
  correlation of log1p(true reads) against log1p(Bambu counts) and the
  Spearman correlation, both over annotated transcripts. It also reports
  novel-isoform precision and recall, scored on injected exon-skip isoforms.
  Alternative-3'-end isoforms keep their parent's intron chain, so they are
  counted but not scored.
- Detectable isoforms: recall is scored over injected exon-skip isoforms
  with at least `MIN_NOVEL_READS` reads and at least `MIN_GENE_FRACTION` of
  their gene's reads, because Bambu drops novel candidates below 5% of their
  gene's reads (`min.readFractionByGene`). `novel_recall_any_fraction` also
  reports recall over every isoform with enough reads. `NOVEL_RATE` 0.2
  gives injected isoforms a share Bambu can find; at 0.05 almost none reach
  5% of their gene.
- `NDR` 1 turns off Bambu's novel-discovery-rate filter, which is tuned for
  real data where most candidates are false. Here the injected isoforms are
  the only true novel transcripts, so precision still counts false
  discoveries. `NDR=` (empty) uses Bambu's default: on the run below that
  gave precision 0.90 and recall 0.135.
- Measured on 2026-10-18 (GRCh38 chr22 from UCSC, GENCODE v49 chr22, 11,615
  transcripts, defaults above; Pychopper 2.7.10 found primers in 99.86% of
  reads): count Pearson 0.872, Spearman 0.832; Bambu 3.8.3 reported 335
  novel multi-exon isoforms, precision 0.90 (302 are injected exon skips);
  recall 0.55 over 319 detectable isoforms, 0.23 over the 763 with at least
  5 reads. Of the 265 new junctions of the detectable isoforms, 228 have at
  least 5 aligned reads, so the misses are Bambu's read-class filters, not
  missing evidence.
- Pass criteria: the script exits 0 once the pipeline completes. There is
  no hard threshold; compare with the figures above.

```sh
awk '$1=="chr22"' gencode.v46.primary_assembly.annotation.gtf > chr22.gtf
scripts/acceptance/transcriptome_bambu.sh chr22.fa chr22.gtf bambu_out
```

## pycoqc.sh (#16)

Runs PycoQC on a `sequencing_summary.txt` written by `generate` for an ONT
run. The report must count every read of the summary.

- Tools: `pycoQC` (`pip install pycoQC`) and `python3`. Without arguments it
  also needs the phantom-science binary (`PHANTOM_BIN`, default
  `phantom-science` on PATH) and an ONT config (`PHANTOM_ONT_CONFIG`, default
  `configs/sequencers/ont_promethion24.yaml`). It then generates a 20 Mb run
  with `--seed 16 --workers 4` in a temporary directory.
- Arguments: `[summary-or-output-dir] [report-dir]`. Given a directory, it
  uses the first `sequencing_summary*.txt` under it.
- Pass: PycoQC exits 0, writes a JSON report, and its
  `All Reads.basecall.reads_number` equals the summary's row count. The HTML
  report is kept in `report-dir`.

```sh
PHANTOM_BIN=./phantom-science scripts/acceptance/pycoqc.sh
scripts/acceptance/pycoqc.sh reads/ qc_report/
```

## Tool versions

These combinations worked on macOS arm64 (2026-10-18). Newer library
versions broke each tool:

- PycoQC 2.5.2 needs `pandas==1.5.3`, `numpy<2`, `plotly<6` and
  `setuptools<81` (Python 3.11). With pandas 2 it fails with "sort array is
  read-only".
- Pychopper 2.7.10 needs `pandas<3`; its plotting step fails on pandas 3.
- Bambu 3.8.3 needs xgboost < 2 (xgboost 3 fails with "Got numeric 'y'").
  Bioconda has no osx-arm64 Bambu, so install it from Bioconductor into a
  conda env with R 4.4 and `compilers`, after building xgboost 1.7.11.1 from
  the CRAN archive.
- Dorado 2.1.2 (`dorado-2.1.2-osx-arm64.zip` from ONT's CDN), blue-crab
  0.6.0, squigulator 0.5.0 (built from source), minimap2 2.31.

## End to end: reads -> signal -> basecalling identity

```sh
# 1. ONT reads with MinKNOW headers (UUID read IDs, runid, ch, start_time ...).
./phantom-science generate --config configs/sequencers/ont_promethion24.yaml \
    --platform ont --total-bases 5M --seed 1 --output reads

# 2. A pore model (not shipped; ONT licence applies).
model=$(scripts/fetch-pore-model.sh dna_r10.4.1_e8.2_400bps)

# 3. Raw signal: BLOW5 (zlib + svb-zd), truth.fa and phantom-manifest.json.
#    Read IDs and run metadata are carried over from the FASTQ headers.
./phantom-science signal --input reads/*.fastq* --out sig --pore-model "$model" \
    --seed 1 --reads-per-file 100000

# 4. Validate the files, then basecall and score.
scripts/acceptance/slow5_validate.sh sig/
scripts/acceptance/dorado_identity.sh --blow5 sig/*_0.blow5 --truth sig/truth.fa --device metal \
    --squigulator
```

`truth.fa` holds, for each BLOW5 read ID, the sequence the signal was made
from. By default that is the read as written in the FASTQ, including the
simulated basecaller errors. If you have the error-free sequences, pass them
with `signal --truth true.fa` (keyed by read ID). The signal is then made
from the true molecule, and the identity measures Dorado alone. Non-UUID
read IDs are mapped to version-5 UUIDs; the original ID is kept in `truth.fa`
as `source=<id>`.

## illumina_channels.sh (#36)

```sh
scripts/acceptance/illumina_channels.sh hg38.primary.fa
```

Measures, read by read, how the Q11 and Q25 calls of the runs of `RUNS`
(the profiles' three runs and the three never-fitted ones; the first
200,000 pairs of each, streamed from ENA) fall on A, C, G and T. On the
NovaSeq's two-colour chemistry A shows in both dye channels, C in one, T
in the other and G in neither, and a cluster that shows one channel weakly
has its low calls on the bases that need it. `illumina_stats.py channel`
writes, per set:
- `channel.tsv`: by mate, read class (assigned with the profile's
  classes), read GC bin and lower bin, the moments of each read's log
  ratios of low calls at C, T and G to A over what its base counts give,
  and each base's low calls and bases;
- `channel_pairs.tsv`: the same moments for pairs, with the products of
  the two mates' ratios;
- `channel_summary.tsv`: by mate and stratum of low calls, the mean
  chi-square of a read's low calls over its bases, and the variance of
  their share on C and G over its binomial value;
- `channel_transitions.tsv`: how often each lower bin repeats at the next
  cycle.

Reads generated without the effect (`illumina.channels none`,
`nobias-PROFILE`) have only the counting and context spread, so the run's
excess over them is the effect. `fit_channel.py fit` fits each profile
(`illumina.ChannelEffect`: per class a covariance of the read's two
channel values, their slopes in the read's GC and per-bin offsets; per bin
a scale; the mates' correlation; and the stickiness refitted with them),
and writes `internal/genomics/illumina/profile_channel.go`. Then:
- **Refine** (`REFINE` rounds, default 3): reads generated with the fit
  (`generated-PROFILE`) are measured, and `fit_channel.py refine` corrects
  each parameter by the gap to the run.
- **Closed loop:** `fit_channel.py compare` writes `channel_compare.tsv`
  (mean chi-square, variance ratio, mates' correlation, by mate and
  stratum) and `channel_rates.tsv` (each base's low-call rate, repeats of
  each lower bin).
- **Classifiers:** `run_e2e_tests` without and with the effect for each
  profile against its run(s), and `novaseq6000-pooled` against the
  never-fitted runs (`classifier_channels.tsv`, `classifiers/`).

`TestCalibration_ChannelIsTheFit` and `TestCalibration_ChannelClosedLoop`
check the profiles against these tables. A run takes about 30 minutes on
14 cores once the reads are downloaded.

| Pooled runs, reads with 5–79 low calls | Run | Without | With |
|---|---|---|---|
| Mean chi-square over the bases | 4.9–6.2 | 2.2–3.3 | 4.7–6.7 |
| Variance of the C+G share / binomial | 1.7–3.1 | 0.7–0.9 | 1.6–3.5 |
| Mates' correlation | 0.146 | 0.003 | 0.133 |
| Read 2 G low-call rate | 0.109 | 0.103 | 0.110 |

| Pair classifier | Without | With |
|---|---|---|
| novaseq6000-drr394916 on DRR394916 | 0.564 | 0.542 |
| novaseq6000-drr276626 on DRR276626 | 0.536 | 0.524 |
| novaseq6000-err15600747 on ERR15600747 | 0.572 | 0.552 |
| novaseq6000-pooled on DRR260182 (never fitted) | 0.597 | 0.583 |
| novaseq6000-pooled on SRR30646135 (never fitted) | 0.651 | 0.645 |
| novaseq6000-pooled on ERR12737258 (never fitted) | 0.612 | 0.597 |
| novaseq6000-pooled on its three runs | 0.601–0.692 | 0.595–0.687 |

## illumina_homopolymer.sh (#36)

```sh
scripts/acceptance/illumina_homopolymer.sh hg38.primary.fa
```

Measures how the low calls of the runs of `RUNS` (the profiles' three runs
and the three never-fitted ones; the first 200,000 pairs of each, streamed
from ENA) rise around runs of A or T. A cycle near a run is compared with
the same cycle of reads without a run of 8 or more; the difference, by run
length, offset from the run and lower bin, is the addition.
`illumina_stats.py homopolymer` writes, per set:
- `homopolymer.tsv`: the cycles and their lower-bin calls by mate, run
  length, region (before, inside, after) and offset, and those expected
  from the reads without a run at the same cycles;
- `homopolymer_runs.tsv`, `homopolymer_reads.tsv`: the runs by base and
  length, and the reads by their longest run;
- `homopolymer_cycles.tsv`, `homopolymer_same.tsv`,
  `homopolymer_lowcounts.tsv`: per cycle fractions, how often each lower
  bin repeats at the next cycle, and the reads by their low calls;
- `homopolymer_dispersion.tsv`: the spread between reads of the low calls
  after a run, which gives the variance of each read's strength;
- `homopolymer_free.tsv`, `homopolymer_pairs.tsv`: the reads without a
  run, and the mates' correlation of below-Q30 and below-Q20 calls over
  all pairs and over pairs without a run;
- for a set a profile is fitted to, `homopolymer_free_classes.tsv` and
  `homopolymer_free_summary.tsv`: the read classes of the reads without a
  run (Poisson-mixture EM from the profile's classes), the class weights of
  reads with one (fitted to their cycles more than 20 before the run), and
  the mates' joint class weights of the pairs without a run.

Reads generated without the effect (`illumina.homopolymer none`,
`nobias-PROFILE`) give the run rates and what the model does without it.
`fit_homopolymer.py fit` fits each profile (`illumina.HomopolymerEffect`:
the additions, the strengths, the stickiness, the classes of reads with
and without a run; and `PairParams.HomopolymerJoint`, the mates' joint
weights by which mates have a run) and writes
`internal/genomics/illumina/profile_homopolymer.go`. Then:
- **Refine** (`REFINE` rounds, default 3): reads generated with the fit
  (`generated-PROFILE`) are measured, and `fit_homopolymer.py refine`
  corrects the additions, strengths and stickiness by the gap to the run.
- **Closed loop:** `fit_homopolymer.py compare` writes
  `homopolymer_compare.tsv` (the additions of the runs, of reads generated
  with and without the effect, and of the never-fitted runs) and
  `homopolymer_reads_compare.tsv` (mean Q, per-cycle fractions, repeats,
  low calls per read, strength variances and the mates' coupling).
- **Classifiers:** `run_e2e_tests` without and with the effect for each
  profile against its run(s), and `novaseq6000-pooled` against the
  never-fitted runs (`classifier_homopolymer.tsv`, `classifiers/`).

`TestCalibration_HomopolymerIsTheFit`, `TestCalibration_HomopolymerClosedLoop`
and `TestCalibration_HomopolymerReads` check the profiles against these
tables. A run takes about 40 minutes on 14 cores once the reads are
downloaded.

| Pooled runs, Q11 added 11–20 cycles after the run | Run | Without | With |
|---|---|---|---|
| Read 1, run of 20 or more | 0.410 | −0.005 | 0.414 |
| Read 2, run of 20 or more | 0.459 | −0.010 | 0.458 |
| Read 1, run of 12 or 13 | 0.080 | 0.000 | 0.067 |
| Read 2, run of 12 or 13 | 0.114 | −0.004 | 0.112 |
| Never-fitted runs, mean distance of all additions | | 0.080–0.083 | 0.007–0.011 |

| Pooled runs | Run | Without | With |
|---|---|---|---|
| Mean Q, read 1 / read 2 | 35.361 / 34.995 | 35.355 / 35.002 | 35.348 / 34.987 |
| Mates' correlation (below Q30), all pairs | 0.559 | 0.566 | 0.552 |
| Mates' correlation (below Q30), pairs without a run | 0.641 | 0.566 | 0.645 |

| Pair classifier | Without | With |
|---|---|---|
| novaseq6000-drr394916 on DRR394916 | 0.542 | 0.543 |
| novaseq6000-drr276626 on DRR276626 | 0.524 | 0.528 |
| novaseq6000-err15600747 on ERR15600747 | 0.552 | 0.551 |
| novaseq6000-pooled on DRR260182 (never fitted) | 0.583 | 0.587 |
| novaseq6000-pooled on SRR30646135 (never fitted) | 0.645 | 0.643 |
| novaseq6000-pooled on ERR12737258 (never fitted) | 0.597 | 0.599 |
| novaseq6000-pooled on its three runs | 0.595–0.687 | 0.595–0.685 |

Every classifier changes by −0.0055 to +0.0044, within its noise. Read 2's
cycles 81 or more after a run of 8 or 9 get about twice the run's loss;
runs of C or G are left out (see `docs/SCIENTIFIC_VALIDATION.md`).

## illumina_gcquality.sh (#36)

```sh
MMI=reference.mmi scripts/acceptance/illumina_gcquality.sh hg38.primary.fa
```

Needs minimap2 (`MMI`: its `-x sr` index of the reference, built if
missing). Measures how the low calls of the reads of `RUNS` (the profiles'
three runs and the three never-fitted ones; the first 200,000 pairs of
each, streamed from ENA) depend on each read's true GC: the pairs are
aligned, and each read of a proper pair (both mates MAPQ 30 or more,
insert at least the read length) takes its true bases from the reference
over its span of the fragment, so that the G calls of failing reads and
the adapter of short inserts do not raise its GC. `illumina_stats.py
gcquality` writes, per set:
- `gcquality_bins.tsv`: by mate, run status (a run of A or T of 8 or more
  in the true bases) and GC bin, the reads, their mean calls below the top
  value and of each lower bin, and the share with 10 or more below the
  top;
- `gcquality_share.tsv`: every read without a run in its called bases, by
  mate and the GC bin of its called bases (unaligned ones too): the GC
  distribution the class weights are raked over;
- `gcquality_lowcounts.tsv`, `gcquality_summary.tsv`: every read by its
  calls below the top value, and the pairs, the pairs used, each mate's
  mean quality and the mates' correlation of calls below Q30.

The statistic is the curve of the run-free reads' mean calls below the top
value by GC bin, relative to GC 0.40 to 0.45: aligned real reads are
better than generated ones at every GC (their poor artefacts do not
align), so only the curve's shape is compared. Reads generated without the
effect (`illumina.gc_quality none`, `nobias-PROFILE`) give the model's
curve without it. `fit_gcquality.py fit` fits each profile
(`illumina.GCQuality`: per GC bin, the homopolymer effect's run-free class
weights tilted toward the poorer classes and raked to them over the reads'
GC) and writes `internal/genomics/illumina/profile_gcquality.go`. Then:
- **Refine** (`REFINE` rounds, default 3): reads generated with the fit
  (`generated-PROFILE`) are measured, and `fit_gcquality.py refine`
  corrects each bin's tilt by the gap to the run's curve, with the secant
  of the last two measurements.
- **Closed loop:** `fit_gcquality.py compare` writes
  `gcquality_compare.tsv` (the curves of the runs, of reads generated with
  and without the effect, and of the never-fitted runs) and
  `gcquality_reads_compare.tsv` (mean Q, low calls per read and the mates'
  coupling).
- **Classifiers:** `run_e2e_tests` without and with the effect for each
  profile against its run(s), and `novaseq6000-pooled` against the
  never-fitted runs (`classifier_gcquality.tsv`, `classifiers/`).

`TestCalibration_GCQualityIsTheFit`, `TestCalibration_GCQualityClosedLoop`
and `TestCalibration_GCQualityReads` check the profiles against these
tables. A run takes about 25 minutes on 14 cores once the reads are
downloaded and the index is built.

| Run-free reads, low calls relative to GC 0.40–0.45 | GC 0.15–0.20 | GC 0.70–0.75 | GC 0.75 or more |
|---|---|---|---|
| DRR394916, read 1 / read 2 | 1.15 / 1.12 | 1.51 / 1.24 | 2.28 / 1.59 |
| DRR276626 | 1.16 / 1.20 | 1.65 / 1.57 | 2.52 / 2.04 |
| ERR15600747 | 1.18 / 1.14 | 1.05 / 1.02 | 1.29 / 1.08 |
| Generated with `novaseq6000-pooled`, without the effect | 1.08 / 0.93 | 0.91 / 0.93 | 0.87 / 0.87 |
| Generated with `novaseq6000-pooled` | 1.18 / 1.17 | 1.40 / 1.27 | 2.05 / 1.66 |
| DRR260182 (never fitted) | 1.16 / 1.18 | 1.10 / 1.10 | 1.43 / 1.09 |
| SRR30646135 (never fitted) | 1.05 / 0.93 | 1.38 / 1.18 | 1.83 / 1.29 |
| ERR12737258 (never fitted) | 0.96 / 0.96 | 1.47 / 1.23 | 1.94 / 1.50 |

| Mean distance of the curve, read 1 / read 2 | Without | With |
|---|---|---|
| novaseq6000-pooled from its runs' mean | 0.180 / 0.137 | 0.006 / 0.015 |
| novaseq6000-drr394916 from DRR394916 | 0.226 / 0.114 | 0.004 / 0.013 |
| novaseq6000-drr276626 from DRR276626 | 0.290 / 0.256 | 0.010 / 0.031 |
| novaseq6000-err15600747 from ERR15600747 | 0.073 / 0.047 | 0.009 / 0.006 |
| novaseq6000-pooled from DRR260182 (never fitted) | 0.098 / 0.076 | 0.119 / 0.090 |
| novaseq6000-pooled from SRR30646135 (never fitted) | 0.150 / 0.110 | 0.047 / 0.095 |
| novaseq6000-pooled from ERR12737258 (never fitted) | 0.185 / 0.109 | 0.055 / 0.053 |

| Pair classifier | Without | With |
|---|---|---|
| novaseq6000-drr394916 on DRR394916 | 0.543 | 0.544 |
| novaseq6000-drr276626 on DRR276626 | 0.528 | 0.529 |
| novaseq6000-err15600747 on ERR15600747 | 0.551 | 0.551 |
| novaseq6000-pooled on DRR260182 (never fitted) | 0.587 | 0.585 |
| novaseq6000-pooled on SRR30646135 (never fitted) | 0.643 | 0.642 |
| novaseq6000-pooled on ERR12737258 (never fitted) | 0.599 | 0.598 |
| novaseq6000-pooled on its three runs | 0.595–0.685 | 0.596–0.685 |

Every classifier changes by −0.0022 to +0.0032, within its noise; mean Q
moves by 0.015 or less and the mates' correlation by 0.005 or less. The
pooled curve is the mean of its runs', so DRR260182, whose GC-rich reads
are poorer by less, is 0.02 further from it with the effect (see
`docs/SCIENTIFIC_VALIDATION.md`).

## illumina_sources.sh (#36)

```sh
MMI=reference.mmi scripts/acceptance/illumina_sources.sh hg38.primary.fa chm13v2.0.fa
```

Needs minimap2 and T2T-CHM13v2.0 (uncompressed; its chrM is the
mitochondrial genome reads are matched against). The first 200,000 pairs
of each of the six runs, and 200,000 pairs generated with
`novaseq6000-pooled` from each reference, are aligned to GRCh38 and
measured by `illumina_stats.py sources`: per set,
- `sources_reads.tsv`: by mate, the reads, the satellite reads (a quarter
  or more of the 5-mers HSat2/HSat3 units, (GAATG)n and its rotations on
  either strand), the telomeric ones (four TTAGGG in a row) and the
  mitochondrial ones (3 or more of the read's 25-mers, every 10th, in
  chrM);
- `sources_chroms.tsv`: the reads aligned to each contig at MAPQ 30 or
  more;
- `sources_kmers.tsv`: the 4-mers of the reads that are not satellite.

`fit_sources.py compare` writes `sources_compare.tsv` (the shares, chrX's
and chrY's depth relative to the autosomes over reads generated from
GRCh38, which sample every contig by its length so that mappability
cancels, and each set's 4-mer distance from each generated set's) and
`sources_kmers.tsv` (each 4-mer's frequency in the runs and in each
generated set). `run_e2e_tests` of `novaseq6000-pooled` from each
reference against each run gives `classifier_sources.tsv`.
`TestCalibration_Sources` checks the statements below against these
tables. A run takes about 25 minutes once the reads are downloaded and the
index is built.

| Set | Satellite reads, read 1 | Mitochondrial | chrX depth | chrY depth |
|---|---|---|---|---|
| DRR276626 | 1.11 % | 0.30 % | 0.49 | 0.75 |
| DRR394916 | 1.45 % | 0.12 % | 0.50 | 0.56 |
| ERR15600747 | 0.91 % | 0.10 % | 0.49 | 0.55 |
| DRR260182 | 1.56 % | 0.17 % | 0.63 | 0.08 |
| SRR30646135 | 1.03 % | 0.35 % | 1.19 | 0.06 |
| ERR12737258 | 1.51 % | 0.02 % | 0.48 | 0.53 |
| Generated from GRCh38 primary | 0.05 % | 0.001 % | 1 | 1 |
| Generated from CHM13 | 2.45 % | 0.0015 % | 1.01 | 1.09 |

The 4-mers of the runs' other reads are 0.010 (read 1) and 0.014 (read 2)
from those of reads from GRCh38, and 0.011 and 0.014 from CHM13's.
Every classifier moves by −0.0052 to +0.0054 between the references,
within its noise: the reference does not separate generated reads from
real ones, and neither gives a real sample's composition (satellite copy
number, mitochondria, one X with a Y; see `docs/SCIENTIFIC_VALIDATION.md`).

## illumina_names.sh (#46)

```sh
scripts/acceptance/illumina_names.sh
```

Needs curl, gzip and python3; no alignment. The first 200,000 reads of
read 1 of each of six NovaSeq 6000 runs are streamed from ENA and their
names measured by `illumina_stats.py names` (per run: `names_summary.tsv`,
the identity and the shares of reads on the lattice, repeated and in
order; `names_tiles.tsv`, reads per tile; `names_x.tsv` and `names_y.tsv`,
the distinct positions). DRR394916's FASTQ has lost its names and is
listed in `skipped.tsv`. `fit_names.py fit` writes the union of the
positions as `internal/genomics/illumina/profile_names.go` and the runs'
table `names_runs.tsv`. `TestCalibration_NamesLattice` checks the lattice
and the defaults' forms against these tables.

| Run | Identity | Tiles | Reads per tile (tiles before the last) |
|---|---|---|---|
| DRR276626 | A00718:197:HGT2NDSXY, lane 1 | 1101–1102 | 152,440 |
| ERR15600747 | A00949:183:H222YDRX2, lane 2 (SP) | 2101–2106 | 38,596–39,346 |
| DRR260182 | A00468:28:HCC33DSXX, lane 3 | 1101 | more than 200,000 |
| SRR30646135 | A00433:815:HM22JDSX7, lane 2 | 1101 | more than 200,000 |
| ERR12737258 | A00709:92:HGT7YDSXY, lane 1 | 1101 | more than 200,000 |

Every read of every run is on the lattice (3,539 x from 1009 to 32994 in
steps of 9 or 10, 2,304 y from 1000 to 37059 in steps of 15 or 16), with
an odd sum of its x and y indices, and no name repeats. The runs together
cover every lattice position. Within a tile the reads of three runs are
in (tile, row, x) order throughout, ERR15600747's 85 % and
ERR12737258's 92 %; generated reads are in that order throughout.

## illumina_composition.sh (#48)

```sh
MMI=reference.mmi scripts/acceptance/illumina_composition.sh hg38.primary.fa chm13.chrM.fa
```

Needs minimap2, GRCh38's primary chromosomes (as for `illumina_sources.sh`;
no chrM, so that reads of the built-in rCRS are the mitochondrial ones), and
the chrM `illumina_sources.sh` matched the runs' reads against (T2T-CHM13's,
GenBank CP068254.1). `fit_composition.py fit` takes the default profile's
runs' mitochondrial share from `results/sources/sources_compare.tsv` and
writes the copy number in `composition_fit.tsv`. 200,000 pairs are then
generated with `novaseq6000-pooled` (seed 1, 151 cycles, as
`illumina_sources.sh`'s generated-grch38) with `--sex none`, `female` and
`male`, aligned to GRCh38 and measured by `illumina_stats.py sources`;
`fit_composition.py compare` writes `composition_compare.tsv` (the runs'
values beside them). `TestCalibration_Composition` checks the statements
below against the tables. A run takes about 15 minutes once the index is
built.

| Set | chrX | chrY | Mitochondrial reads, read 1 |
|---|---|---|---|
| generated, female | 1.008 | 0 | 0.162 % |
| generated, male | 0.502 | 0.475 | 0.175 % |
| DRR276626, DRR394916, ERR15600747 (the profile's runs) | 0.489–0.501 | 0.552–0.751 | 0.099–0.301 % |
| ERR12737258 | 0.481 | 0.531 | 0.019 % |
| SRR30646135, DRR260182 (no Y) | 1.186, 0.631 | 0.064, 0.082 | 0.347 %, 0.166 % |

The fit: the three runs' mean share 0.169 %, less 0.0005 % from the
nuclear genome, at a male's GRCh38 nuclear A/C/G/T (5,693,970,154) and
the rCRS's 16,568, is 580.6 copies per cell. Depths are relative to the
autosomes, over the `--sex none` set's. The male runs' chrY is 0.06–0.08
above the generated male's (0.28 in DRR276626), as much as the runs
without a Y have: not copy number. The `--sex none` set has the reads of
`illumina_sources.sh`'s generated-grch38 (the same read-source counts); 44
of its 400,000 reads align to another contig, because minimap2 breaks
ties between equal hits by read name and #46 changed the names. Its FASTQ
is byte-identical to the v0.18.0 binary's. `illumina_sources.sh` now
passes `--sex none`, so that its generated sets stay by length.
