# Phantom Science

[![CI](https://github.com/scttfrdmn/phantom-science/actions/workflows/ci.yml/badge.svg)](https://github.com/scttfrdmn/phantom-science/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)

Phantom Science generates synthetic sequencing data for testing bioinformatics
pipelines: Illumina-style and Oxford Nanopore FASTQ, ONT cDNA reads with
isoform ground truth, and raw nanopore signal in BLOW5. Output is reproducible
from a seed. Runs from `generate` can be fingerprinted for the customer and
dataset they were made for, without changing the data: the seed is derived
from a secret key, and `verify` attributes a file by regenerating the run.

The project is pre-1.0. Interfaces and output formats can change between minor
versions; see [CHANGELOG.md](CHANGELOG.md). Features marked "since 0.8.0" are
on `main` but not in a tagged release yet.

## What it does and does not do

- **Reads come from a reference genome, or are synthetic.** With
  `--reference genome.fa` (since 0.10.0) every read or fragment is sampled
  from the FASTA on both strands, so reads align back to it. Without it,
  bases are uniform random, or drawn from an HMM trained with `train`, and
  reads do not align to any genome. Paired-end mates are the two ends of one
  fragment, with insert sizes lognormal 455 ± 100 by default, or the run's
  own when `illumina.profile` is named, unless `illumina.insert_size` is
  set.
- **Illumina-style output** (since 0.10.0) has Illumina headers and file
  names, and a quality and error model fitted to real NovaSeq 6000 runs
  (200,000 read pairs each, aligned to GRCh38;
  `scripts/acceptance/illumina_calibrate.sh`). The default profile is
  `novaseq6000-pooled` (since 0.15.0), fitted to three runs together; see
  the profile table below. HiSeq X Ten and HiSeq 2000 profiles (since
  0.19.0) have a quality model of their own, described after the table.
  - qualities in the four values NovaSeq 6000 writes (Q2, Q11, Q25, Q37),
    from per-read quality classes and per-cycle fractions; generated reads
    match their runs' per-cycle fractions and mean quality (default: R1
    35.35 and R2 34.98 against 35.36 and 34.99 in the pooled reads);
  - qualities that depend on the read's bases (since 0.12.0): each read
    class's low-bin probabilities follow the 4-base context, as in the real
    run (for example, Q25 is 2.5 times as likely after TT as after CA);
  - per-read channel strengths (since 0.17.0): on the two-colour chemistry
    A shows in both dye channels, C in one, T in the other and G in
    neither, and each read's low calls lean to the bases of the channel its
    cluster shows weakly, the two mates alike. Fitted to each profile's
    run(s): a read's low calls are as uneven over its bases as in the run
    (mean chi-square 4.7–6.7 against the pooled runs' 4.9–6.2, and 2.2–3.3
    without), the mates' lean correlates 0.133 (run 0.146), and read 2's G
    calls are as poor as the run's. The pair classifier against a
    profile's own run falls by 0.012–0.022, and `novaseq6000-pooled`'s
    against the never-fitted runs by 0.006–0.015
    (`scripts/acceptance/illumina_channels.sh`). This changes default
    output; `illumina.channels: none` (`--illumina-channels none`) turns it
    off (it costs about 5 % more CPU);
  - lower quality after runs of A or T (unreleased): in the pooled runs
    P(Q11) is 0.41 (read 1) and 0.46 (read 2) higher 11–20 cycles after a
    run of 20 or more than at the same cycles of reads without one, and
    0.08 and 0.11 higher after one of 12 or 13; it stays high to the read's
    end, and reads differ a lot in how much they lose. Reads with a run are
    also poorer as a whole, so their quality classes are fitted apart from
    those of reads without one. Fitted to each profile's run(s); generated
    reads add 0.41 and 0.46 (0.07 and 0.11), and those of the three
    never-fitted runs are 0.007–0.011 from it on average over run length,
    distance and bin, against 0.08 without the effect. Mean quality stays
    within 0.03 of the runs' and the mates' coupling, over pairs without a
    run, within 0.016 (0.08 lower without); the classifiers change by no
    more than their noise (−0.005 to +0.004)
    (`scripts/acceptance/illumina_homopolymer.sh`). This changes default
    output; `illumina.homopolymer: none` (`--illumina-homopolymer none`)
    turns it off (it costs about 12 % more CPU). Runs of C or G are left
    out;
  - poorer GC-rich and GC-poor reads (unreleased): by their true GC, real
    reads without a run of GC 0.75 or more have 2.3 and 2.5 times as many
    calls below the top value as those of GC 0.40 to 0.45 in read 1 of
    DRR394916 and DRR276626 (1.3 in ERR15600747), and those of 0.15 to
    0.20 1.12–1.2 times, where the model without the effect gave GC-rich
    reads slightly fewer. Each GC bin weights the read classes toward the
    poorer ones, fitted to each profile's run(s); generated reads follow
    the run's curve by GC to 0.004–0.031 on average (0.05–0.29 without),
    and `novaseq6000-pooled` is closer to two of the three never-fitted
    runs (0.047–0.055 against 0.15–0.18 in read 1) and 0.02 further from
    the third (DRR260182), with mean quality, the mates' coupling and the
    classifiers unchanged (`scripts/acceptance/illumina_gcquality.sh`).
    This changes default output; `illumina.gc_quality: none`
    (`--illumina-gc-quality none`) turns it off (it costs about 7 % more
    CPU);
  - substitutions at the measured, cycle-dependent rates of each bin (for
    DRR276626: Q37 3.2e-4; Q25 0.07–0.25%; Q11 2.9–8.3%) with the measured substitution
    spectrum (C→A and G→T dominate); Q2 bases are `N`.

  The two reads of a pair share a quality class, as real mates do (default
  profile: mates' below-Q30 counts correlate 0.55, against 0.56 in its
  pooled reads and 0.37–0.62 in single runs). Real
  runs differ a lot from each other, so the model ships run profiles
  (`illumina.profile`, `generate --illumina-profile`), each fitted to one
  run's (or, pooled, three runs') qualities, mate coupling, errors and
  insert sizes:

  | Profile | Run | Library | Mean Q R1/R2 | ≥Q30 R1/R2 | Insert |
  |---|---|---|---|---|---|
  | `novaseq6000-pooled` (default) | DRR394916 + DRR276626 + ERR15600747 (200,000 pairs each) | the three libraries | 35.4 / 35.0 | 90.7 / 89.0% | 465 ± 140 (455 ± 100 when the profile is not named) |
  | `novaseq6000-drr394916` (default in 0.13.0–0.14.0) | DRR394916 | TruSeq PCR-free | 35.3 / 34.6 | 90.3 / 86.9% | 560 ± 115 |
  | `novaseq6000-drr276626` (default before 0.13.0) | DRR276626 | not recorded | 36.2 / 36.1 | 95.4 / 94.7% | 455 ± 100 |
  | `novaseq6000-err15600747` | ERR15600747 | SureSelect QXT | 34.6 / 34.3 | 86.5 / 85.5% | 390 ± 150 |
  | `hiseqx-pooled` | ERR1289419 + ERR1407995 + ERR1344066 (HGDP, 200,000 pairs each) | HiSeq X PCR-free | 39.9 / 36.6 | 95.2 / 84.7% | 430 ± 85 |
  | `hiseqx-err1289419` | ERR1289419 | HiSeq X PCR-free | 40.0 / 36.8 | 95.5 / 85.5% | 415 ± 85 |
  | `hiseqx-err1407995` | ERR1407995 | HiSeq X PCR-free | 39.9 / 36.6 | 95.2 / 84.6% | 430 ± 85 |
  | `hiseqx-err1344066` | ERR1344066 | HiSeq X PCR-free | 39.8 / 36.4 | 94.9 / 83.9% | 445 ± 85 |
  | `hiseq2000-pooled` | ERR194147 + ERR194159 + ERR194160 (Platinum Genomes, 200,000 pairs each) | not recorded | 36.7 / 36.2 | 93.6 / 91.2% | 310 ± 70 |
  | `hiseq2000-err194147` | ERR194147 | not recorded | 36.6 / 36.0 | 93.2 / 90.9% | 320 ± 70 |
  | `hiseq2000-err194159` | ERR194159 | not recorded | 36.6 / 36.1 | 93.4 / 91.0% | 315 ± 65 |
  | `hiseq2000-err194160` | ERR194160 | not recorded | 37.0 / 36.4 | 94.3 / 91.7% | 300 ± 65 |

  A single-run profile reproduces its run (pair classifier 0.55–0.58
  against it), not other runs: against three held-out runs the closest
  single-run profile scores 0.64–0.66, within the 0.58–0.76 spread of real
  runs against those runs (`scripts/acceptance/illumina_heldout.sh`). The
  pooled default is the closest to the held-out runs: pair classifier
  median 0.615, against 0.648 for drr394916, and below the real-run median
  0.675. Each single-run profile comes from one tile of one run. Indel
  errors (since 0.15.0) are modelled at each profile's measured rates
  (pooled runs: insertions 4.6e-6 and deletions 7.5e-6 per base, 95 %
  3.8–5.5e-6 and 6.5–8.7e-6), mostly as slips in long homopolymers and tandem
  repeats (`scripts/acceptance/illumina_indels.sh`); reads keep their length.
  `illumina.errors: substitutions` (`--illumina-errors substitutions`)
  leaves them out (byte-identical to the output before indel errors).
  Library GC bias (since 0.17.0): with `--reference` and a single-run
  profile named, paired-end fragments are kept by their GC as that run's
  library kept them. DRR276626's library kept fragments of 60–66 % GC 1.4
  times as often as fragments of 30 %; ERR15600747's (SureSelect QXT) kept
  those of 54–57 % 1.4 times as often as 30 % and 1.7 times as often as
  20 %; the PCR-free DRR394916 is flat (±3 %) from 26 to 65 %. Reads then match
  their run's fragment GC to the sampling floor: total variation distance
  0.009–0.010, from 0.012–0.049 without the bias
  (`scripts/acceptance/illumina_gcbias.sh`). The sequence classifier
  against the run falls by 0.007–0.009 for DRR276626 and ERR15600747, and
  by at most 0.002 for DRR394916. `novaseq6000-pooled` has no GC bias: at
  the never-fitted runs' own insert sizes, its pooled fit brought one of
  three closer and two further. Like the insert size, the bias belongs to
  the library, so it is off when no profile is named, and
  `illumina.gc_bias: none` (`--illumina-gc-bias none`) turns it off for a
  named one. A fragment the bias does not keep is redrawn at the same
  insert size; this costs up to 7 % more CPU (DRR394916). Adapter
  read-through and read-2 failures (since 0.17.0): with a single-run
  profile named, 0.17 % (DRR276626) to 2.1 % (ERR15600747) of pairs have
  an insert shorter than the read, and each mate reads on through the
  adapter, index and flow-cell primer into poly-G, with that run's
  read-through sequence and calls; 0.13–0.28 % of pairs have a read 2 that
  failed, mostly G. Generated reads have their run's share of both (within
  sampling error, `scripts/acceptance/illumina_readthrough.sh`) and its
  read-through qualities by mate (within 0.01), and 54–69 % of its reads 2
  ending in 20 or more G (none without). The pair classifier against the
  run falls by 0.006–0.016. Other poly-G tails, adapter dimers and read 1
  of a failed read 2 are not modelled. The short inserts are part of the
  profile's insert sizes, so a set `insert_size` turns the read-through
  off; `illumina.read_through: none` and `illumina.read2_failures: none`
  (`--illumina-read-through`, `--illumina-read2-failures`) turn them off
  for a named profile, and `novaseq6000-pooled` has neither (its runs'
  adapters differ). It is
  not validated beyond 151 cycles
  or for other instruments (MiSeq writes unbinned qualities; NovaSeq X uses other
  values). The model takes any run's binned values (since 0.17.0).
  The HiSeq X Ten and HiSeq 2000 profiles (since 0.19.0; #39, #43;
  `--illumina-profile hiseqx-pooled`, `hiseq2000-pooled` or a single run's)
  have a latent quality model instead of read classes: each read has a
  level and a slope, coupled between the mates, and a latent quality that
  wanders along the read (an AR(1) process with noise, shifted by the 4-base
  context and the read's GC), cut at each cycle's thresholds into the run's
  values (HiSeq X Ten's eight, Q0/7/11/22/27/32/37/42, 2×151; HiSeq 2000's
  unbinned Q2 and Q5–Q41, 2×101, with its per-cycle caps on the top value);
  values repeat as often as in the run, the poorest reads never reach the
  top value, and failed reads end in no-calls.
  HiSeq X Ten: a single-run profile scores 0.62–0.64 against its run (pair
  classifier; 0.18.0's binned profiles scored 0.86–0.89), and
  `hiseqx-pooled` 0.64–0.71 against four never-fitted HGDP runs, within the
  other runs' scores against each (at the top for ERR1305579), and 0.906
  against a Duke-NUS run, within the 0.883–0.924 of every other run against
  it; for a run like HGDP's, the single-run profile nearest in mean quality
  is closer still (0.63–0.66). Real HiSeq X reads 2 have more, shorter runs
  of calls below Q20 than generated ones.
  HiSeq 2000: a single-run profile scores 0.60–0.64 against its run, and
  `hiseq2000-pooled` 0.633–0.677 against three never-fitted Platinum runs,
  where the other Platinum runs score 0.584–0.672 against them (within
  their spread for two, 0.005 above it for ERR194146); against a run of
  another pipeline (SGDP ERR1019034, whose software marks the ends of
  12–17 % of reads with Q2) it scores 0.852, outside its real runs'
  0.803–0.824: that mark comes from the centre's software, not the
  instrument, and is not modelled (#54). Generated HiSeq 2000 reads vary
  more along a read than real ones (read-2 SD of quality 4.1–4.2 against
  3.8–3.9).
  These profiles have errors and indel errors at their runs' rates but none
  of the NovaSeq profiles' further effects (homopolymer, GC quality,
  channels, library GC bias, read-through); their reads are named as
  NovaSeq 6000 names them and are `read_length` long: set 101 for the HiSeq
  2000 runs' length (longer reads take the last cycle's thresholds, not
  validated; #53)
  (`docs/SCIENTIFIC_VALIDATION.md`). `illumina.quality_model: linear`
  restores the old ramp (`base_quality` minus `quality_decay` per base, no
  errors). The `sequencer_model`, `flow_cell_type` and `q30_percentage` config
  fields do not change the output.
- **ONT output** (since 0.8.0) has read-length distributions, a per-tier
  basecaller error and quality model, MinKNOW-style headers and a
  `sequencing_summary.txt`.
- **PacBio, MGI and Element** templates in `configs/sequencers/` fail to load
  with an explicit error. Only ONT v2 templates are supported.
- **No claim of statistical indistinguishability from real data is made.** The
  repository has a real-vs-synthetic classifier, but no real reads are bundled
  and no measurement against real data has been published. See
  [docs/SCIENTIFIC_VALIDATION.md](docs/SCIENTIFIC_VALIDATION.md).

## Install

Requires Go 1.25 or later. `go.mod` pins the go1.26.11 toolchain, which the
`go` command downloads automatically. Reading quality-score fingerprints
from files made by 0.9.0 and earlier also needs a C toolchain and Rust
(`cargo`) to build the [stegano](https://github.com/scttfrdmn/stegano)
library; everything else, including fingerprinting, builds in pure Go.

```bash
git clone https://github.com/scttfrdmn/phantom-science.git
cd phantom-science
make stegano   # builds the stegano library pinned in go.mod into .stegano/
make build     # writes bin/phantom-science, linked against .stegano/
```

Outside `make`, set the linker flags yourself:

```bash
L="$PWD/.stegano/target/release"
CGO_LDFLAGS="-L$L -Wl,-rpath,$L" go build -o phantom-science .
```

A pure-Go build needs no C or Rust toolchain. It fingerprints and verifies
runs; it only lacks extraction of legacy (0.9.0 and earlier) quality-score
fingerprints:

```bash
CGO_ENABLED=0 go build -o phantom-science .
```

`CGO_ENABLED=0 go install github.com/scttfrdmn/phantom-science@latest` installs
the latest tagged release, which does not have the features marked "since
0.8.0". Prebuilt binaries are not published. A container image is described in
[deploy/production/README.md](deploy/production/README.md).

The examples below run from the repository root and call the binary
`phantom-science`; put `bin/` on your `PATH` or adjust the path.

## Quick start

### Illumina-style FASTQ

A sequencer config sets the sample, read length, batch size and output
directory. `configs/sequencer/` has examples in JSON and v1.0 YAML.

```bash
cat > run.json <<'EOF'
{
  "sample_name": "Sample_001",
  "lane": 1,
  "output_dir": "./illumina_out",
  "read_length": 150,
  "reads_per_batch": 1000,
  "total_batches": 2,
  "paired_end": true,
  "base_quality": 30,
  "quality_decay": 0.1
}
EOF
phantom-science generate --config run.json --seed 1
phantom-science validate illumina_out/*.fastq
```

This writes `Sample_001_S1_L001_R1_001.fastq`, `..._R2_001.fastq` and so on
(one R1/R2 pair per batch), plus `phantom-manifest.json`. `validate` runs nine
format, quality and composition checks and exits non-zero if any file fails.

### Oxford Nanopore FASTQ, then raw signal

```bash
# Reads with MinKNOW-style headers, gzipped, plus sequencing_summary.txt.
phantom-science generate --config configs/sequencers/ont_promethion24.yaml \
    --platform ont --total-bases 5M --seed 1 --output reads

# Raw signal needs an ONT k-mer pore model, which is downloaded, not shipped.
model=$(scripts/fetch-pore-model.sh dna_r10.4.1_e8.2_400bps)
phantom-science signal --input reads/*.fastq.gz --out sig \
    --pore-model "$model" --seed 1
```

`sig/` then holds `<flowcell>_<runid>_0.blow5`, `truth.fa` (the sequence each
signal was made from) and `phantom-manifest.json`. To check the files with
slow5tools, Dorado and other external tools, see
[scripts/acceptance/README.md](scripts/acceptance/README.md).

## Commands

Run `phantom-science <command> --help` for every flag.

| Command | What it does |
|---|---|
| `generate` | Writes FASTQ files from a sequencer config, or streams FASTQ to stdout with `--stdout` |
| `validate FILE...` | Runs the validation checks on FASTQ files (plain or `.gz`) |
| `verify FILE...` | Attributes files to a fingerprinted run by regenerating it (`--manifest`, or `--config` with candidates); without those flags, extracts legacy quality-score fingerprints (needs the stegano library) |
| `train` | Trains an HMM from VCF REF/ALT alleles and writes a `.hmm.json` model |
| `scenario` | Writes FASTQ with a planted pathogenic variant and a ground-truth manifest |
| `transcriptome` | Since 0.8.0. Writes ONT cDNA reads from transcripts, with expression and isoform truth |
| `signal` | Since 0.8.0. Synthesizes raw nanopore signal (BLOW5) from FASTQ or FASTA reads |
| `bench` | Since 0.8.0. Reports reads/s, bases/s and MB/s of `generate` for several worker counts |
| `tui` | Interactive terminal UI for Illumina-style runs (see [TUI](#tui)) |

The older form `phantom-science --config FILE --command generate` still
works; prefer the subcommands.

### generate

- **Reproducibility:** `--seed N` (or `seed:` in the config) makes output
  byte-identical across runs. Without it a seed is drawn and printed to
  stderr.
- **How much to write:** `--total-reads`, or `--total-bases 140G` (K/M/G/T
  suffixes). `--flow-cells N` writes N independent runs, each in its own
  subdirectory. Without these, `reads_per_batch × total_batches` applies.
- **Parallelism:** `--workers N` writes files in parallel. Output is
  byte-identical for any worker count.
- **Output:** `--output DIR` overrides `output_dir`. `--compress gzip` writes
  `.fastq.gz`. `--output s3://bucket/prefix/` uploads each finished file to S3
  using the default AWS credential chain. The S3 path is tested only against a
  fake uploader, not against real AWS.
- **Read names (since 0.18.0):** reads are named as a NovaSeq 6000 names
  them, `@<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y> <mate>:N:0:1`,
  so read groups and optical-duplicate marking see a run. `instrument_id`,
  `flowcell_id` and `run_id` are used as given; a `run_id` that is a run
  folder name (`240101_A00123_0042_BH5TNVDRXY`) gives the run number and,
  when they are unset, the instrument and flow cell. Otherwise they are
  derived from the seed (instrument `A0nnnn`, run 1–999, flow cell
  `H????D?X?`). `lane` defaults to 1 (files `..._L001_...`).
  `flow_cell_type` (SP, S1, S2 or S4, the default) sets the tiles. Every
  read (pair) has a well of its own on the measured NovaSeq 6000 well
  lattice, in tile, row and x order, tiles filled at a density set by the
  run's size (39,000 reads a tile or more; a 30× genome spreads over an S4
  lane). Names are the same in streamed, file and regenerated output, and
  carry no read positions (see Reference genome).
- **Manifest:** every run writes `phantom-manifest.json` with the seed, the
  sanitized config, and the size and sha256 of every output. It never contains
  key material or local paths: the files a run reads (reference FASTA, VCF,
  HMM model, read-length histogram) are recorded by base name, size and
  sha256 (`reference`, `variants`, `hmm_model`, `read_length_histogram`), not
  by path.
- **Reference genome:** `--reference genome.fa [--region chr:start-end]`
  samples reads from an uncompressed FASTA (a samtools `.fai` is used when
  present; gzip is rejected). Only the region is loaded; the whole GRCh38
  primary assembly takes about 6.3 GB of resident memory (4.2 GB with
  `GOMEMLIMIT=4GiB`), so use `--region` for small runs. File output writes a
  `<name>.truth.tsv` per batch (read name, contig, 0-based start, strand,
  fragment length), listed in the manifest; with `--stdout`, `--truth FILE`
  writes it. Positioned `--variants` are
  applied in reference coordinates; a REF that does not match the reference is
  skipped with a warning, or is an error with `--strict-ref`. A reference
  cannot be combined with an HMM model. Measured on hg38
  chr22:20,000,000–21,000,000 (200,000 pairs, `minimap2 -ax sr`): 100% of reads
  mapped and properly paired, insert 348 ± 48, and per-quality mismatch rates
  equal to the model's. The manifest records the FASTA by name, size and
  sha256; `verify --reference genome.fa` regenerates such runs (also with
  `--region` and `--variants`) and refuses a FASTA whose sha256 differs.
  Which reference: against six real NovaSeq runs, satellite (HSat2/HSat3)
  reads are 0.05 % of reads from GRCh38's primary chromosomes, 2.4 % from
  T2T-CHM13v2.0 and 0.86–1.56 % in the runs. The classifiers do not move
  between the two references (#36; see
  [docs/SCIENTIFIC_VALIDATION.md](docs/SCIENTIFIC_VALIDATION.md)).
- **Sample composition (since 0.19.0):** reads sampled from a whole
  `--reference` that has a chrX are a sample's, not the FASTA's one copy
  of each contig (#48). `--sex female` (the default; `sample.sex`) has two
  copies of chrX and none of chrY, `--sex male` one of each, against two
  of every other contig. The sample has `--mito-copies` mitochondrial DNA
  copies per cell (`sample.mito_copies`; default 581, the mean of the
  default profile's runs, whose reads are 0.10–0.30 % mitochondrial), from
  the reference's chrM, or from the built-in rCRS (NC_012920.1, which is
  UCSC hg38's chrM) added as `chrM` to a reference without one. `--sex
  none` samples every contig by its length: the output of 0.18.0, byte
  for byte. With `--variants-sample` the sex is the VCF sample's when its
  genotypes outside the pseudoautosomal regions show it (haploid calls:
  male; 10 or more, and a fifth or more, heterozygous chrX calls:
  female); a set `--sex` they contradict is an error, and a male sample's
  genotypes on chrX and chrY outside the PARs are planted from haplotype
  1. A `--region` is one contig and is not changed, but a female sample
  has no chrY. Measured on GRCh38 against six NovaSeq runs
  (`scripts/acceptance/illumina_composition.sh`): generated chrX depth
  1.01 (female) and 0.50 (male) of the autosomes', against the male runs'
  0.48–0.50; chrY 0 and 0.48, against 0.53–0.56 (0.75 in one) in the male
  runs and 0.06–0.08 in the two runs without a Y: the runs' chrY has reads
  that a sample without one has too, which no copy number gives.
  Mitochondrial reads 0.16 % (female) and 0.18 % (male), the fit's
  0.17 %; the runs range from 0.02 % to 0.35 %. Satellite copy number is
  not modelled. Manifests record the sex and copies, and `verify` reads a
  manifest of 0.18.0 or earlier as `--sex none`.
- **HMM model:** `--hmm-model-path model.hmm.json`, or
  `--population CEU --model-dir models/` to load `models/CEU.hmm.json`. If a
  configured model is missing or cannot be loaded, `generate` fails before
  writing anything. Model files from before 0.10.0 must be retrained.
- **Variants:** `--variants calls.vcf[.gz]` (or `variants_path`) injects
  VCF variants with their allele frequency, in file output or with
  `--stdout` (file output since 0.14.0). Each read, or each pair's fragment,
  carries a variant's ALT with probability AF, drawn once, so both mates
  carry the same allele. Every ALT of a multi-allelic record is used with its
  own AF, and the ALTs at one position are one draw. A variant inside a
  longer REF (a SNV in a deletion) keeps its AF too and is never on the same
  fragment as the longer one (#41). `--variants-sample NAME` plants one
  sample's phased genotype instead (see Diploid individuals below). With
  `--reference`, variants are placed at their reference coordinates and a REF
  that does not match is skipped with a warning (an error with
  `--strict-ref`, before anything is written). Without a reference,
  `--region chr:start-end` (or `variants_region`) places reads around the
  variants; for paired-end output the region must be wider than a fragment.
  Such reads have a truth table too (`--truth FILE` with `--stdout`); before
  0.18.0 their names encoded the start.
  File output writes `<name>.variants.tsv` per batch with one line per allele
  drawn per read or pair (read name, read number, CHROM, POS, ID, REF, ALT,
  the allele drawn, and its forward-strand offset in the read or fragment),
  and the manifest records the VCF by name, size and sha256. `verify
  --variants calls.vcf` regenerates such runs. Measured on 60,000 pairs: every
  read equals the reference plus its recorded alleles, and ALT fractions are
  within 0.7σ of the VCF's AF. `--sample-id` adds `RG:Z:<id>` to each header
  (for `bwa mem -C`).
- **Whole-genome runs at a chosen depth:** set `--total-bases` to depth × the
  reference's ACGT length:

  | Reference | 30× | 35× | 40× | 45× |
  |---|---|---|---|---|
  | GRCh38 primary (2,937,639,113) | 88.1G | 102.8G | 117.5G | 132.2G |
  | T2T-CHM13v2.0 (3,117,292,070) | 93.5G | 109.1G | 124.7G | 140.3G |

  ```bash
  echo '{"sample_name":"wgs","lane":1,"read_length":151,"reads_per_batch":200000,"paired_end":true}' > wgs.json
  samtools faidx GRCh38.primary.fa
  GOMEMLIMIT=6GiB phantom-science generate --config wgs.json --reference GRCh38.primary.fa \
      --total-bases 88.1G --compress gzip --workers 8 --seed 1 --output wgs30x
  ```

  Measured with 8 workers on an M-series Mac writing to a USB disk (#39). The
  whole-genome figures are extrapolated from chr22:
  - **Time:** 3.02 Gbases took 37.8 s plain and 82.7 s gzipped, so GRCh38 at
    30× takes about 18 min plain or 40 min gzipped (45×: 28 / 60 min).
  - **Size:** each base writes 2.36 B of FASTQ (0.50 B gzipped) plus 0.21 B of
    `truth.tsv`. At 30× that is about 208 GB of FASTQ (44 GB gzipped) and 18 GB
    of `truth.tsv`.
  - **Batch size:** keep `reads_per_batch` at 200,000. CPU no longer depends
    on it (#44: 3.02 Gbases gzipped took 221 s of CPU at 200,000 and 210 s at
    5,000,000), but each batch is written by one worker, so larger batches
    leave workers idle (41 s against 156 s on the same run).

  **With `--variants`** the result is a population mixture, not an individual:
  each record is planted at its AF, drawn per fragment independently of the
  records it does not overlap.
  - **Prepare the panel:** `bcftools view -G -v snps,indels panel.vcf.gz |
    bcftools annotate -x '^INFO/AF' -Oz -o af.vcf.gz`. Without
    `-v snps,indels`, records with symbolic SV, breakend or `*` alleles are
    skipped with a warning (an error with `--strict-ref`; #40). Genotype
    columns are read but not kept (#42): the 3,202-sample chr22:20–23 Mb
    slice of the 1kGP panel loads in 1.0 s and 102 MB, against 3.8 s and
    2.0 GB before 0.17.0.
  - **Cost:** on chr22:20–23 Mb at 30× (89,100 records) the run took 11.3 s
    against 6.1 s without variants, about 520 B of memory per record. It wrote
    a 346 MB `variants.tsv`, larger than the FASTQ. A whole-genome panel would
    need about 45 GB of memory and about 340 GB of `variants.tsv` at 30×;
    `-i 'INFO/AF>=0.01'` keeps 22 % of records.
  - **Overlapping records (#41):** records at one position are one draw, and
    a record inside a longer REF is drawn after it, so both keep their AF.
    On the run above (89,100 records, 300,000 pairs) the ALTs planted were
    0.998, 0.993 and 1.001 of those expected for records sharing a position,
    records inside a longer REF and the rest; before 0.17.0 they were 0.42,
    0.88 and 0.999, and 760 records were never planted. Over the 7,339
    records with enough coverage to test, the per-record z-score has mean
    0.00 and SD 1.00. Draws that cannot give every record its AF, where the
    AFs of overlapping records sum to more than 1, are counted in a warning
    (50 here, from one position). The run takes about 12 % more CPU.

  **Diploid individuals** (#42): `--variants-sample NAME` (`variants_sample`)
  plants one sample's phased genotype instead of drawing variants at their
  AF. Each fragment comes from haplotype 1 or 2 with probability 1/2 and
  carries that haplotype's alleles, so depth is set per haploid genome as
  without a sample (GRCh38 at 30×: `--total-bases 88.1G`). Reads and
  `truth.tsv` stay in reference coordinates, and `variants.tsv` gains the
  genotype and the haplotype of each fragment.
  - **Prepare the VCF:** `bcftools view -s SAMPLE -c 1 panel.vcf.gz -Oz -o
    sample.vcf.gz` makes a much smaller file; the full panel also works.
  - **Measured** on HG00096, chr22:20–23 Mb at 30× from the 1kGP phased
    panel (5,349 ALTs: 3,384 on one haplotype, 1,965 on both): 65,370 of
    131,095 fragments with variants came from haplotype 2 (0.499), and every
    carried ALT was on each covering fragment of its haplotype, except
    where the panel puts two overlapping ALTs on one haplotype. HG00096 has
    five such pairs: one is not planted and the plantings lost are counted
    in a warning (91 here).
  - **Genotypes:** unphased heterozygous genotypes (`0/1`) are an error,
    phase sets (`PS`) are ignored (every `|` genotype is taken as phased
    along the chromosome, as in statistically phased panels), a missing
    allele (`.`) is planted as REF with a warning, and a haploid genotype
    is on both haplotypes.
  - **Sex chromosomes:** a male's X outside the PARs is haploid in the VCF
    and planted on both haplotypes, but it is still sampled at autosomal
    depth. Use `--region` to leave out X and Y, or generate them separately
    at half the depth.

### Nanopore options (since 0.8.0)

| Option | Flag | Values |
|---|---|---|
| Platform | `--platform` | `illumina` (default) or `ont`. ONT reads are single-end. |
| Read lengths | `--read-length-dist` | `fixed`, `lognormal` (`--read-length-n50` and `--read-length-median`, or `--read-length-mean` and `--read-length-sd`), `gamma` (`shape` and `scale` in the config, or mean and SD), `empirical` (a `length<TAB>count` histogram named by `read_length_distribution.empirical_path`) |
| Basecaller tier | `--basecaller-tier` | `sup`, `hac`, `fast`: substitutions, insertions, deletions and homopolymer deletions, with per-tier qualities |

With `--platform ont`, read IDs are UUID4s and headers carry `runid`, `read`,
`ch`, `start_time`, `flow_cell_id`, `protocol_group_id` and `sample_id` from a
per-channel timing model (2675 channels, 400 b/s by default). A
PycoQC-style `sequencing_summary.txt` is written next to the reads.
`configs/sequencers/ont_promethion24.yaml` is a PromethION template with an
optional `run:` section.

### transcriptome (since 0.8.0)

```bash
phantom-science transcriptome --transcripts transcripts.fa \
    --reads 100000 --out cdna --seed 1
phantom-science transcriptome --genome genome.fa --gtf genes.gtf \
    --reads 100000 --kit PCS114 --tier sup --novel-rate 0.05 --out cdna
```

Inputs are a transcript FASTA, a FASTA plus GTF, or a genome FASTA plus GTF
(minus-strand transcripts are reverse-complemented). Expression is a
Zipf/log-normal model, or a TPM, salmon `quant.sf` or Bambu counts table
(`--expression-profile`). Reads have PCS109/110/111/114 primers, 5′
truncation, a poly(A) tail, random strand, the basecaller error tiers and
MinKNOW headers. Truth files: `truth.tsv` (per read), `counts.tsv` (true TPM,
expected and realised reads) and `novel_isoforms.tsv` (injected exon-skip and
alternative-3′-end isoforms), plus `novel_isoforms.gtf` when the isoforms have
genomic coordinates.

### signal (since 0.8.0)

`signal` reimplements squigulator's algorithm in Go: k-mer pore-model levels,
gamma-distributed dwell, level and white noise, baseline drift, stalls and
skips, an adapter leader, poly-A/T plateaus and int16 digitisation. Profiles
are `dna_r10.4.1_e8.2_400bps_5khz` and `rna004_130bps_4khz`. Output is BLOW5
following the SLOW5 v0.2.0 spec, 4000 reads per file by default
(`--reads-per-file`), with zlib or zstd record compression and svb-zd signal
compression. Read IDs and run metadata from `generate --platform ont` headers
are kept. Output is reproducible per `--seed` and identical for any
`--workers`. `--truth` takes the error-free sequences, so the signal is made
from the true molecule rather than the basecalled read.

Pore models come from
[nanoporetech/kmer_models](https://github.com/nanoporetech/kmer_models) via
`scripts/fetch-pore-model.sh`. They are not part of this repository; review
ONT's licence before you use or share them.

### Acceptance against external tools

These checks need external software and are run by hand, not in CI. Details
are in [scripts/acceptance/README.md](scripts/acceptance/README.md).

| Feature | Script | Status |
|---|---|---|
| BLOW5 writer (#15) | `slow5_validate.sh` | Passed 132/132 checks with slow5tools 1.5.0 and blue-crab 0.6.0, including a pod5 round trip |
| Signal synthesis (#14) | `dorado_identity.sh` | Passed: Dorado SUP median identity 90.79%, within one point of squigulator (91.47%) on the same truth. Real R10.4.1 reads reach 98.52%; the gap is attributed in [docs/SCIENTIFIC_VALIDATION.md](docs/SCIENTIFIC_VALIDATION.md) §5.3 (composition, level table, k-mer level model). RNA004: 72.9% against 97.7% for real reads |
| Transcriptome (#13) | `transcriptome_bambu.sh` | Completed on GRCh38 chr22: Bambu count correlation 0.872 (Pearson, log1p), novel-isoform precision 0.90 and recall 0.55 over detectable isoforms |
| Sequencing summary (#16) | `pycoqc.sh` | Passed: PycoQC 2.5.2 counted all 537 reads |

## Fingerprinting

Fingerprints never alter the data ([docs/CHARTER.md](docs/CHARTER.md),
principle 2). With fingerprinting on, the run's seed is derived from a secret
key and the customer and dataset IDs:

```
seed = first 8 bytes of HMAC-SHA256(key, "phantom-science/fingerprint/v1" ‖ customer ‖ dataset ‖ salt)
```

Everything else (bases, qualities, lengths, inserts, errors) follows from
that seed, so the output is byte-identical to an unfingerprinted run with the
derived seed (`TestKeyedSeed_OutputEqualsUnfingerprintedRun`) and its
qualities stay on the real bins. Nothing is embedded in the files. Without
the key, nobody can produce data that matches another customer's seed, and
the fingerprint cannot be stripped without discarding the data. It needs no
stegano library or CGO.

1. Create a key once and keep it private:

   ```bash
   openssl rand -base64 32 > fingerprint.key && chmod 600 fingerprint.key
   ```

2. Enable fingerprinting in the sequencer config's top-level or
   `enterprise.fingerprinting` section, or in a phantom config passed with
   `-p` (which takes precedence), and set the customer and dataset:

   ```json
   "dataset_id": "STUDY_1",
   "enterprise": {
     "customer_id": "ACME",
     "fingerprinting": {"enable": true, "key_file": "fingerprint.key"}
   }
   ```

   `--dataset-id` (generate, scenario, signal, transcriptome) sets the dataset
   too. `--seed` is the salt; without
   it a salt is drawn and logged. The manifest records the scheme, customer,
   dataset and salt, never the key or the derived seed.

3. Verify a suspect file by regenerating candidate runs:

   ```bash
   phantom-science verify --key-file fingerprint.key \
       --manifest acme/phantom-manifest.json --manifest beta/phantom-manifest.json \
       suspect.fastq.gz
   ```

   Or name candidates without manifests: `--config run.json --customer C
   --dataset D --salt S`, or `--candidates file.tsv` (customer, dataset, salt
   per line) with `--config` or a `--manifest`.

   A run that read input files is regenerated with them: pass `--reference`,
   `--variants`, `--hmm-model` or `--read-length-histogram` (each
   repeatable). verify uses only a file whose size and sha256 match the
   manifest's record, and refuses without one. Manifests from 0.14.0 and
   earlier record these files by path; verify then uses the given file of the
   same name (or the only one given), else the recorded path, and warns that
   it cannot be checked.

   Runs of `scenario`, `signal` and `transcriptome` (since 0.16.0) are
   fingerprinted and verified the same way: every random value of the run
   comes from the keyed seed, and a fingerprinted run is byte-identical to the
   unfingerprinted run with that seed. A scenario writes
   `phantom-manifest.json` next to its ground truth; signal and transcriptome
   write one in `--out`. verify regenerates them with their input files:
   `--reference` for a scenario with a reference; `--signal-input`,
   `--pore-model` and `--signal-truth` for signal; `--transcripts`,
   `--genome`, `--gtf` and `--expression-profile` for transcriptome. Each file
   is chosen by sha256.

   **Verify a run with the release that generated it.** verify regenerates a
   run with its own models. A release that changes the reads a configuration
   produces changes them for earlier runs too, and their files then no longer
   match. That happened in 0.15.0 (default profile, indel errors) and again
   in 0.17.0 (GC bias of named profiles, `--variants` draws). The manifest
   records the release (`tool.version`) and, since 0.17.0, the build
   (`tool.build`: the release tag, or a pseudo-version of the commit for a
   build between releases). When either differs from the verifying binary,
   verify warns before regenerating, and a file that matches nothing names
   the release to use, for example `CGO_ENABLED=0 go install
   github.com/scttfrdmn/phantom-science@v0.16.0`. A match is valid whichever
   release finds it, so verify warns rather than refuses. Keep the release
   (or tag) each customer's data was generated with; a `--config` candidate
   records none, so it is regenerated unchecked.

How verification decides:

- **Matching:** suspect reads are matched to the regenerated run by sequence:
  whole reads on either strand, or containment of sampled 31-mers; a read is
  *whole* when every sampled k-mer is found. Reads that were trimmed,
  shuffled, renamed, reverse-complemented or had every quality rewritten
  still match. SLOW5/BLOW5 reads are matched by raw signal, not read IDs: the
  whole signal, or half of up to 32 sampled windows of 16 samples. A file is
  attributed to a candidate when at least three reads match and matches
  exceed ten times both a uniform-random chance bound and the decoy run (the
  first candidate regenerated with a random seed). With a decoy run, it is
  also attributed when its exact or whole matches exceed ten times the
  decoy's (and number at least 11), or when, read by read, the reads the
  candidate reproduces (exactly, or whole) and the decoy does not outnumber
  those the decoy reproduces and the candidate does not beyond chance (an
  exact McNemar test at a nominal false-attribution rate of 1e-15). An
  unrelated run reproduces as many of a file's reads as the decoy does, so
  the reads both reproduce by chance cancel, at any depth. Scenario,
  transcriptome and signal checks always run a decoy; generate checks do so
  with `--decoy`.
- **Measured:** 10,000 of 10,000 reads of each file of a 200,000-pair
  NovaSeq run matched the right customer (exact), and 0 of 10,000 matched the
  wrong one. After rewriting every quality to `F`, trimming 10 bases from each
  end, renaming and shuffling, 10,000 of 10,000 still matched by 31-mer
  containment. Regenerating one candidate's 400,000 reads took about 2.5 s on
  an M4 Pro. A 30x trio scenario: N of N reads of every member to the right
  customer, as written and after renaming, rewriting qualities to `F`,
  trimming 10 bases from each end and shuffling; 0 to the wrong one. 100,000
  cDNA reads: 10,000 of 10,000 checked (exact, or whole after trimming); 0
  exact and 0 whole for the wrong customer. 2,000 signal reads (78.9 M
  samples): 2,000 of 2,000, also after renaming, trimming and re-packing as
  SLOW5; 0 for the wrong one. Regenerating took about 0.3 s for the
  scenario, 17–34 s for the 100,000 cDNA reads and 0.4 s for the signal.
- **Limits:** `--max-reads` (default 10,000 suspect reads per file),
  `--max-files` (generate only) and `--max-regen-reads` bound the work. The
  chance bound assumes uniform-random sequence, so for `--reference` or HMM
  runs use `--decoy`. Reads sampled from a shared reference are reproduced
  exactly by other runs too, more of them the deeper the run and the
  smaller the region: a decoy run reproduced 18 % of the reads of a 30x
  scenario over 50 kb exactly, and 76 % at 300x (`generate --region` over
  5 kb at 60x and 300x: 18 % and 56 %; over 2 kb at 600x, 68 %). Such
  files are attributed by the reads only their own run reproduces, the
  reads with sequencing errors: at 10x to 600x, as written and trimmed by
  5 bases at each end, every file was attributed to its run, and none of
  186 to an unrelated run (#47). A transcriptome or reference run is
  attributed by exact or whole reads only, which needs at least 11 of them
  (or 50 that only its run reproduces). Signal matches only while its raw
  samples are unchanged: re-digitised, filtered or resampled signal does
  not match.
  Each candidate and decoy is a full regeneration (about a minute for
  100,000 cDNA reads). Scenario runs are verified with a build that has the
  `scenario` command (not `-tags release`).

The rules:

- **Key source:** `fingerprinting.key_file`, or the `PHANTOM_FINGERPRINT_KEY`
  environment variable when no file is set. Relative paths resolve against
  the working directory. A key is text of at least 16 bytes with no NUL
  bytes, and a key file must not be readable by other users (`chmod 600`).
- **Required:** a key, `enterprise.customer_id` and `dataset_id`; each
  missing one is an error before anything is written.
- **Layers:** an empty `steganography_layers`, or `keyed_seed`, turns on the
  keyed seed. `quality_scores` is rejected, because it edits qualities.
- **Read-ID labels:** `customer_fingerprint` and `dataset_fingerprint` add
  visible SAM-style comment fields `XC:Z:<customer>` and `XD:Z:<dataset>`
  (tab-separated, after the Illumina comment) to every read header. They are
  labels, not fingerprints, and are off unless set; the layer `read_ids`
  alone writes only the labels.
- **Legacy files:** `verify FILE` with no candidate flags extracts the
  quality-score fingerprints written by phantom-science 0.9.0 and earlier
  (with stegano; needs a build with the stegano library). Generation can no
  longer write them.

## Training an HMM

```bash
# Adaptive (default): streams the VCF in 100 KB chunks.
phantom-science train --vcf variants.vcf.gz --out models/YRI.hmm.json --population YRI

# k-mer model: holds all sequence in memory, k from 2 to 8.
phantom-science train --vcf chr1.vcf.gz --vcf chr2.vcf.gz \
    --out models/CEU.hmm.json --model-type kmer --kmer-size 8
```

Training reads only the REF and first ALT allele of each VCF record and
counts k-mer transitions in them. `--population` is a label stored in the
model file and used to find it with `--model-dir`. It does not change how the
model is trained. A model trained on very little data produces degenerate,
low-complexity sequence.

Separately, `internal/genomics/population` has a structured coalescent with
demographic presets for YRI, CEU, CHB and MXL (other 1000 Genomes codes map to
the closest preset). It is a library with tests; `generate` does not use it. See [docs/SCIENTIFIC_VALIDATION.md](docs/SCIENTIFIC_VALIDATION.md).

## Clinical scenarios

`scenario` writes reads around a pathogenic variant and a JSON manifest of
what was planted. The variant comes from HPO terms or is given explicitly:

```yaml
phenotype:
  hpo_terms: [HP:0001250, HP:0011972]   # resolves to SLC2A1 chr1:42929242 C>T
  # or: planted_variant: {chrom: chr1, pos: 42929242, ref: C, alt: T,
  #                      zygosity: heterozygous, acmg_class: pathogenic}
  # sex: male        # the proband's; default female (a trio's mother is
  #                  # female, its father male)
sequencer:
  platform: NovaSeq6000
  coverage: 30
  read_length: 150
output:
  proband_fastq: proband.fastq
  ground_truth: manifest.json
```

```bash
phantom-science scenario --spec glut1.yaml --population CEU --reference GRCh38.fa
```

The ground-truth manifest (`ground_truth`) records the planted variants, the
trio, the sequencing parameters and the reference by name, size and sha256.
It holds no local paths and no timestamps, so the same spec and seed write
the same file.

HPO resolution uses a built-in catalogue of three entries. Each was checked on
2026-10-19 against HPO (release 2026-09-01) and ClinVar, with GRCh38
coordinates in VCF form:

| HPO terms | Condition | Variant (GRCh38) | ClinVar | Consequence |
|---|---|---|---|---|
| HP:0001250 Seizure + HP:0011972 Hypoglycorrhachia | GLUT1 deficiency | SLC2A1 c.940G>A p.Gly314Ser, chr1:42929242 C>T | VCV000016113, Pathogenic | missense |
| HP:0004923 Hyperphenylalaninemia | PKU | PAH c.1222C>T p.Arg408Trp, chr12:102840493 G>A | VCV000000577, Pathogenic | missense |
| HP:0012236 Elevated sweat chloride | Cystic fibrosis | CFTR c.1521_1523del p.Phe508del, chr7:117559590 ATCT>A | VCV000007105, Pathogenic | in-frame deletion |

Unmatched terms are an error; set `planted_variant` instead. With
`--reference`, each planted REF allele is checked against that FASTA before
any reads are written. The manifest records the build, ClinVar ID and HGVS.

Reads cover a 50 kb window around the variant at the given coverage, and the
manifest records the variant, expected VAF, region and read count. With
`--reference`, reads are sampled from the reference over the window and the
variant is planted at its coordinate; without it, bases are synthetic.
Each member's FASTQ has a read-origin table beside it
(`<fastq>.truth.tsv`, as `generate`'s), listed in the manifest.
Scenario reads use the `generate` read model: binned Illumina qualities,
quality-matched errors (`illumina.errors: none` turns them off), and with
`sequencer.paired_end: true` read pairs written to `*_fastq` and
`*_fastq_r2`. Measured with hg38 (GLUT1 and a CF trio, 30×, 2×150): all reads
map and pair to the window, and the planted variant is seen at VAF 0.53
(GLUT1) and 0.43 (F508del, proband only). Trio generation
(`trio: {generate: true, de_novo: true}` with `mother_fastq` and
`father_fastq`) simulates the parents' haplotypes in Go with the structured
coalescent (`internal/genomics/population`), seeded from the scenario seed.
It needs no Python. Trio populations are YRI, CEU, CHB and MXL, plus the 1000
Genomes codes those presets model (GBR, TSI, EUR → CEU; JPT, CHS, EAS, ASN →
CHB; LWK, GWD, AFR → YRI; PUR, AMR → MXL); other codes are an error. The
region is one non-recombining locus, so crossovers come only from the genetic
map length of the region. With `--reference`, each member's haplotypes are the
reference window carrying the simulated sites (REF is the reference base;
ALT is the simulated derived base, or the ancestral base if the derived one
equals the reference), and every read comes from one phased haplotype.

## TUI

`phantom-science tui [--config FILE] [--phantom-config FILE]` opens a terminal
UI that runs a simulated sequencer run with the timing of NovaSeq 6000 S2,
NextSeq 2000 P3 or MiSeq v3, or of the model named in `--config`. Files are
written by the same engine as `generate` as the simulated run progresses, and
the run panel shows measured progress, files and bytes written. Errors appear
in the UI. Keys: Tab and Shift+Tab move between panels, Up and Down choose a
sequencer preset, Left and Right in the output panel choose the time speedup
(1×, 10×, 100× or 1000×), Enter on the actions panel starts or stops a run,
`q` or Ctrl+C quits.

The panels show the loaded configuration (platform, read length, paired-end,
reads per batch, batches, seed, compression, fingerprinting); settings and the
sample sheet are not editable in the TUI. Time compression exists only in the
TUI: `generate` writes as fast as it can, and `batch_interval` has no effect.

## Testing tools

- `CGO_ENABLED=0 go run ./cmd/run_e2e_tests -quick` generates reads with the
  engine for each modeled platform (Illumina NovaSeq, NextSeq, MiSeq and
  ONT; others are reported as not modeled) and prints measured read
  statistics and benchmarks. It calibrates classifiers on three feature sets
  (sequence 4-mers, per-read quality profile, combined) with a null (two
  generated draws, within 0.5 ± 4σ), a GC-skew control and a quality-model
  control. With `-real-fastq FILE` (or `PHANTOM_REAL_FASTQ`) it reports how
  well each feature set separates real reads from generated ones, with a
  real-versus-real null and the most separating features; `-reference
  FASTA [-region]` generates the compared reads from a genome. On NovaSeq
  6000 run DRR276626 with its own profile (`novaseq6000-drr276626`), against hg38:
  sequence 0.519, quality 0.524; against three held-out runs, quality
  0.62–0.76, about as far as those runs are from each other (chance
  0.5; see [docs/SCIENTIFIC_VALIDATION.md](docs/SCIENTIFIC_VALIDATION.md)).
  `-real-fastq2` adds read 2 and a `pair` feature set; `-real-fastq-b`
  compares two real runs, the realistic target. `-report` writes
  `e2e_results.json` and `e2e_summary.csv`.
- `CGO_ENABLED=0 go run ./cmd/run_workflow_tests` runs a minimal
  read-counting pipeline in Cromwell, Nextflow and Snakemake when they are
  installed and checks the reported count against the reads written. Missing
  engines are reported as skipped, and `-dry-run` lists the planned runs. `workflows/cromwell/`
  has a WDL workflow ([workflows/cromwell/README.md](workflows/cromwell/README.md)).
- `cmd/experiments/` holds three developer tools, not part of the CLI:
  `benchmark_memory` (k-mer counter memory and speed), `benchmark_reference`
  (reference-loader cache timings) and `sequence_validator` (FASTA GC,
  complexity and homopolymer checks).

## Documentation

- [docs/CHARTER.md](docs/CHARTER.md): the principles that decide design questions (data fidelity, fingerprints that never alter the data, measured claims)
- [docs/SCIENTIFIC_VALIDATION.md](docs/SCIENTIFIC_VALIDATION.md): the statistics, the HMM and the coalescent, and what is and is not validated
- [docs/development/DEVELOPMENT.md](docs/development/DEVELOPMENT.md): building, testing and contributing
- [docs/VERSIONING_AND_CI.md](docs/VERSIONING_AND_CI.md): versioning, changelog and CI
- [scripts/acceptance/README.md](scripts/acceptance/README.md): acceptance scripts for external nanopore tools
- [deploy/production/README.md](deploy/production/README.md): container image
- [configs/README.md](configs/README.md): configuration files

## License

Licensed under the [Apache License, Version 2.0](LICENSE). See [NOTICE](NOTICE).

Copyright 2025-2026 Scott Friedman
