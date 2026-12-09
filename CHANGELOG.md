# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- HiSeq X Ten and HiSeq 2000 run profiles (#39, #43), of a latent quality model: `hiseqx-pooled`, `hiseqx-err1289419`, `hiseqx-err1407995` and `hiseqx-err1344066`, fitted to HGDP runs (PRJEB6463, Wellcome Sanger Institute, 2×151, Q0/7/11/22/27/32/37/42), and `hiseq2000-pooled`, `hiseq2000-err194147`, `hiseq2000-err194159` and `hiseq2000-err194160`, fitted to Illumina Platinum Genomes runs (PRJEB3381, 2×101, unbinned Q2 and Q5–Q41). Read classes could not carry these runs (binned HiSeq X profiles scored 0.858–0.890 against their own runs in 0.18.0). A `LatentQuality` gives each read a level and a slope, coupled between the mates, and a latent quality at every cycle that wanders along the read (an AR(1) process with white noise, shifted by the 4-base context and the read's GC), cut at the cycle's thresholds into the run's values. One uniform per cycle decides a no-call, a repeat of the previous value (only to a cycle that writes it and the same top value, so that HiSeq 2000's caps of Q34 to cycle 3, Q37 to 8 and Q39 to 13 hold) or the cut. The poorest reads never write the top value (`TopCap`: 15–17 % of HiSeq 2000 reads 1), and failed reads end in no-calls, the mates together (`TailRate`, `TailStart`: up to 0.9 % of a run's reads 2). Errors and indel errors are at each run's measured rates; the NovaSeq profiles' further effects (homopolymer, GC quality, channels, library GC bias, read-through) are not modelled. The NovaSeq profiles and default output are byte-identical.
  - Method: `illumina_calibrate.sh MODEL=latent` and `fit_latent.py` (numpy). The scalars are fitted by indirect inference on the values' normal scores: Gauss-Newton steps, with backtracking, on the correlations along a read (lags 1–40), the SD and correlation of the reads' mean and slope, the residual's lags and the mates' correlations, measured on reads simulated with the run's bases; the level's quantile function, repeat probabilities, context and GC shifts, top cap, tails and per-cycle thresholds are fitted to the run's own tables. The largest error over the fitted statistics is 0.012–0.015 (HiSeq X) and 0.020–0.024 (HiSeq 2000); `latent_calibration_test.go` checks every profile against its run's tables in `results/profiles/`.
  - HiSeq 2000 runs are submitted as coordinate-sorted BAM and their ENA FASTQ start with chrM: `illumina_sample_sra.sh` takes pairs from windows spread over the run's paired NCBI SRA spots (`fastq-dump`), and `illumina_calibrate.sh`, `illumina_heldout.sh` and `illumina_indels.sh` take `SAMPLING=sra`. Indel errors where mates overlap (`results/indels-hiseq2000/`, 69,473 overlapping pairs): insertions 5.35e-6 (3.35–8.10e-6) and deletions 1.19e-5 (8.8e-6–1.58e-5) per base.
  - Held out (`illumina_heldout.sh`; pair classifier). HiSeq 2000 (`results/heldout-hiseq2000/`): each single-run profile scores 0.598–0.644 against its run; `hiseq2000-pooled` 0.633 and 0.643 against the never-fitted Platinum runs ERR194161 and ERR194158, within the other Platinum runs' scores against them (0.584–0.668 and 0.618–0.672), 0.677 against ERR194146, 0.005 above theirs (0.642–0.672), and 0.852 against SGDP's ERR1019034 (another centre, whose software writes Q2 over the end of 12–17 % of reads: CASAVA's read-segment quality control indicator, a pipeline's mark and not the instrument's, not modelled; #54), outside its real runs' 0.803–0.824. HiSeq X (`results/heldout-hiseqx/`, replacing 0.18.0's binned profiles' results): each single-run profile scores 0.624–0.638 against its run (binned: 0.858–0.890); `hiseqx-pooled` 0.642–0.707 against the never-fitted HGDP runs ERR1451383, ERR1252291, ERR1305579 and ERR1349880, within the other runs' scores against each (ERR1305579 at the top: 0.666 against 0.590–0.665), and 0.906 against Duke-NUS's ERR1391648 (another centre, which writes no-calls as Q2), within the 0.883–0.924 of the real runs. For a HGDP run the single-run profile nearest in mean quality is closer than the pooled one (0.627–0.662).
  - Limits: generated reads vary more along a read than real ones (HiSeq 2000 read-2 SD of quality 4.13–4.22 against 3.83–3.87, the largest difference in every classifier), and real HiSeq X reads 2 have more, shorter runs of calls below Q20 (3.9–4.4 per 100 bases against 3.5–4.0). Reads are named as NovaSeq 6000 names them and are `read_length` long (the HiSeq 2000 runs are 101 cycles; longer reads take the last cycle's thresholds; #53).

### Changed
- Reads sampled from a whole reference are a sample's (#48). Every contig was sampled by its length, so a generated sample had chrX and chrY at the autosomes' depth (two of each) and no mitochondrial DNA, where six NovaSeq runs have chrX at 0.48–0.50 of the autosomes' depth with a Y and 0.02–0.35 % mitochondrial reads. With `--reference` and no `--region`, and a chrX in the FASTA, each contig is now drawn by its A/C/G/T length times the sample's copies of it: `sample.sex` / `--sex` `female` (the default: two chrX, no chrY) or `male` (one of each), against two of every other contig, and `sample.mito_copies` / `--mito-copies` mitochondrial genomes per cell (default 581) from the reference's chrM, or from the built-in rCRS (NC_012920.1) added as chrM. Default output from such references changes; `--sex none` gives 0.18.0's, byte for byte. A FASTA without a chrX, a `--region` and runs without a reference are unchanged, but a female sample's region cannot be on chrY.
  - Method: `scripts/acceptance/illumina_composition.sh` and `fit_composition.py`. The copy number is fitted to the mean mitochondrial share of the default profile's three runs (0.169 %; all male) at GRCh38's male nuclear genome. 200,000 pairs generated from GRCh38 as each sex and aligned back: chrX 1.008 (female) and 0.502 (male) of the autosomes' depth, chrY 0 and 0.475, mitochondrial reads 0.162 % and 0.175 %. The male runs' chrY is 0.06–0.08 above the generated male's, as much as the two runs without a Y have (0.06, 0.08): reads that align to chrY whatever the sample, not copy number, and not modelled. Satellite copy number is not modelled either.
  - With `--variants-sample`, the sex is the VCF sample's when its genotypes outside the pseudoautosomal regions show it (haploid calls: male; heterozygous chrX calls, 10 or more and a fifth of its ALT calls there: female), a set sex they contradict is an error, and a male sample's genotypes on chrX and chrY outside the PARs are planted from haplotype 1, on every read of the one copy.
  - Scenarios take the proband's sex from `phenotype.sex` (default female; a trio's mother is female and its father male). A planted variant on chrY outside the PARs needs no female member, one on chrX outside them must be homozygous (hemizygous) in a male proband, and X-linked inheritance in a trio is an error rather than an autosomal simulation.
  - The manifest records the resolved sex and copy number; `verify` regenerates a manifest without them (0.18.0 and earlier) with `--sex none`. `illumina_sources.sh` passes `--sex none`, so its tables stay reproducible.

## [0.18.0] - 2026-12-06

### Added
- Where reads come from, measured (#36): `scripts/acceptance/illumina_sources.sh` (`illumina_stats.py sources`, `fit_sources.py`) compares six NovaSeq runs with reads generated from GRCh38's primary chromosomes and from T2T-CHM13v2.0, all aligned to GRCh38. Satellite (HSat2/HSat3) reads are 0.86–1.56 % of the runs', 0.05 % from GRCh38 and 2.4 % from CHM13; mitochondrial reads 0.02–0.35 % against 0.0015 % or less; chrX's depth relative to the autosomes is 0.48–0.50 in the four runs with a Y, where a generated sample has X and Y at the autosomes' depth. Every classifier moves by −0.0052 to +0.0054 between the two references, within its noise, so the choice of reference does not separate generated reads from real ones. The README says which reference to use; `TestCalibration_Sources` checks these statements against the tables.

### Changed
- Illumina read names give the run identity and a well per read (#46). Reads were named `@<sample>:<lane>:HXXXXXX:1:1101:<x>:<y>` with x and y counting reads, so every run shared one flow cell and every read one tile, and read groups and optical-duplicate marking saw neither. Reads are now named as a NovaSeq 6000 names them, `@<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>`. `instrument_id`, `flowcell_id` and `run_id` are used as given, and a `run_id` that is a run folder name (`YYMMDD_<instrument>_<run>_<flow cell>`) gives the run number and, when unset, the other two. Otherwise they are derived from the seed (through SHA-256, so that names do not reveal a keyed seed): instrument `A0nnnn`, run 1–999 and a flow cell `H????D?X?` of `flow_cell_type`'s letter, differing between a run's flow cells. Tiles are those of `flow_cell_type` (SP, S1, S2 or S4, the default; other types take S4's) as the NovaSeq 6000 system guide numbers them, and every read (pair) has a well of its own on the patterned flow cell's lattice, in tile, row and x order, at a density set by the run's size (39,000 reads a tile or more, at most the flow cell's rated output; reads past the lane's tiles continue on the next lane). Names add no draw: with them removed, output is byte-identical to before. This changes the bytes of all Illumina output, scenarios included.
  - Method: `scripts/acceptance/illumina_names.sh`, `illumina_stats.py names` and `fit_names.py`. The first 200,000 reads of five NovaSeq 6000 runs (DRR394916's FASTQ has lost its names) are on one lattice of 3,539 x positions from 1009 to 32994 and 2,304 y positions from 1000 to 37059, with odd index sums: 4,076,928 wells per tile, all covered by the runs. Generated names use it as measured (`profile_names.go`). ERR15600747's full tiles hold 38,596–39,346 reads (a 39th of an SP lane), which sets the fewest a tile.
  - `lane` 0 or unset is now lane 1, as Illumina numbers lanes, so default file names are `..._L001_...` instead of `..._L000_...`; a negative lane is an error.
  - Region mode (`--variants` with `--region`, no reference) encoded each read's start in x and y, which repeated names when reads shared a start. Its starts are now in a truth table, as with `--reference`: `<name>.truth.tsv` per batch, `generate --stdout --truth FILE`, `GenerateOpts.Truth` for library callers, and per member in a scenario (`<fastq>.truth.tsv`, in the manifest with role `truth`).
- Binned Illumina qualities fall after runs of A or T (#36): `illumina.homopolymer` (`--illumina-homopolymer profile|none`). After a run of 8 or more A or T, a read's cycles get more of the lower bins, by the run's length and the distance from it, and stay poorer to the read's end; reads differ in how much they lose, and reads with a run are poorer as a whole. This is on by default for every profile, so default output changes; `homopolymer: none` gives the model without it, byte-identical to before (the v0.17.0 parameter and output pins pass on it).
  - Method: `scripts/acceptance/illumina_homopolymer.sh`, `illumina_stats.py homopolymer` and `fit_homopolymer.py`. Each cycle near a run is compared with the same cycle of reads without one, by run length, offset and lower bin; the difference is added to the cycle's probabilities (`HomopolymerEffect.Add`), times a per-read gamma strength (`Strength`), with refitted stickiness (`Stick`), and the expected addition at human run rates is taken from the per-cycle fractions. Reads without a run take classes refitted to the runs' reads without one; reads with one take class weights fitted to their cycles more than 20 before the run (`RunWeight`). The mates' joint class weights are fitted to pairs without a run, and for pairs with one a mate with a run takes its own class with probability 0.16–0.32 (`PairParams.HomopolymerJoint`). Fitted by indirect inference against reads generated without the effect and refined in three generate-and-measure rounds.
  - Measured (pooled runs, 11–20 cycles after the run): P(Q11) is 0.41 (read 1) and 0.46 (read 2) higher after a run of 20 or more, and 0.08 and 0.11 after a run of 12 or 13; generated reads add 0.41 and 0.46, and 0.07 and 0.11 (−0.01 to 0.00 without the effect).
  - Closed loop: against the three never-fitted runs, `novaseq6000-pooled`'s additions are 0.007–0.011 from theirs on average over length, offset and bin, against 0.08 without the effect. Mean Q stays within 0.03 of the runs'. Over pairs without a run the mates correlate within 0.016 of the runs (pooled 0.645 against 0.641; 0.566 without the effect).
  - Classifiers: with the effect every classifier moves by −0.0055 to +0.0044, within its noise.
  - Costs and limits: read 2's cycles 81 or more after a run of 8 or 9 get about twice the run's loss. Runs of 30 or more are 3.7 times as common in real reads as in reads from GRCh38 (poor reads seem to make them), and runs of C or G are left out. Reads of other composition than human, such as uniform bases, have fewer runs and are better than the profile's. Generation takes about 12 % more CPU.
- GC-rich and GC-poor Illumina reads are poorer (#36): `illumina.gc_quality` (`--illumina-gc-quality profile|none`). A read without a run of A or T takes the read class weights of its GC bin, which put more GC-rich (0.65 or more) and GC-poor (below 0.20) reads in the poorer classes; reads of human GC keep the profile's class weights. This is on by default for every profile, so default output changes; `gc_quality: none` gives the model without it, byte-identical to before (the parameter pins pass on it, and `generate` writes the same reads). It weights the homopolymer effect's classes, so `homopolymer: none` turns it off too, and `gc_quality: profile` with `homopolymer: none` is an error.
  - Method: `scripts/acceptance/illumina_gcquality.sh`, `illumina_stats.py gcquality` and `fit_gcquality.py`. Each read's true GC is taken from GRCh38 over its span of a proper pair's fragment (minimap2), so that the G calls of failing reads and the adapter of short inserts do not raise it, and the mean calls below the top value of reads without a run are compared by GC bin, relative to GC 0.40–0.45 (aligned real reads are better than generated ones at every GC: their poor artefacts do not align). In each GC bin the class weights are tilted toward the poorer classes (`Weight[k]·exp(β·L[k])`) and raked so that reads of human GC average to the profile's weights; the mates' joint class weights are tilted by both mates' factors. β is fitted by indirect inference against reads generated without the effect and refined in three generate-and-measure rounds (with a secant step: generated reads respond 1.5–2.5 times as much as the tilt's own slope predicts).
  - Measured (reads without a run, relative to GC 0.40–0.45): GC 0.75 or more, read 1 2.28 (DRR394916), 2.52 (DRR276626) and 1.29 (ERR15600747), read 2 1.59, 2.04 and 1.08; the never-fitted runs 1.43–1.94 in read 1. GC 0.15–0.20: 1.12–1.20. Without the effect generated reads give 0.86–0.99 at GC 0.75 or more.
  - Closed loop: generated reads are on average 0.004–0.031 from their run's curve (0.05–0.29 without the effect). `novaseq6000-pooled` against the never-fitted runs: ERR12737258 0.055 and 0.053 (read 1, read 2; 0.185 and 0.109 without), SRR30646135 0.047 and 0.095 (0.150 and 0.110), DRR260182 0.119 and 0.090 (0.098 and 0.076). Mean Q stays within 0.04 of the runs' (0.015 of without), and the mates' correlation within 0.005 of without.
  - Classifiers: every classifier moves by −0.0022 to +0.0032, within its noise.
  - Costs and limits: DRR260182's GC-rich reads are poorer by less than the pooled runs', so the pooled effect takes it 0.02 further from its curve; two never-fitted runs' GC-poor reads are barely poorer, if at all (0.93–1.05). Reads with a run take their weights whatever their GC. Generation takes about 7 % more CPU.

### Fixed
- `verify` could not attribute reference runs at depth (#47): two runs of a configuration over a small region reproduce many of each other's reads exactly by chance, and a file was attributed by exact or whole matches only above ten times a decoy run's. The decoy's exact share was 18 % for a `scenario --reference` run at 30x over its 50 kb window, 46 % at 100x and 76 % at 300x, so no such file was attributed, even to the run that made every read of it (the issue estimated 3 % at 30x). Each match now records every read's outcome, and with a decoy run a file is also attributed by a paired test: the reads the candidate reproduces (exactly, or whole) and the decoy does not, against those the decoy reproduces and the candidate does not, by an exact McNemar test at a nominal false-attribution rate of 1e-15. An unrelated run is another run of the configuration with an unrelated seed, so the reads both reproduce by chance cancel. Measured on scenarios at 10x, 30x and 100x over 8 kb and 30x, 100x and 300x over 50 kb, and `generate --region` at 60x and 300x over 5 kb and 600x over 2 kb: every file was attributed to its run, as written and trimmed by 5 bases at each end, and none of 186 to an unrelated run (smallest p 0.001; the statistic's variance 1.12 times the binomial's). The verdict line gives the paired counts. The count tests are unchanged, so nothing they attributed is lost.

### Security
- `golang.org/x/sys` v0.44.0 (from v0.32.0), which fixes GO-2026-5024. govulncheck finds no call to the vulnerable code, but the module was required.

## [0.17.0] - 2026-12-05

### Added
- Library GC bias (#36): `illumina.gc_bias` (`--illumina-gc-bias profile|none`). With `--reference`, paired-end fragments are kept by their GC, as the library of the profile's run kept them; a rejected fragment is redrawn at the same insert size. As with the insert size, the bias applies when a profile is named, so default output does not change.
  - Method: `scripts/acceptance/illumina_gcbias.sh`, `illumina_stats.py gc` and `fit_gc.py`. Measured on proper pairs aligned to GRCh38, the GC of each fragment's reference bases is compared with reads generated without the bias, aligned and filtered the same way; the smoothed ratio is the bias.
  - Profiles: DRR276626 kept 60–66 % GC fragments 1.4 times as often as 30 % fragments; ERR15600747 (SureSelect QXT) kept 54–57 % fragments 1.7 times as often as 20 % ones; PCR-free DRR394916 is flat from 26 to 65 %.
  - Closed loop: generated reads are within 0.009–0.010 of their run's fragment-GC distribution (total variation), against 0.012–0.049 without the bias. Against its own run, the sequence classifier falls by 0.007–0.009 for DRR276626 and ERR15600747.
  - `novaseq6000-pooled` ships without a bias. Its pooled fit, applied at the never-fitted runs' own insert sizes, brought DRR260182 from 0.016 to 0.027, SRR30646135 from 0.015 to 0.019, and ERR12737258 from 0.027 to 0.016.
  - Cost: up to 7 % more CPU (DRR394916).
- Adapter read-through and read-2 failures (#36): `illumina.read_through` and `illumina.read2_failures` (`--illumina-read-through profile|none`, `--illumina-read2-failures profile|none`). With a single-run profile named, a share of pairs has an insert shorter than the read: each mate reads the insert, then its run's read-through (adapter, index, flow-cell primer, then poly-G), with the read-through calls drawn from that run's per-cycle tables of quality and agreement and per-read noise classes. Another share of pairs has a failed read 2, drawn from the run's failed reads 2 (mostly G). Default output (no profile named) does not change; a set `insert_size` turns the read-through off, since its short inserts are part of the profile's insert sizes. `novaseq6000-pooled` has neither: its runs' adapters differ (TruSeq; Agilent SureSelect QXT).
  - Method: `scripts/acceptance/illumina_readthrough.sh`, `illumina_stats.py readthrough` and `fit_readthrough.py`, without alignment. Each run's read-through start is learned from pairs whose mates overlap; a pair is short when both mates continue with it after the same F bases and read 1's first F bases are read 2's last F reverse complemented. A read 2 that is not short and is 80 % or more G has failed.
  - Measured: 0.17 % (DRR276626), 0.29 % (DRR394916) and 2.1 % (ERR15600747) of pairs are short; 0.13 %, 0.26 % and 0.28 % have a failed read 2. In the six runs measured, 0.11–2.1 % and 0.005–0.38 %.
  - Closed loop: generated reads match their run's share of short pairs (0.00287 against 0.00291, 0.00166 against 0.00173, 0.0206 against 0.0206) and of failed reads 2 (0.0025 against 0.0026, 0.0013 against 0.0013, 0.0028 against 0.0028), and each quality's share of read-through calls within 0.01. 54–69 % of the run's reads 2 ending in 20 or more G are reproduced, and 23–56 % of its reads 1; without the features, none. Against its own run, the pair classifier falls by 0.006–0.016.
  - Not modelled: other poly-G tails (0.03–0.1 % of reads), read 1 tails in pairs with a failed read 2, and adapter dimers (0.5 % of SRR30646135).
- `--variants-sample NAME` (`variants_sample`) plants one VCF sample's phased genotype instead of drawing each variant at its AF (#42). Each read, or each pair's fragment, comes from haplotype 1 or 2 with probability 1/2, drawn on its own stream so both mates agree, and carries that haplotype's alleles: `0|1` is ALT on haplotype 2 only, `1|1` always, and a `1|2` site carries ALT 1 or ALT 2 by haplotype. Only the ALTs the sample carries are kept. An unphased heterozygous genotype (`0/1`) is an error, a missing allele (`.`) is planted as REF with a warning, and haploid genotypes are on both haplotypes. The variants table gains `genotype` and `haplotype` columns, and the manifest records the sample, so `verify` regenerates the run. This replaces the two-haplotype `bcftools consensus` workaround in the README: reads and `truth.tsv` stay in reference coordinates, and depth is set per haploid genome as without a sample. Measured on HG00096 (chr22:20–23 Mb at 30×, 5,349 ALTs): 65,370 of 131,095 fragments with variants came from haplotype 2 (0.499), and every carried ALT was on each covering fragment of its haplotype, except at the five places where the panel puts two overlapping ALTs on one haplotype. There one ALT is not planted, and the lost plantings are counted in a warning.
- Head cycles in the binned model (#39): `QualityParams.Head` draws a run's leading cycles from their measured distributions where the run never writes its top value (HiSeq X Ten: no Q42 in cycles 1–5), and indel errors keep those cycles' qualities. No shipped profile has a head.
- HiSeq X Ten measurements (#39), not shipped as profiles. Three HGDP PRJEB6463 runs (ERR1289419, ERR1407995, ERR1344066; RTA 2.7.1, Q0/7/11/22/27/32/37/42) were fitted singly and pooled, and four runs were never fitted. Classifier scores and calibration statistics are in `results/heldout-hiseqx/`, and indel-error rates where mates overlap in `results/indels-hiseqx/` (pool of 3,000,000 pairs: insertions 5.4e-6 (3.1–8.8e-6), deletions 6.8e-6 (4.1–10.4e-6) per base). No profile reproduced its own run (own-run pair classifier 0.858–0.890, against 0.551–0.583 for the NovaSeq profiles), and the pooled profile scored 0.872–0.930 against the held-out runs (real runs against each other: 0.572–0.766), so none is offered.
- README: a whole-genome recipe at a chosen depth (bases per depth for GRCh38 and CHM13, measured time, output size and memory), the cost of `--variants` with a population panel, and a two-haplotype workaround for diploid individuals (#39).

### Changed
- Binned Illumina qualities have per-read channel strengths (#36): `illumina.channels` (`--illumina-channels profile|none`). On the NovaSeq's two-colour chemistry A shows in both dye channels, C in red only, T in green only and G in neither, and a cluster that shows one channel weakly has its low calls on the bases that need it. Each read now draws two channel values, correlated between the mates, which with its read class and GC lean its Q11 and Q25 calls between its bases; each read keeps its expected number of low calls. The stickiness is refitted with the effect (`ChannelStick`). This is on by default for every profile, so default output changes; `channels: none` gives the model without it, byte-identical to before (the v0.16.0 parameter and output pins pass on it).
  - Method: `scripts/acceptance/illumina_channels.sh`, `illumina_stats.py channel` and `fit_channel.py`. Each read's low calls over its bases are compared with reads generated without the effect, by read class, GC and stratum of low calls; the excess is the effect. It is fitted by indirect inference and refined in three generate-and-measure rounds. Real GC-rich reads are poorer, but a class's level does not depend on GC, so each mate's class offsets are shifted together until its overall low-call rate per base is the run's.
  - Measured (pooled runs, reads with 5–79 low calls): mean chi-square of a read's low calls over its bases 4.9–6.2, against 2.2–3.3 without the effect; variance of their C+G share 1.7–3.1 times the binomial (0.7–0.9 without); mates' correlation 0.146 (0.003 without).
  - Closed loop: generated reads give 4.7–6.7, 1.6–3.5 and 0.133. Each base's low-call rate is within 0.03 of the run's (log ratio to A) or no further than without the effect, and read 2's G is now as poor as the run's (0.110 against 0.109; 0.103 before). Repeats of each lower bin at the next cycle stay within 0.002. Generated reads overshoot the run's unevenness at 20–79 low calls and fall short at 80 or more.
  - Classifiers: the pair classifier against a profile's own run falls by 0.022 (DRR394916), 0.012 (DRR276626) and 0.021 (ERR15600747). `novaseq6000-pooled` against the never-fitted runs falls by 0.014 (DRR260182), 0.006 (SRR30646135) and 0.015 (ERR12737258), and against its own three runs moves by −0.005 to +0.001.
  - Costs: ERR15600747's read-1 G mean Q is 0.10 off the run's (0.04 before), and read 2's P(Q25) by context correlates 0.77–0.91 with the run's, against 0.81–0.94 before. Generation takes about 5 % more CPU.
- The binned Illumina quality model takes any run's binned values (#39). `QualityParams.Bins` lists them (no-call first, top last, K lower bins between, up to 64 values), and every per-bin parameter exists once per lower bin: per-cycle curves, final-cycle factors, stickiness, class multipliers, context factors, substitution-rate curves and indel-error qualities. NovaSeq 6000 is K = 2 (Q2, Q11, Q25, Q37), and its output is byte-identical: the parameter and output digests pinned before the change, the linear model's pin and the cross-architecture goldens pass unchanged, and refitting the four NovaSeq profiles from their committed results gives identical files.
- `illumina_calibrate.sh`, `illumina_heldout.sh` and `illumina_indels.sh` take the instrument (`INSTRUMENT`) and accept any binned run (3 to `MAX_BINS` values, default 8). With `SAMPLING=cram` they take the pairs from 500 windows over chr1–22 of the run's submitted CRAM (`illumina_sample_cram.sh`), for archives such as HGDP's whose FASTQ are in coordinate order (#39).

### Fixed
- `verify` regenerated a run from an earlier release with the current models and, where a release had changed the reads of its configuration (0.15.0; 0.17.0), reported its files as not attributed without saying why (#45). A manifest records the build as well as the release (`tool.build`: the Go module version, the tag for a release, a pseudo-version of the commit otherwise), so a build between releases, which still carries the last release's version, is told apart from it. When a candidate's manifest names another release or build, verify warns before regenerating, and a file that matches no candidate names the release to verify with and how to install it. A match is still reported as one: reproducing the reads needs the run's seed, whichever release regenerates them.
- Under `--total-bases`, CPU per base grew with `reads_per_batch` (#44). With 8 workers the engine started up to 8 full batches at once and kept up to 16 ahead of the last one written, generating batches the target did not need. It also generated the last batch in full before regenerating it cut. On chr22 (1.1M pairs, gzip) this cost 42, 188 and 942 s of CPU with 8 workers for 200,000, 1,000,000 and 5,000,000 reads per batch, and 25, 42 and 118 s with 1 worker. A batch is now started only while the bases expected from the written and running batches fall short of the target. With fixed-length Illumina reads, whose bases per pair are exact, the last batch is started with exactly the reads the target admits. CPU is now 21–24 s for every batch size and worker count, and output is byte-identical. ONT reads, whose lengths vary, still generate about one batch more than they write.
- `--variants` kept every VCF line in memory, genotype columns included (about 30 KB per record for the 3,202-sample 1kGP panel), because the parsed fields were substrings of the line (#42). Only the parsed fields are kept now.
- `--variants` / `variants_path` wrote VCF alleles that are not sequences into reads as text (#40): a symbolic allele such as `<DEL>` or `<CN0>`, a breakend (`G]chr1:500]`, `G.`) or the `*` allele became those characters in read bases. ALTs that are not, or whose REF is not, a sequence of A, C, G, T and N are now skipped and counted in one warning, and `strict_ref` / `--strict-ref` makes them an error before anything is written.
- `--variants` never planted a second record at a position, such as the second ALT of a split multi-allelic site, and dropped one record of each overlap between a longer REF and a record inside it: the first record drawn, REF or ALT, blocked the other (#41). Records at one position are now one categorical draw (each ALT at its AF, REF with the rest), and a REF draw blocks nothing. A record inside a longer REF is drawn after it, at its AF divided by the chance that no ALT covering it was drawn, and is not drawn where one was, because the two cannot be on one haplotype. Both records therefore keep their AFs. Every ALT of an unsplit multi-allelic record is now used with its own AF (only the first was before), so split and unsplit VCFs draw alike. Output for variants that do not overlap is byte-identical. On chr22:20–23 Mb of the 1kGP panel at 30× (89,100 records), the ALTs planted were 0.998, 0.993 and 1.001 of those expected for records sharing a position, records inside a longer REF and the rest, where before 0.17.0 they were 0.42, 0.88 and 0.999 and 760 records were never planted. The warning about overlapping variants that were skipped (3,456,977 applications on that run, counted twice for paired-end output) is replaced by one that counts the draws, once per written fragment, that cannot give every record its AF because the AFs of overlapping records sum to more than 1 (50 on that run).
- `fit_illumina.py` fitted no read classes for runs whose reads are mostly lower-bin calls, such as HiSeq X read 2 (#39). The top class of the initial grid got no read, and a class with no call in a rare bin got a multiplier of 0 and a log of zero. The fit now restarts with the grid topped at the largest multiplier a read has, and floors multipliers at 1e-300. NovaSeq fits are unchanged.
- README: the whole GRCh38 primary assembly takes about 6.3 GB of resident memory, not about 3 GB (#39).

## [0.16.0] - 2026-12-03

### Security
- Toolchain go1.26.10 → go1.26.11 for GO-2026-6859 (net/http), and `github.com/klauspost/compress` v1.19.2 → v1.20.2 for GO-2026-6865 (used for zstd BLOW5 records). compress v1.20.2 needs Go 1.25, so the minimum Go version is now 1.25 (was 1.24.4). Generated data is unchanged; zstd-compressed BLOW5 bytes may differ, as the charter allows for compressed containers.

### Added
- Keyed-seed fingerprints for `scenario`, `signal` and `transcriptome` (#31). With fingerprinting enabled in `--config` or `-p` as for `generate` (key, `enterprise.customer_id`, `dataset_id` or the new `--dataset-id`), every random value of the run comes from one seed derived from the key, customer, dataset and salt (`--seed`, or a drawn value that is logged). A fingerprinted run is byte-identical to the unfingerprinted run with the derived seed. These commands reject the read-ID label settings.
- `scenario` writes a run manifest, `phantom-manifest.json`, in the directory of its ground-truth file (#31): the sequencer config without paths or key, the seed or fingerprint, the scenario without output paths, its members, the input files {name, bytes, sha256} and each member FASTQ by size and sha256.
- `transcriptome` writes `phantom-manifest.json` (#31): its parameters, the input files {name, bytes, sha256}, every output by size and sha256, and the seed or fingerprint.
- `verify` attributes `scenario`, `transcriptome` and `signal` runs by regenerating them from their manifests (#31), with `--signal-input`, `--pore-model`, `--signal-truth`, `--transcripts`, `--genome`, `--gtf` and `--expression-profile` (repeatable, matched by sha256); a scenario's reference is passed with `--reference`. Scenario runs are verified with a build that has the `scenario` command.
- `verify` matches SLOW5/BLOW5 files by raw signal, not read IDs (#31): a read matches when its whole signal, or half of up to 32 sampled windows of 16 samples, occur in the regenerated signal, so renamed, re-packed and trimmed reads still match.
- Measured (#31): a 30x trio scenario, 100,000 cDNA reads and 2,000 signal reads (78.9 M samples) were attributed N of N to the right customer as written and after renaming, rewriting qualities, trimming and shuffling (signal: renamed, trimmed and re-packed as SLOW5), and 0 to the wrong one.

### Changed
- `verify` counts whole matches (every sampled k-mer or window found), and with a decoy run also attributes a file whose exact or whole matches exceed ten times the decoy's (at least 11) (#31). Scenario, transcriptome and signal verdicts always include a decoy of their own kind, because their reads come from shared sequence (transcripts, a reference) or have no chance bound; `generate` candidates still use `--decoy`. Each candidate is compared with the decoy of its own kind.
- A fingerprinted `signal` run's manifest records its fingerprint and no seed (#31); `verify` no longer rejects signal manifests. Unfingerprinted output of every command is unchanged.

### Fixed
- The `scenario` ground-truth manifest recorded the `--reference` path as given, a wall-clock `generated_at` and `compute_metrics.wall_clock_ns`, so a local path shipped with the data and the same spec and seed wrote different files (#38). It now records the reference as `reference` {name, bytes, sha256}, like the run manifest, and drops both wall-clock values (the duration is still printed).

## [0.15.0] - 2026-10-25

### Added
- Illumina profile `novaseq6000-pooled` (#36), fitted to 600,000 read pairs pooled from DRR394916, DRR276626 and ERR15600747 (200,000 each). Against three never-fitted NovaSeq 6000 runs it is the closest profile: held-out median pair classifier 0.615, read-1 quality 0.568, read-2 quality 0.590, against 0.648 / 0.606 / 0.627 for `novaseq6000-drr394916`.
- `illumina_calibrate.sh` fits a pooled profile when `ACCESSION` lists several runs (equal pairs of each; per-run ENA metadata in `profile_runs.tsv`). `illumina_heldout.sh` accepts `PROFILE=RUN+RUN+...` and writes `profile_spread.tsv` (per-profile own / other-fitted / held-out spread).
- `verify --reference FASTA`, `--hmm-model` and `--read-length-histogram` (#37), repeatable like `--variants`. A run is regenerated with the file whose size and sha256 match the manifest's record, and refused (naming the file, its size and sha256) when none is given.
- Illumina indel errors (#30). The binned model makes insertion and deletion errors at each profile's measured rates (pooled runs: 4.6e-6 insertions and 7.5e-6 deletions per base, 0.4 % of sequencing errors): slips per homopolymer run and short tandem repeat (log-linear in the repeat's length) plus a background, with the measured sizes and the qualities measured at indel errors. Reads keep their length and read on into the fragment. On by default with `illumina.errors: quality`.
- `illumina.errors: substitutions` (`--illumina-errors substitutions`): quality-matched substitutions without indel errors, byte-identical to the binned output before indel errors were added.
- `scripts/acceptance/illumina_indels.sh`, `illumina_stats.py indels` and `fit_indels.py` (#30): indel errors measured where mates overlap on the three fitted runs (DRR394916 and DRR276626 on 4,000,000 pairs, ERR15600747 on 1,000,000), their pool and three held-out runs, with exact 95 % intervals; the model fit; a closed loop on generated reads and the method's floor (results in `scripts/acceptance/calibrate/illumina/results/indels`).

### Changed
- **The default Illumina profile is now `novaseq6000-pooled`** (#36), replacing `novaseq6000-drr394916`, because it is the closest profile to NovaSeq 6000 runs no profile was fitted to. Default binned Illumina output changes: mean quality R1 35.35 / R2 34.98 (was 35.28 / 34.59), and mates' below-Q30 counts correlate 0.56 (was 0.51). With no profile named, inserts stay lognormal 455 ± 100. `novaseq6000-drr394916` is still available by name; the golden hashes of the Illumina, scenario and HMM cases are re-pinned.
- `fit_illumina.py` takes the read-class EM's expected low-bin count per read as the reads' mean count, so runs of different lengths keep the classes normalised. Single-run profiles are unchanged (byte-identical).
- `illumina_heldout.sh` includes `novaseq6000-pooled` in its default `PROFILES`; `results/heldout` re-measured 2026-10-25 (single-run numbers unchanged).
- The run manifest records the reference FASTA, HMM model and read-length histogram as `reference`, `hmm_model` and `read_length_histogram` {name, bytes, sha256}, like `variants` (#37). Its config no longer holds `reference_path`, `hmm_model_path`, `model_dir` or `read_length_distribution.empirical_path`. Each file is hashed once per run; generated data is unchanged.
- Manifests of 0.14.0 and earlier, which record these files by path, still verify: the given file of the same name (or the only one given), else the recorded path, is used with a warning that it cannot be checked (#37).
- Binned Illumina output changes again with indel errors (#30): they draw from each mate's stream before its qualities (golden hashes re-pinned; `errors: substitutions` keeps the output without them). Single-end reads with indel errors record the reference span they read in the truth table, and their planted alleles' offsets in the read as written.
- The earlier Illumina indel estimate of 7e-5 per base (25 events, one run) is replaced by 1.2e-5 (#30): it counted mates ending inside long homopolymers, misaligned repeats and other alignment artefacts.

### Fixed
- `TestKeyedSeed_BinnedQualitiesStayOnBins` compared the quality alphabets of two runs of different sizes and seeds, including the rare Q2 bin, so it depended on chance; it now compares runs of the same size, apart from Q2.
- The manifest held the reference path as typed, so a local (often absolute) path shipped with the data, and runs given relative and absolute paths wrote different manifests (#37).
- `verify --candidates` with a `--manifest` as the base configuration dropped the manifest's VCF record, so candidates of a `--variants` run were regenerated without their variants (#37).

## [0.14.0] - 2026-10-24

### Added
- `generate --variants` works in file output, with the same rules as `--stdout` (#32).
  - Allele draws happen once per read, or once per fragment for pairs, so both mates carry the same allele.
  - With `--reference`, REF alleles are checked; `--strict-ref` fails before anything is written.
  - Without a reference, `--region` places the reads.
  - New config keys `variants_path` and `variants_region`.
- File output with variants writes `<name>.variants.tsv` per batch (role `truth`): read name, read number, CHROM, POS, ID, REF, ALT, the allele drawn, and its offset (#32).
- The manifest records the VCF as `variants` (name, bytes, sha256; no path), and `verify --variants calls.vcf` regenerates such runs. Without the VCF, verify refuses (#32).
- `illumina_stats.py structure` and `heldout_compare.py structure` describe how qualities are arranged along the read, for each read set. `illumina_heldout.sh` writes `results/heldout/structure_compare.tsv` (#36).

### Changed
- `--variants` and `--region` (without `--reference`) no longer require `--stdout`. `GenerateOpts` with nil `Variants`/`RefRegion` uses the configured `variants_path` (#32).

## [0.13.0] - 2026-10-23

### Added
- `run_e2e_tests -real-fastq2` compares read 2 and read pairs with generated pairs (#35).
  - A new `pair` feature set combines both mates' quality features with how their qualities go together.
  - `-real-fastq-b`/`-real-fastq2-b` compare two real runs; `-real-only` and `-write-generated` are new.
- `scripts/acceptance/illumina_heldout.sh` measures the Illumina model against three held-out NovaSeq 6000 runs (ERR15600747, DRR394916, DRR260182) and against how far real runs are from each other (#35).
- Illumina run profiles (`illumina.profile`, `generate --illumina-profile`, `run_e2e_tests -illumina-profile`): `novaseq6000-drr394916` (the default), `novaseq6000-drr276626` and `novaseq6000-err15600747`, each fitted to its run's qualities, mate coupling, errors and insert sizes. The profile's insert sizes apply unless `illumina.insert_size` is set (#35).
- `illumina_heldout.sh` measures every profile against six runs, three of them never fitted: DRR260182, SRR30646135 (NIST) and ERR12737258 (MRC WIMM) (#35).

### Changed
- Realism claims are qualified (#35). The 0.12.0 quality-classifier figures (0.524 R1, 0.543 R2) apply to DRR276626, the run the model was fitted to.
  - Against three held-out runs, generated qualities are as far from each run as DRR276626 is: read-1 quality 0.62–0.76, against 0.57–0.77 between real runs. Sequence is within the real-run spread.
  - Known gaps: mates' qualities are independent, while real ones correlate 0.28–0.53; the quality level is one high-quality run's; the insert default is one library's.
- **BREAKING (paired Illumina output):** the mates of a pair draw their quality classes together from a joint class table fitted to DRR276626 (#35).
  - Mate low-quality count correlation is now 0.29, against 0.28 real; it was 0.
  - The pair classifier on DRR276626 falls from 0.593 to 0.551.
  - Single-end output is unchanged.
- **BREAKING (Illumina output):** the default run profile is `novaseq6000-drr394916` (TruSeq DNA PCR-free; mean Q 35.3/34.6; 90.3/86.9% ≥Q30). It is the most central profile against runs never used for fitting. It was `novaseq6000-drr276626` (36.2/36.1) (#35).
  - With no `illumina.profile`, inserts stay lognormal 455 ± 100. Naming a profile, `novaseq6000-drr394916` included, brings its run's inserts (560 ± 115 for that one). `illumina.insert_size` always wins.
  - Single-end and paired binned output change. Mates' below-Q30 count correlation is 0.51, matching the real 0.51.
  - `--illumina-profile novaseq6000-drr276626` gives the earlier qualities and inserts.
  - Linear-model and ONT output are unchanged.

### Fixed
- The Q25 error-rate fit could give rates at or below zero at early cycles for runs whose error rate rises convexly. It now fits either curvature, and rates are clamped at 0 (#35).

## [0.12.0] - 2026-10-21

### Added
- `illumina.QualityParams.QualitiesFor(r, seq)` and context factors; the calibration script also measures qualities by sequence context and read class (#35).

### Changed
- **BREAKING (Illumina output):** binned Illumina qualities depend on the read's bases (#35).
  - Each read class's Q11/Q25 probabilities are multiplied by factors of the 4-base context (two bases before, the base, one after), fitted to DRR276626 by `scripts/acceptance/illumina_calibrate.sh`.
  - Against real NovaSeq 6000 reads with `--reference` hg38, the quality classifier falls from 0.585 to 0.524 (R1) and from 0.607 to 0.543 (R2); the null is 0.5 ± 0.0045.
  - Binned Illumina output differs from 0.11.0 for the same seed.

## [0.11.0] - 2026-10-20

### Added
- `run_e2e_tests -reference FASTA [-region contig[:s-e]]` (env `PHANTOM_REFERENCE`/`PHANTOM_REGION`) generates the compared reads from a reference, and the base source is recorded in the JSON and CSV (#29).
- `run_e2e_tests` compares read sets on three feature sets: sequence (4-mer naive Bayes), quality (per-read quality profile, logistic regression) and combined (stacked). Each has a null, a GC-skew control and a quality-model control (#29).
  - Real reads also get a real-versus-real null and a list of the most separating features.
  - `-reads N` sets the number of reads per set.
  - Against NovaSeq 6000 run DRR276626 with hg38: sequence 0.518, quality 0.586, combined 0.586 (chance 0.5; 0.946 with uniform bases).

### Changed
- `e2e_results.json` and `e2e_summary.csv` report calibration and realism per feature set; field and column names changed (#29).

### Fixed
- The harness's holdout split dropped qualities and headers (#29).

### Security
- The Go toolchain is pinned to go1.26.10, which fixes GO-2026-6809 in `crypto/x509` (go1.26.9 was affected).

## [0.10.2] - 2026-10-20

### Added
- `internal/detmath`, pure-Go ports of `Exp`, `Exp2`, `Expm1`, `Log`, `Log1p`, `Log2`, `Log10`, `Pow`, `Erf`, `Erfc`, `Lgamma`, `Sin` and `Cos`, plus ziggurat `NormFloat64`/`ExpFloat64` (#33).
  - Every product is rounded and no assembly is used.
  - The ziggurat variates consume the same random draws as math/rand/v2.
  - Ported from the Go project under its BSD-3-Clause license, recorded in `NOTICE`.
- `internal/fmacheck` fails on CPU-specific math or random-variate calls on the output path, and on fused multiply-add instructions in the compiled output path for arm64, amd64 v3, ppc64le, s390x, riscv64 and loong64 (#33).
- A CI test job on arm64 (`ubuntu-24.04-arm`), and a cross-architecture golden test pinning ten generation modes (#33).

### Changed
- The cross-architecture golden test pins uncompressed signal records. zlib output depends on the Go version's `compress/flate`, not on this code. The charter now says compressed container bytes can differ between Go versions, while decompressed content does not (#33).

### Fixed
- Seeded output depended on the standard library's CPU-specific math (#33).
  - The affected functions are `math.Exp`, `Log`, `Pow`, `Log1p`, `Expm1`, `Lgamma`, `Erfc`, `Log2` and `Log10`, and `rand.NormFloat64`/`ExpFloat64`; `math.Exp` is assembly with an FMA path on FMA-capable amd64 CPUs.
  - The output path now uses `internal/detmath`, so output is byte-identical by construction on every CPU.
  - No pinned output changed on amd64 or arm64.
  - `detmath` also avoids two amd64 defects in the standard library: `math.Exp` returns +Inf for x in about (709.44, 709.78], and `math.Log` ignores the mantissa of subnormal inputs.
- The fused-instruction scan also matches amd64 VEX FMA encodings, because go1.26.9's disassembler prints them as `MOVL`. Its control is now an `a*b + c` function compiled for each target (#33).

## [0.10.1] - 2026-10-20

### Fixed
- Seeded output was not byte-identical across CPU architectures (#28).
  - The compiler fused floating-point multiply-adds on arm64, ppc64le, s390x and riscv64, and on amd64 with GOAMD64=v3 or later.
  - 112 products on the output path are now explicitly rounded. arm64 output changes to match amd64; amd64 output is unchanged.
  - `internal/fmacheck` fails on any new fusable product.
  - The standard library's `math.Exp`/`Log` and `rand.NormFloat64` can still differ in the last bit across CPUs (#33).

## [0.10.0] - 2026-10-20

### Added
- `scenario --reference genome.fa` checks each planted REF allele against the FASTA before any reads are written (#24).
- Scenario manifests record each planted variant's `build`, `clinvar_id` and `hgvs`, plus the `reference` path (#24).
- Trio manifests record `population`, `demographic_model` and `background_variants` (#27).
- `reference.Sampler` draws fragments from an uncompressed FASTA (#27).
  - It uses a samtools `.fai` index when present and loads the genome or one region into memory once.
  - Contigs are picked in proportion to their non-N length; windows containing N are skipped.
  - Draw order is fixed and documented (contig, position, strand), and the sampler is safe for concurrent use.
- `JointSite.Carriers`, the derived-allele carriers of each simulated haplotype (#27).
- `illumina:` config section and `generate --quality-model`, `--illumina-errors`, `--insert-size-mean` and `--insert-size-sd` (#27).
- `NewEngineLog(config, w)` sends engine diagnostics to a writer; nil discards them (#27).
- `fingerprinting.ReadTags` and `ParseReadTags` (#27).
- `generate --reference genome.fa [--region chr:start-end]` (`reference_path`, `reference_region`): reads and paired fragments are sampled from an uncompressed FASTA on both strands, and only the region is loaded (#27).
  - File output writes a `<name>.truth.tsv` per batch (read name, contig, 0-based start, strand, fragment length), listed in the manifest with role `truth`.
  - Positioned `--variants` are applied in reference coordinates. A REF mismatch is skipped with a warning, or is an error with `--strict-ref` (`strict_ref`).
  - A reference cannot be combined with an HMM model.
  - `Engine.ReferenceBases` exposes the loaded reference.
- `scripts/acceptance/illumina_calibrate.sh` streams ENA run DRR276626, aligns it to GRCh38, measures qualities, error rates, spectrum and inserts, and regenerates `internal/genomics/illumina/calibration.go`. The results are committed under `scripts/acceptance/calibrate/illumina/results/` (#27).
- `scenario --reference` samples scenario reads from the reference over the window (#24, #27).
  - Trio background variants are anchored to reference bases, and each member's reads come from one phased haplotype.
  - The manifest records `sequencer.bases` and `sequencer.paired_end`.
- Scenario spec `sequencer.paired_end` and `output.*_fastq_r2` (#27).
- `docs/CHARTER.md`, the principles that decide design questions: data fidelity, fingerprints that never alter the data, measured claims, reproducibility and stated limitations.
- `verify` by regeneration (#27):
  - candidates come from `--manifest` (repeatable), `--config` with `--customer`/`--dataset`/`--salt`, or `--candidates file.tsv`
  - reads match exactly or by 31-mer containment, so trimmed, shuffled, renamed or quality-rewritten reads still match
  - `--max-reads`, `--max-files`, `--max-regen-reads` and `--decoy`
- `generate --dataset-id` (#27).
- `Engine.Regenerate` reproduces any file of a run from its manifest without writing it (#27).
- `signal --profile-set level_tau=N`, level smoothing between k-mers. The default is 0 (a step function); every τ > 0 lowered Dorado identity (#28).
- Profile `model_stdv`, the per-sample level stdv used for pore tables without a `level_stdv` column (#28).
- `scripts/acceptance/calibrate/`, a reproducible Dorado identity ablation with bootstrap CIs, pinned inputs and committed results for DNA and RNA004 (#28).

### Changed
- **BREAKING:** `sequence_validator` takes input paths as arguments (it read only `sequences/validation`) and exits 2 when any sequence fails (#27).
- `run_e2e_tests` and the e2e test suites generate reads with the real engine and report only measured values: read statistics, wall and CPU time, allocations, bases/s and classifier accuracies (#23).
  - PacBio, MGI and AVITI, which the engine does not model, are reported as not modeled.
  - `-report` writes `e2e_results.json` and `e2e_summary.csv`.
  - `-seed` is added, and `-real-fastq` (or `PHANTOM_REAL_FASTQ`) compares real reads with generated ones.
- `run_workflow_tests` reports, for each run: status, wall time, engine exit status, reported read count and data integrity. Its JSON and CSV reports are written (#23).
- The TUI shows the loaded configuration and measured run progress (#27):
  - platform, read length, paired-end, reads per batch, batches, seed, compression and resolved fingerprinting settings
  - files, bytes and MB/s written
  - the running version in the header
  - Left and Right select the time speedup.
- **BREAKING (HMM output):** models trained with `phantom-science train` produce different, non-degenerate output (#25).
  - Training uses the correct (k−1)-base context, keeps raw counts, and smooths with a pseudocount of 1.
  - Start states are drawn from the smoothed (k−1)-mer frequencies.
  - `train` carries k−1 bases across its 100 kB chunks.
- **BREAKING (model files):** the model file format is version 2 (#25).
  - Version 1 adaptive models, the `train` default, are rejected with a message to retrain.
  - Version 1 k-mer models still load.
- **BREAKING:** adaptive training no longer applies GC and CpG filters or training-time reweighting, and those fields are gone from the model and its files (#25).
- The k-mer HMM uses a pseudocount of 1 (was 0.1) and start probabilities from all (k−1)-mer frequencies (#25).
- **BREAKING (trio):** `scenario` trio mode simulates haplotypes in Go with the structured coalescent instead of msprime in Python, and needs no virtualenv (#27).
  - Trio populations are YRI, CEU, CHB and MXL, plus the 1000 Genomes codes these presets model. Other codes, such as FIN, are an error.
  - `trio.generate` now requires `trio.de_novo: true`.
- **BREAKING (catalogue):** the HPO catalogue terms changed (#24). GLUT1 deficiency is HP:0001250 + HP:0011972, PKU is HP:0004923 and cystic fibrosis is HP:0012236.
- **BREAKING (API):** `clinical.ResolveHPO` returns `(*PlantedVariantSpec, *CatalogEntry, error)`, and `clinical.NewScenarioGenerator` no longer takes a project root (#24, #27).
- `PopulationPanel` holds `Ne`, `MutationRate` and a `SetSeed` method instead of a `Simulator` (#25).
- **BREAKING:** Illumina reads default to the four quality values NovaSeq 6000 writes (Q2, Q11, Q25, Q37), with qualities and substitution rates fitted to NovaSeq 6000 run DRR276626 (#27).
  - Substitutions follow the measured cycle-dependent rate of each bin and the measured spectrum; Q2 bases are written as `N`. Indels are not modelled (measured 7e-5 per base).
  - `illumina.quality_model: linear` keeps the old ramp without errors.
- **BREAKING:** paired-end mates are the two ends of one fragment, with insert size 350 ± 50 by default (`illumina.insert_size`) (#27).
  - Variants are applied once per fragment, so both mates carry the same allele.
  - On Illumina the binned quality model replaces HMM qualities.
- **BREAKING:** read-ID fingerprint tags are SAM-style comment fields (`XC:Z:<customer>`, `XD:Z:<dataset>`), no longer `:cust:`/`:ds:` suffixes that corrupted the Illumina comment and `RG:Z:` (#27).
- **BREAKING:** `error_model.tier` (`--basecaller-tier`) applies only to platform ont. On Illumina it is a configuration error (#27).
- **BREAKING:** an HMM model that is configured but missing or unloadable fails generation before anything is written, instead of falling back to uniform bases (#25, #27). This covers `hmm_model_path`, and `model_dir` + `population` with no file for that population.
- Clinical scenario reads use the platform read model: binned qualities, quality-matched errors, and paired fragments (#27). Trio reads used to be constant-Q30 single-end reads.
- Synthetic trio reads now come from one consistent window sequence per scenario, and scenario read names no longer encode read start positions (#27).
- **BREAKING:** fingerprints no longer alter the data (`docs/CHARTER.md`, principle 2) (#27).
  - With fingerprinting on, the run seed is derived as HMAC-SHA256(key, customer, dataset, salt), scheme `keyed_seed/v1`. Output is byte-identical to an unfingerprinted run with that seed.
  - Fingerprinting needs a key, `enterprise.customer_id` and `dataset_id`, and no longer needs the stegano library or CGO.
  - The salt is `--seed`, or a drawn value that is logged.
- **BREAKING:** the `quality_scores` layer is rejected at generation (#27). It edited qualities and moved binned NovaSeq qualities off-bin (scttfrdmn/stegano#107).
  - Unknown layer names are errors.
  - `plaintext` is ignored.
  - The read-ID `XC:Z:`/`XD:Z:` labels are visible labels, not fingerprints, and stay opt-in.
- **BREAKING:** manifests of fingerprinted runs record `fingerprint` {scheme, customer, dataset, salt} and omit the run and flow-cell seeds; `config.seed` holds the salt. S3 objects are tagged `phantom:regenerable=keyed_seed` (#27).
- `verify FILE` without candidate flags extracts the quality-score fingerprints of files from 0.9.0 and earlier, which needs the stegano library (#27).
- **BREAKING:** the default Illumina insert size is lognormal 455 ± 100, measured on proper pairs of NovaSeq 6000 run DRR276626 (454.5 ± 99.8, right-skewed). It was normal 350 ± 50 (#27).
  - Insert size depends on the library preparation, so set `illumina.insert_size` for other libraries.
  - A mean or SD given without a distribution keeps the normal.
- `generate` errors no longer print the usage text.
- **BREAKING (RNA signal output):** the `rna004_130bps_4khz` profile is calibrated against real RNA004 reads (#28).
  - Adapter 0.7 s at 62 pA; scaling 17/80 pA from Dorado's model config.
  - 3.0 pA noise; no white noise, drift or skips; dwell CV 0.31.
  - Median identity rose from 63.4% to 72.9%, against 97.7% for real reads.
  - DNA signal output is unchanged.

### Removed
- **Subsystems that reported fabricated constants**, none of which any supported command used (#22, #26):
  - `internal/authenticity`, `internal/gpu` and `internal/monitoring`
  - in `internal/genomics`: `acceleration` (Metal/CUDA), `diseases`, `features`, `populations`, `quality`, `tools`, `training`, `validation` and `vcf`
  - the platform error-signature, platform quality-modeling and cross-platform bias-correction managers
  - kmer's `GPUPackedProcessor`, which never attached a GPU
  - the `prometheus/client_golang` dependency
- `scenario`'s ClinVar fallback (#26). It could never match, and its integrator returned made-up variants. Unmatched HPO terms now fail with a message to set `planted_variant`.
- **56 of the 59 programs under `cmd/experiments/`** (#27). Only `benchmark_memory`, `benchmark_reference` and `sequence_validator` remain, as developer tools.
- `Makefile.cuda`, `Makefile.metal` and `Makefile.streaming` (#27).
- Scripts that only fed removed code (#27): `benchmark-gpu.sh`, `compare-performance.py`, `convert_vcf_to_fasta.sh`, `create_population_dataset.sh`, `download_1000_genomes.sh`, `download_1000genomes_data.sh`, `download_full_genome.sh`, `download_validation_data.sh` and `monitor_and_train.sh`.
- `benchmark_reference -compression` (the loader ignored it) and `-warmup` (#27).
- **Constant-reporting parts of the test harnesses** (#23):
  - `AnalyzeAuthenticity`
  - the per-platform and per-population constants
  - the `RunWorkflow` stub
  - fixed benchmark accuracy, cost and throughput figures
  - the "Overall Score" and verdicts
  - the constant workflow accuracy, memory and CPU figures and the score built from them
  - tests that only read back constants or literal configs
- **From the TUI** (#27):
  - the Chemistry, PhiX and Real-time fields
  - the embedding-strategy selector
  - the sample-sheet editing mode, which trapped Tab
  - the demo sample rows
  - the Load Config, Save Config, Help, Quit, Add Sample, Import CSV and Clear All buttons, which did nothing (`q` still quits)
- The unused authenticity `Engine`, `IntegrationManager`, `AuthenticityConfig`, `authenticity/validation` and `authenticity/reference` (#25).
- `ParallelHMMModel`, the demographic HMM wrappers and the old `CoalescentSimulator` (#25).
- The Python simulators in `internal/population` (11 `.py` files), plus `DemographicSimulator`, `HaplotypeSimulator` and the privacy-preserving genetics mock (#27).
- `fingerprinting.New`, `LegacyEngine`, the `Engine` interface and the deprecated `EmbedCustomerID` and `EmbedDatasetFingerprint` (#27).
- Quality-score fingerprint embedding from generation (#27).

### Fixed
- `CreatePlatformConfig` returned configs that shared one map, so changing one changed the others (#23).
- `run_workflow_tests -dry-run` said no workflow engine was available. It now lists the planned runs (#23).
- The TUI overwrote `sequencer_model`, `flow_cell_type`, `total_batches` and `sample_name` from `--config` (#27).
- The TUI highlighted the wrong time-compression option (#27).
- The TUI printed generation errors over the screen or dropped them; they are now shown in the UI (#27).
- In the TUI, a stopped run's late message could end a newer run (#27).
- `benchmark_memory` (#27):
  - it generated period-4 sequences with only a handful of distinct k-mers
  - its unsigned memory delta could wrap
- `benchmark_reference` (#27):
  - it assumed chromosomes chr1–chr5
  - it read past chromosome ends and silently dropped the errors
  - it wrote its temporary FASTA one unbuffered byte at a time
- `sequence_validator` (#27):
  - it failed every sequence whose header had no `model_target_gc`
  - it counted N bases in GC content
  - it read extra FASTA records as bases
- `Makefile.memory` and `Makefile.reference` test targets passed package paths without `./` and ran tests that do not exist (#27).
- `tests/integration/workflow_engines_test.go` failed `go vet -tags release` (#23).
- Models trained with `train` on small inputs generated reads of a single base (#25). Training never normalised its counts, left the start probabilities at zero, and used a context shifted by one base. The same 27-base VCF now generates balanced bases.
- HMM models and `PopulationPanel` seeded from the clock. They now default to seed 0, and `SetSeed` is unchanged (#25).
- `HMMKmerModel` (#25):
  - a data race in `GenerateSequence`
  - training qualities that decayed to 0 along long chromosomes
- The HPO catalogue's terms and variants were wrong (#24):
  - HP:0001253 is Ataxia, HP:0001360 Holoprosencephaly and HP:0002837 Recurrent bronchitis.
  - The SLC2A1 position was GRCh37, and the PAH position lay outside the gene.
  - The CFTR "CTT>C frameshift" was not F508del.
  - Every entry is now verified against HPO 2026-09-01 and ClinVar on GRCh38.
- Trio transmission (#27):
  - With no crossover, the proband always inherited each parent's first haplotype.
  - Crossovers were drawn outside the variant span.
  - A 0 cM genetic map became 100 cM.
- The `.gitignore` pattern `GRCh38*` also ignored source files such as `grch38_test.go` on case-insensitive filesystems.
- The TUI's run timer printed a summary into the terminal (#27).
- Paired-end mates could carry different alleles at a planted variant (#27).
- `config_v1` `ToV1()` dropped the `illumina` section (#27).
- `scenario` with fingerprinting enabled would have produced runs that cannot be verified. It now rejects fingerprinting (#27).

## [0.9.0] - 2026-10-19

### Added
- `signal --profile-set NAME=VALUE` overrides signal-profile parameters (dwell, stall, skip, noise, adapter, offset and model scaling) for calibration runs. Overrides are validated before anything is written and recorded in the manifest as `signal.profile_overrides` (#14).
- `dorado_identity.sh --squigulator [PATH]` simulates the same truth with squigulator and uses its median identity, minus `--tolerance` points (default 1.0), as the pass threshold. Without it, `--min-identity` applies (default 90.5%) (#14).
- `transcriptome_bambu.sh` reports `injected_skip_isoforms_min_reads` and `novel_recall_any_fraction`. `MIN_GENE_FRACTION` sets the gene-read share an injected isoform needs to count as detectable (default 0.05) (#13).

### Changed
- **BREAKING (output):** the `dna_r10.4.1_e8.2_400bps_5khz` signal profile is calibrated against real R10.4.1 data with Dorado 2.1.2 SUP v5.2.0. The new values are dwell CV 0.31 (was 0.5), skip probability 0 (was 0.004), extra white noise 0 pA (was 1.0) and drift 0 pA (was 1.0); stalls stay at 0.004. Dorado median identity rises from 88.05% to 90.79%, against 91.47% for squigulator on the same truth, and the mean dwell (13.0 samples/base) matches real reads (13.1). Signal for a given seed differs from 0.8.0 (#14).
- `dorado_identity.sh` passes signal relative to squigulator instead of at a fixed 95%, which no k-mer-table synthesizer reaches. Real reads reached 98.52% and squigulator 91.47% with the same model (#14).
- `transcriptome_bambu.sh` defaults (#13):
  - `NOVEL_RATE` is 0.2 (was 0.05). At 0.05 almost no injected isoform reaches the 5% gene share Bambu requires.
  - `NDR` is 1 (Bambu's novel-discovery-rate filter off), since injected isoforms are the only true novel transcripts. `NDR=` keeps Bambu's default.
  - Recall is scored over isoforms with at least 5 reads and 5% of their gene's reads.
- The DNA signal profile's pore-model scaling (mean 93.692, stdev 23.506) was checked against Dorado's `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` config.toml, and the profile comment now cites it (#14).

## [0.8.0] - 2026-10-18

### Added
- Fingerprint encryption (#3).
  - Quality-score and SAM fingerprints are encrypted with a key using stegano's Argon2id plus AES-256-GCM.
  - The key comes from `fingerprinting.key_file` or the `PHANTOM_FINGERPRINT_KEY` environment variable. Key files must be `chmod 600`, and keys must be text of at least 16 bytes.
  - `verify --key-file` decrypts encrypted fingerprints and reports whether each file's fingerprint was encrypted.
  - New `fingerprinting.WithKey`, `ResolveKey`, `LoadKeyFile`, `ErrKeyRequired` and `ErrWrongKey`.
- `phantom-science verify FILE...` extracts and reports each FASTQ file's fingerprint (customer, dataset, creation time, stegano version). `--customer` and `--dataset` require specific values. It exits non-zero if any file has no fingerprint, a mismatched one, or cannot be read (#2).
- `phantom-science validate FILE...` runs the validation framework on FASTQ files: the phantom config's tests, or a built-in suite of nine format, quality and composition checks (#2).
- `fingerprinting.ParseFingerprint` and `FormatFingerprint`.
- `--seed` (or `seed:` in the config) makes generation byte-reproducible; without it a seed is drawn and logged to stderr so any run can be repeated (#17).
- `generate --region chr:start-end`. `--stdout` with a positioned VCF now places reads around the variants automatically (#17).
- Config fields and flags for platform, read-length distribution, basecaller tier, ONT run metadata, output compression and summary file, and output targets and workers. Values not implemented yet fail with "not implemented yet (#N)".
- Multi-population structured coalescent (`SimulateJointPanel`) with per-population demographic presets for YRI, CEU, CHB and MXL, `NewJointPanels` for panels that share one site set, and `NewPresetPopulationPanel` (#5).
- `testing.GCSkewed` positive-control helper (#7). `E2EFramework.WriteSAM` and `testing.ErrBAMUnsupported` (#18).
- Container image `deploy/production/docker/Dockerfile` (Debian bookworm, stegano built at the go.mod version, non-root user 65532) and `.dockerignore` (#4).
- CI jobs for `go vet`, `govulncheck`, the full test suite with and without CGO, a `-tags release` build, and a Docker image build with a smoke test (#9).
- Read-length distributions for generation (#10): `lognormal` (from N50 and median, or mean and SD), `gamma` (shape and scale, or mean and SD), `empirical` (a `length<TAB>count` histogram), each with optional min/max truncation and reproducible from the seed. New package `internal/genomics/readlen`.
- ONT error and quality model (#11): `--basecaller-tier` / `error_model.tier` (`sup`, `hac`, `fast`) applies per-base substitutions, insertions and deletions (sup 0.8% / 0.8% / 1.0%), a homopolymer deletion excess that grows with run length, and per-tier qualities (modal read Q20 / Q15 / Q10, ONT mean-Q definition). New package `internal/genomics/nanopore/errmodel`.
- ONT output (#12): `platform: ont` writes MinKNOW-style headers (UUID4 read IDs, runid, read, ch, start_time, flow_cell_id, protocol_group_id, sample_id) from a per-channel timing model, plus a PycoQC-compatible `sequencing_summary.txt`. Run metadata defaults derive from the seed (2675 PromethION channels, 400 b/s).
- `output.compression: gzip` / `--compress gzip` writes `.fastq.gz`; quality-score fingerprints are embedded before compression, and `verify` and `validate` read `.gz` files (#12).
- `output.file_pattern` with `{sample_name}`, `{flowcell_id}`, `{run_id}`, `{file_number}`, `{barcode}`, `{lane}` and `{mate}` (#12).
- v2 sequencer templates (`configs/sequencers/*.yaml`) load for Oxford Nanopore, with an optional `run:` section for run settings (#12).
- `validation.WithReadLengths` and `cli.ReadLengthValidation`: generated reads are checked against the configured distribution (bounds and a 4σ mean check) (#10).
- `phantom-science transcriptome` (#13): synthetic ONT cDNA reads (PCS109/110/111/114 primers) from a transcript FASTA, FASTA + GTF, or genome FASTA + GTF (minus strand reverse-complemented). Includes a Zipf/log-normal expression model or a loaded TPM/salmon/Bambu profile, 5′ truncation (3′ capture), geometric poly(A), random strand, the basecaller error tiers, MinKNOW headers and summary, and optional gzip.
- Isoform ground truth (#13): `truth.tsv` (per read), `counts.tsv` (true TPM, expected and realised reads), and `novel_isoforms.tsv`/`.gtf` for injected exon-skip and alternative-3′-end isoforms (`--novel-rate`).
- `internal/genomics/signal` (#14): nanopore raw-signal synthesis from k-mer pore models, reimplementing squigulator's algorithm in Go. It has gamma dwell, level and white noise, baseline drift, stalls and skips, an adapter leader, poly-A/T plateaus and int16 digitisation, and is reproducible per read from the run seed and read UUID. Presets: `dna_r10.4.1_e8.2_400bps_5khz` and `rna004_130bps_4khz`.
- `scripts/fetch-pore-model.sh` (#14) downloads ONT pore models, which are not vendored (MPL-2.0; review the licence).
- `internal/genomics/slow5` (#15): SLOW5 ASCII and BLOW5 writer and reader following the SLOW5 v0.2.0 spec. Record compression is none, zlib or zstd; signal compression is svb-zd, byte-compatible with slow5lib. It supports all auxiliary types including the standard ONT fields, and a chunked writer names files `<flowcell>_<runid>_<n>.blow5` with 4000 reads each. Validated against slow5tools 1.5.0 and blue-crab (pod5 round trip).
- Output targets (#16): `--total-bases` (K/M/G/T), `--total-reads` and `--flow-cells`, with `max_output_gb`/`max_output_tb` as per-flow-cell base caps.
- `--workers N` (#16) generates files in parallel, with byte-identical output for any worker count.
- `--output s3://bucket/prefix/` (#16) spools, finalizes and multipart-uploads each file under keys that mirror the local names, with regenerable-from-seed object tags.
- `phantom-manifest.json` for every run (#16): seed, sanitized config, and the size and sha256 of every output. It never contains key material.
- `phantom-science bench` (#16) reports reads/s, bases/s and MB/s per worker count.
- `phantom-science signal` (#14) synthesizes raw nanopore signal from FASTQ or FASTA reads (plain or gzip) using a k-mer pore model and a chemistry profile.
  - Writes BLOW5 chunked per run as `<flowcell>_<runid>_<n>.blow5`. The default zlib + svb-zd encoding is pod5/blue-crab compatible.
  - Keeps the UUID read IDs and MinKNOW run metadata from `generate --platform ont` as read-group attributes and ONT auxiliary fields. Other reads get version-5 UUIDs and run metadata derived from the seed.
  - Writes `truth.fa`, the sequence each signal was synthesized from (optionally error-free via `--truth`), for `scripts/acceptance/dorado_identity.sh`.
  - Writes a manifest with `signal` and `truth` outputs and a `signal` section recording the profile, pore model and inputs (each by name and sha256).
  - Reproducible per `--seed`, with byte-identical output for any `--workers`.
- `scripts/acceptance/README.md`: a guide to the acceptance scripts, covering required tools, commands, pass criteria and the issue each one closes.
- Acceptance scripts for external tools (run by the user):
  - `scripts/acceptance/transcriptome_bambu.sh`: Pychopper → minimap2 → Bambu (#13)
  - `dorado_identity.sh` (#14)
  - `slow5_validate.sh` (#15)
  - `pycoqc.sh` (#16)

### Changed
- **BREAKING:** the `quality_scores` steganography layer requires an encryption key and refuses to run without one, unless `plaintext: true` is set. Generation checks the key before writing anything (#3).
- `Verifier.Verify` returns a `VerifyResult` (`Found`, `Fingerprint`, `Encrypted`) (#3).
- `configs/dev/config.json` sets `plaintext: true`.
- `fingerprinting.NewVerifier` returns `(Verifier, error)`: a stegano-backed verifier, or an error in builds without stegano. `Verifier.ValidateFile` is removed (#2).
- A phantom config that enables validation without listing tests runs the built-in suite (#2).
- Quality-score fingerprinting is now controlled by the `quality_scores` entry in `steganography_layers`; enabling fingerprinting without that layer only tags read IDs (#1).
- When `quality_scores` is requested, generation fails instead of writing unmarked files:
  - without the stegano library (`CGO_ENABLED=0` or release builds), before any file is written
  - when a file is too small to hold the fingerprint; the file is removed
  - for `generate --stdout`, which cannot carry the fingerprint (#1)
- **BREAKING:** read generation uses seeded math/rand/v2 PCG streams instead of crypto/rand; output formats are unchanged (#17).
- File and streamed output share one read pipeline; Illumina headers, file names and qualities are unchanged (#17).
- HMM model messages go to stderr, so `generate --stdout` emits clean FASTQ.
- `--variants` or `--region` without `--stdout` is an error instead of being ignored.
- Go toolchain pinned to go1.26.9 (`toolchain` directive): go1.24.4 had 39 reachable standard-library vulnerabilities; the `go` directive stays 1.24.4 (#9).
- `run_e2e_tests` runs an ML calibration (1000 train and 1000 holdout reads per class): null accuracy with its 4σ band around 0.5, plus a GC-skew positive control that must exceed 0.9. Failed platforms are reported and the command exits non-zero (#7).
- `stream_vcf -target` defaults to 50.0, the neutral point of its k-mer diversity heuristic (#7).
- The e2e benchmark enforces absolute throughput, latency and CPU thresholds only with `PHANTOM_PERF_STRICT=1`, since they depend on the machine and its load (#7).
- `run_workflow_tests` and the workflow integration tests run Cromwell, Nextflow and Snakemake for real and pass a workflow only when its outputs check out; missing engines are reported as skipped (#18).
- `deploy/production/README.md` documents only the container image and real commands (#4).
- **BREAKING (paths):** 59 one-off programs moved from `cmd/<name>` to `cmd/experiments/<name>`; build them with `go build ./cmd/experiments/<name>`. Only the `phantom-science` CLI, `cmd/run_e2e_tests` and `cmd/run_workflow_tests` stay where they were (#19).
- **BREAKING:** a YAML config with no recognised settings is now an error instead of loading as all zeros; flat YAML configs use the JSON key names; non-ONT v2 templates (PacBio, Element, MGI) fail with an explicit error (#12).
- `phantom-science validate` reports variable read lengths (count, min, max, mean, N50) instead of failing on them; after generation, lengths are checked against the configured distribution (#10).
- With a read-length distribution, an indel variant changes the read length by exactly the indel size (#10).
- `ont_promethion24.yaml`: 2675 channels, 400 b/s, and error rates and SUP accuracy (0.974) consistent with the generator's tier table (#12).
- With an HMM model, each output file uses its own model instance, so a file generated alone matches the same file in a full run (#16).
- `Generate` writes through a hidden spool directory in the output directory and finishes by writing the manifest (#16).
- Added the github.com/klauspost/compress v1.19.2 dependency, for zstd in BLOW5 (#15).
- Documentation audit (#20):
  - The README, `docs/`, CLI help, config files, the Cromwell workflow and the Go doc comments now describe what the code does.
  - Compliance, "production-ready", "indistinguishable" and unbenchmarked performance claims are removed. Stubs and heuristics are named as such.
  - Remaining work is tracked in #22–#27.
- Sample configs (#20):
  - `configs/phantom/v1.0/enterprise-settings.yaml` keeps only the keys the code reads, with valid validation test names. It previously listed `hardy_weinberg_equilibrium`, which the framework rejects.
  - `configs/dev/*.json` drop keys the loader ignores.
  - The `sequencers/*.yaml` templates drop the descriptive `steganography`, `workflows` and `validation` sections.
- Output strings that presented fixed values as results are relabelled, for example the benchmark report's fixed per-platform figures and the TUI's display-only embedding strategy (#20).
- `examples/enterprise_fingerprinting.go` demonstrates encrypted, per-file fingerprinting with a key and verification, and its tests cover the failure cases (#20).
- **BREAKING:** codon-usage ORF and `CodonChange` coordinates are forward-strand, and `Strand` is `"+"`/`"-"` (was `"0"`/`"1"`) (#20).
- An unknown chromosome in VCF genomic context is now an error instead of returning generated bases (#20).
- **BREAKING:** validation results never claim regulatory readiness (#20).
  - `regulatory_ready` is always false. When regulatory settings are present, the summary says regulatory readiness was not assessed.
  - `academic_ready` requires every test to pass and `peer_review_ready`.
  - `compliance_level` is `none`, `tests_passed` or `academic`.
- `scripts/release.sh X.Y.Z` prepares a release for this changelog layout (#20).
  - It moves the [Unreleased] entries, updates the compare links, VERSION and `cmd/root.go`, and runs `validate-changelog` and `check-version`.
  - `--dry-run` prints the diff. It commits, tags and pushes only with `--commit`, `--tag` and `--push`.
- Genomics-tool integration tests skip when a tool is missing and fail when an installed tool fails. They no longer substitute mock results (#20).
- `make validate-configs` uses a repository `.yamllint`, counts every error instead of stopping at the first, and loads the shipped sequencer configs (#20).

### Removed
- Unused "business" Prometheus metrics in `internal/monitoring` (`phantom_customers_active`, `phantom_datasets_processed_total`, `phantom_revenue_generated_total`, `phantom_sla_compliance_percent`, `phantom_customer_satisfaction_score`). Nothing recorded values to them.
- Rust pre-commit hooks and Makefile steps for the removed `crypto-engine/` crate.
- `.github/workflows/enterprise-ci.yml`, which could not pass (#9), and `deploy/production/docker/Dockerfile.enterprise`, which could not build (#4).
- The retired "~50.3%" accuracy target and its grading (#7).
- "mock output" workflow results, always-true engine availability, forced `success = true` and hardcoded workflow metrics (#18).
- `docs/TUI_DESIGN.md`, which described an unbuilt design (#20).
- Configs that failed to load or silently loaded as empty: `configs/sequencer/novaseq-6000.json`, `configs/phantom/enterprise-settings.json`, `configs/phantom/volume-testing.json`, `configs/phantom/v1.0/volume-testing.yaml` and `sample_config.json` (#20).
- The unread `-validate` flag of `cmd/experiments/simulate_disease` (#20).

### Fixed
- `--command verify` printed "Verification completed" without checking anything, and `NewVerifier` returned a mock that reported every file as verified (#2).
- Validation never saw any data:
  - `--command validate` and generation's built-in validation passed `nil` to the validation framework. With no tests configured this reported success, and with tests configured every test failed with "invalid data type".
  - `--command validate` also returned success when validation failed.
  - Generation now validates the files it wrote, and running zero tests no longer counts as a pass (#2).
- Errors from subcommands were printed twice.
- Generated FASTQ files contained no steganographic fingerprint (#1):
  - The generator passed each read's quality string to the fingerprinting engine, which rejected it as not FASTQ and far too small, and the error was discarded.
  - Each finished file is now fingerprinted once with stegano's streaming `EmbedFile`, with one fingerprint per run, and the file keeps its permissions.
  - New `fingerprinting.FileFingerprinter` interface (`EmbedInFASTQFile`, `ExtractFromFASTQFile`).
- Fingerprinting settings never reached the generator from a phantom config (`-p`) or from a sequencer config's `enterprise.fingerprinting` section; only a top-level `fingerprinting` section in the sequencer config was read. `SequencerConfig.ResolveFingerprinting` now applies them for the root command, `generate` and the TUI. `generate` previously ignored `-p` entirely (#1).
- FASTQ write and close errors were ignored.
- `make build` failed with "cannot write multiple packages to non-directory"; it now builds `bin/phantom-science` from the main package. `make build-all` now runs `make stegano` and then `make build`.
- The README's install instructions pointed at a release download that does not exist. They now use `CGO_ENABLED=0 go install` for a pure-Go build, or `make stegano && make build` for fingerprinting.
- Variant allele draws are exact: Freq=1.0 gave REF in 1 of 256 reads, and every VAF was quantised to 1/256 (#17).
- Several variants in one read are applied right to left, so an earlier indel no longer shifts later variants; overlapping variants are skipped and counted (#17).
- Reads with deletions are extended from generated bases instead of padded with `N`, in the engine and in clinical haplotype reads (#17).
- `generate --stdout --variants` injects VCF variants at their coordinates instead of at the first REF match.
- Clinical scenarios are reproducible from the seed, and homozygous variants have VAF exactly 1.0 (#17).
- The `generate` subcommand did not validate its output when the phantom config enabled validation (#2).
- `NewPopulationPanel` ignored the population name, so every population was the same model. Panels now use per-population presets, and `LoadFromSimulation` builds variants, frequencies and genotypes from one seeded simulation (#5).
- Coalescent demography: bottlenecks ignored their duration, expansions were applied backwards in time, there was no exponential growth, and coalescence used a haploid rate (E[T2] = N instead of 2N). Tajima's D used the wrong variance (#5).
- The training pipeline uses the presets instead of hardcoded events older than the coalescent's TMRCA (#5).
- The cross-population F_ST test compared panels with no shared sites (≈0.33 for any pair). It now uses joint panels and Weir–Cockerham F_ST, checks literature ranges and a same-population null (#6).
- `WriteBAM` wrote a two-line SAM header stub; it now writes a real BAM via `samtools view -b`, or returns `ErrBAMUnsupported` (#18).
- `run_e2e_tests` silently skipped platforms whose generation or training failed (#7).
- `stream_vcf` printed "NOT ACHIEVED" in its summary regardless of the result (#7).
- `go vet` lock-copy findings in `internal/gpu` (#8).
- `HomopolymerErrorModel` chose error types in random map order, so results were not reproducible from the seed (#11).
- `HomopolymerErrorModel.SimulateErrors` applied each edit at the original position in the already-edited sequence, so after an indel later edits landed in the wrong place and long reads panicked with an index out of range (#21).
- `scripts/release.sh` built the nonexistent `./cmd/phantom-science`; `Makefile.memory`, `Makefile.reference` and `Makefile.streaming` passed `cmd/<name>` without `./`, which `go build` reads as a standard-library path (#19).
- `.gitignore` entries matched directories as well as root binaries.
- `read_length_consistency` counted a trailing CR in CRLF files (#10).
- The Metal GPU backend's Objective-C compiled on Linux CGO builds; it is now macOS-only (#9).
- In paired-end file output with a read-length distribution, R1 and R2 mates had different lengths; they now share the sampled length, and fixed-length output is unchanged (#16).
- Coalescent θ_π was half of Tajima's estimator (Σf(1−f) instead of Σ2f(1−f)). This biased ThetaPi, Tajima's D (mean −2 under neutrality) and Fay–Wu H low. Site-frequency binning also put sites in the wrong bin (truncation instead of rounding) (#20).
- Mutational-signature contributions were always 0, because substitution keys ("ACA>ATA") were compared with context keys ("ACA"). Signatures are now compared by reference-context distribution on the pyrimidine strand (#20).
- Codon bias (#20):
  - The default codon-usage table was never loaded, giving NaN probabilities and a CAI of 0.
  - Reverse-strand ORFs were edited at reverse-complement offsets on the forward sequence. Edits are now synonymous on both strands.
  - Seeded runs are now reproducible.
- `getDnDsInformation` returned a different gene class and dN/dS per call, depending on map iteration order (#20).
- `SimpleReferenceGenome` matched FASTA headers by substring, so `chr1` also collected `chr10`–`chr19` (#20).
- `ReferenceManager.OptimizeCache` could deadlock against a concurrent writer (recursive RLock). The request and cache counters are now race-free (#20).
- `LazyReferenceLoader` returned generated bases instead of reading the reference. Regions are now read from the FASTA (using `.fai` when present), so chromosomes with equal-length names no longer share sequence (#20).
- The Metal `extract_kmers_small_k` kernel declared 256 KB of threadgroup memory, above the 32 KB limit. Its pipeline failed to build, and with it all Metal setup. It now uses 16 KB, and GPU counts match the CPU for k=3–8 (#20).
- `cmd/experiments` (#20):
  - fixed a data race in `population_specific_training`
  - fixed a panic in `quick_validation` with fewer than five chromosomes
  - `sequence_classifier` now returns a deterministic population instead of a random one
- The Cromwell workflow's validation task hit SIGPIPE under `pipefail`, and `continueOnReturnCode 141` hid it, so the report stopped after the first file (#20).
- `generate --stdout` with an inaccessible `hmm_model_path` wrote a warning line into the FASTQ stream. Config-loader diagnostics now go to stderr (#20).
- `make version` did nothing on macOS, because the VERSION file satisfied the target. All Makefile targets are now `.PHONY` (#20).
- `scripts/ci-status-monitor.sh` printed "null" as every workflow name (#20).
- e2e `calculateVariance` returned the standard deviation (#20).

### Security
- Path validation (`ValidateFilePath`, `SecureWriteFile`, `SecureFileCreate`, `SecureMkdirAll`) checks containment by path component on symlink-resolved paths. Base `/data` no longer admits `/data2/x`, and a symlink inside the base cannot escape it (#20).
- Ecosystem validator reports no longer contain cloud credentials: `CloudConfig.Credentials` is never serialized (#20).
- `GenerateAuthenticFASTQFile` fails closed. If the fingerprint cannot be generated or embedded, the error is returned and the file is removed. Quality-score fingerprints are now actually embedded, one per file, when the `quality_scores` layer is configured; previously each read's quality string was rejected as too small (#20).

## [0.7.0] - 2026-10-17

### Changed
- **BREAKING: Go module path is now `github.com/scttfrdmn/phantom-science`** (was `github.com/phantom-science/phantom-science`), matching the repository so that `go install` and `go get` work.
- **Relicensed under the Apache License 2.0** (see `LICENSE` and `NOTICE`); copyright notices now name Scott Friedman.
- **BREAKING: stegano upgraded to v0.8.0**, consumed through the official Go module `github.com/scttfrdmn/stegano/go`. stegano 0.6.0 changed the payload wire format (unchanged since), so fingerprints embedded with earlier versions can no longer be extracted.
- `internal/fingerprinting` now has a single `SteganoEngine`. It replaces the hand-written CGO bridge (which still targeted the stegano v0.1.1 C API) and the six version-labelled engines (`SteganoV0_1_1` … `SteganoV0_5_1`, including a nonexistent "v0.34.0"), along with their config types and the `NewWithConfig` / `NewV0_*` constructors. `New`, `NewLegacy`, `NewVerifier`, `Engine` and `SAMFingerprintingEngine` are unchanged.
- SAM fingerprints use stegano's `auxiliary` strategy (a `zs:Z:` tag) instead of quality scores, so sequences and qualities in SAM output are untouched.
- The vendored `stegano/` source tree (0.3.2) is removed. `make stegano` (`scripts/build-stegano.sh`) builds the library version pinned in `go.mod` into `.stegano/`, and make targets set `CGO_LDFLAGS` to link it. CGO builds previously failed to link.

### Removed
- Business, strategy, progress-report and planning documents, and all of `docs/` except `SCIENTIFIC_VALIDATION.md`, `TUI_DESIGN.md`, `VERSIONING_AND_CI.md` and `development/DEVELOPMENT.md`.
- Committed build outputs and generated data:
  - 23 compiled binaries at the repository root, plus `examples/examples`
  - the `phantom_science_env/` Python virtualenv
  - benchmark, workflow and validation reports
  - the expert-validation packages
- Redistributed third-party ADMIXTURE binaries (`genomics_tools/dist`); `install_genomics_tools.sh` installs them.
- The unused `crypto-engine/` Rust crate, superseded by stegano, and obsolete bootstrap and monitoring scripts.

### Fixed
- `EmbedSAMRecords` leaked a C string on every call.
- `RunBenchmark` reported CPU time *available* to the process (GOMAXPROCS × wall time) as CPU usage, giving values of 600–2,200%. It now reports process CPU time as a share of machine capacity, from 0 to 100%.
- The `VERSION` file said 0.1.0 while the binary reported 0.6.3, so `make sync-version` would have downgraded the version.
- Test suite:
  - The end-to-end indistinguishability test compared synthetic data with a copy of itself. It now runs a null calibration on independent draws plus a positive control.
  - A GPU backend test failed on every non-macOS CI run.
  - A population test was flaky and tested nothing.
  - The stegano engine tests did not compile without CGO.

### Security
- Sample `license_key` values in `configs/phantom/` are replaced with `REPLACE_WITH_LICENSE_KEY` placeholders.

## [0.6.3] - 2026-03-12

### Added
- **`scenario` subcommand** (`phantom-science scenario --spec <yaml> [--population CEU]`): end-to-end clinical scenario generation that maps HPO phenotype terms to a pathogenic variant, plants it at the exact genomic locus with the expected VAF, and writes a machine-readable ground truth manifest
- **`internal/genomics/clinical` package**: full clinical scenario pipeline
  - `ClinicalScenario` YAML types with `LoadScenario`
  - `GroundTruthManifest` JSON types with `WriteManifest`
  - `ResolveHPO` — deterministic catalog (GLUT1/SLC2A1, PKU/PAH, CF/CFTR) with ClinVar fallback
  - `TrioHaplotypes` + `GenerateTrioHaplotypes` — Mendelian recombination via Poisson crossover model
  - `ScenarioGenerator.Run` — orchestrates HPO resolution, 50 kb windowed region, per-member FASTQ generation, and manifest writing
- **Coordinate-aware variant injection** in `GenerateToWriter`: when `GenerateOpts.RefRegion` is set, each read is assigned a random genomic `readStart` and `injectAtPosition` forces the variant locus to REF or ALT (exact VAF = Freq), replacing the legacy `bytes.Index` scatter approach
- **`VariantRecord.Chromosome` / `VariantRecord.Position`** (1-based VCF): preserved through `loadVariantsVCF` and used by the coordinate-aware injection path; legacy position-blind path unchanged
- **`GenomicRegion`** struct: half-open 0-based `[Start, End)` interval; read start positions encoded in FASTQ tile-coordinate fields for downstream recovery
- **`Engine.GenerateRawSequence`**: exported wrapper enabling external packages to build custom per-read loops (e.g. haplotype-aware generation) on top of the HMM/crypto-rand backend
- **Statistical correctness tests** (`vaf_test.go`): position accuracy (VAF ≈ 0.5 ± 0.07), no false-positive injections, de novo trio isolation, Mendelian crossover statistics, binomial VAF distribution across 20 independent trials

## [0.6.2] - 2026-03-07

### Fixed
- **Wrong standard deviation** in `cmd/test_population_structure_validation`: `diversityStd` was computed as `variance²` instead of `sqrt(variance)`, making the coefficient of variation ~125× too small (#129)
- **Division by zero** in `authenticity_processor.go` `GetAuthenticityResults`: k-mer complexity guard checked `len(kmerProfiles) > 0` but not `totalKmers > 0`; profiles with all-zero `TotalCount` caused a panic (#127)
- **Division by zero** in `cmd/validate_authenticity` `calculateBiologicalMetrics`: `GCContent` and `ATContent` divided by `totalBases` with no zero guard; panicked on nil or all-empty sequences (#128)
- **TUI tab navigation** in `internal/tui/model.go`: Tab/Shift+Tab used modulo 5 for 6 sections, making `SectionActions` unreachable via keyboard (#126)
- **FASTA parser panic** in `fasta_parser.go`: `strings.Fields(line[1:])[0]` panicked on empty or whitespace-only FASTA headers; byte-offset tracking also advanced incorrectly on skip (#125)
- **Nucleotide diversity ranges inverted** in `bridge.go`: YRI and CEU ranges were swapped, contradicting population genetics literature (YRI > CHB > CEU per 1000 Genomes Phase 3) (#122)
- **Division by zero** in `indistinguishability_tester.go` `calculateSequenceStatistics`: mean length and GC content divided by zero when sequences slice or total length was empty (#123)
- **Division by zero** in `homopolymer_errors.go` `calculateErrorStatistics`: `AvgRunLength` divided by zero when `Errors` slice was empty (#124)

## [0.6.1] - 2026-03-06

### Added
- **`generate` subcommand** (`phantom-science generate --stdout --variants <vcf> --sample-id <id>`): streams FASTQ to stdout for zero-local-storage pipelines; `--variants` injects controlled variants at specified allele frequencies; `--sample-id` appends `RG:Z:<id>` to every read header for Queryabl BAMQ integration (#115)

### Fixed
- **Integer overflow** in `cpg_depletion.go`: three sites (`extendCpGIsland`, `calculateCpGRatio`, `AnalyzeSequence`) promoted `gCount*cCount` to `float64` before multiplication, preventing silent overflow on 32-bit platforms (#119, #121)
- **Division by zero** in `homopolymer_errors.go` `calculateErrorStatistics`: `ErrorRate` now guarded when `OriginalSequence` is empty (#120)
- **Division by zero** in `advanced_phylogenetic.go` `analyzeSubstitutionPatterns`: pure-transition sequences (no transversions) no longer produce `+Inf` tsRatio (#117)
- **Division by zero** in `platform_error_signatures.go` `generateLinearDecay`: `length==1` now returns `{startRate}` instead of `NaN` (#118)
- **Inf/NaN noise in DPGAN** via `privacy_preserving_genetics.go` `AllocateBudget`: `DifferentialPrivacyEpsilon ≤ 0` now returns an error before dividing sensitivity by epsilon (#116)
- **Context cancellation gap** in `timing/simulator.go` paired-end R2: ticker receive now wrapped in `select` to honour `ctx.Done()` (#114)
- **False validation pass** in `cohort_realism.go` `validateCohortRealism`: empty patient slice no longer returns a passing score (#113)
- **TajimaD/SFS guards**: `ComputeSiteFrequencySpectrum` with `sampleSize < 2` and TajimaD variance guard for small sample sizes (#111, #112)
- **Statistical formula fixes**: sample std dev Bessel correction, quality score standard error formula (#109, #110)
- **Silent JSON marshal errors** in publication workflow; wrong quality SE formula (#107, #108)
- **Validation always-pass**: `AggregateResults` now requires actual evidence before passing (#106)
- **NaN in frequency tables** and negative `poissonRandom` return (#104, #105)
- **Homopolymer `+Inf`** division sites and `AfricanPopulationEnhancer` RNG seed (#100, #101)
- **Double Phred+33 encoding** and `calculateGCContent` divide-by-zero (#98, #99)
- **Credential fields**: additional `json:"-" yaml:"-"` tags across monitoring, expert orchestrator, and training configs (#95–#97)
- **Bessel's correction** applied consistently in `assessSignatureConsistency` and `calculateVariance` (#93–#94)
- **Real implementations** replacing random-noise stubs in adversarial defense, GAN discriminator, fingerprint obfuscation, and advanced validation (#82–#92)

---

## [0.6.0] - 2026-03-01

### Added
- **PubMed/ORCID/CrossRef/InstitutionAPI HTTP clients** (`internal/genomics/validation`): real network calls with httptest-backed test suite
- **Real system metric collection**: platform-specific files for Linux (`/proc/stat`, `/proc/meminfo`, `/proc/loadavg`, `syscall.Statfs`), Darwin (`unix.SysctlRaw` + `vm_stat` + `sysctl vm.loadavg` + `unix.Statfs`), and stub zeros for other platforms
- **SMTP email sending** in `ExpertValidationOrchestrator`
- **Training validation methods**: JS-divergence, timing, memory, and scalability checks
- **Goroutine lifecycle management**: `ctx`/`wg`/`Shutdown()` in `ExpertValidationOrchestrator`

### Fixed
- Credential fields now carry `json:"-" yaml:"-"` tags (`SMTPPassword`, `PubMedAPIKey`, `ORCIDAPIKey`, `LicenseKey`, `SMTPConfig.Password`) to prevent accidental serialization
- `io/ioutil` deprecation: replaced with `os.*`/`io.*` equivalents across validation and diseases packages
- Directory creation uses `security.SecureMkdirAll` to prevent path-traversal in user-supplied paths

---

## [0.5.0] - 2026-02-28

### Added
- **`train` subcommand** (`phantom-science train --vcf <file> --out <model.hmm.json>`): streams VCF in 100 KB adaptive chunks or accumulates sequences for kmer mode
- **Engine HMM integration**: `Engine.hmmModel` field; `resolveModelPath()` (explicit > population+dir > empty); silent `crypto/rand` fallback on load failure; HMM-sourced Phred quality scores (0–41)
- **CLI flags**: `--hmm-model-path`, `--population`, `--model-dir` as persistent root flags overriding config-file values
- **TUI** exposes `hmmModelPath` and `population` fields; `updateConfigFromUI()` returns updated model
- **Training pipeline DI hooks**: `genomeLoader`, `dataLoader`, `paramsLoader` in `HMMTrainer`/`QualityTrainer`/`PopulationTrainer`; `ModelCheckpointer` fully tested

---

## [0.4.0] - 2026-02-27

### Added
- **HMM model serialization**: `Save`/`Load` for `HMMKmerModel` and `AdaptiveHMMModel` via `ModelEnvelope` JSON envelope (`Format`, `Version`, `ModelType`, `SerializedAt`, `Population`, `Data`)
- **`LoadModel(path)`**: unified entry point that peeks `ModelEnvelope.ModelType` to dispatch to the correct loader
- **Pre-flight config validation**: `warnIfHMMModelInvalid` checks accessibility of configured HMM model paths at startup

---

## [0.3.0] - 2026-01-15

### Added
- Validation export suite: `ValidationExporter` writes JSON/CSV results for downstream analysis
- Wasserstein distance authenticity metric added to statistical validation

---

## [0.2.0] - 2025-12-01

### Added
- **Stegano v0.5.1 integration** (PR #6): ChaCha20-Poly1305 encryption, SAM fingerprint embedding via `EmbedInSAMRecords`/`ExtractFromSAMRecords`, FITS and DICOM format support, ROC/AUC validation, WebAssembly bindings
- `SAMFingerprintingEngine` interface with `Xs:Z:` auxiliary-data embedding
- Engine factory updated to try v0.5.1 first, falling back through older versions

---

## [0.1.0] - 2025-07-13

### Added
- Interactive terminal UI (Bubble Tea): sequencer selection (NovaSeq 6000, NextSeq 2000, MiSeq), sample-sheet CSV import/export, live progress monitoring, and time-compression controls (1×, 10×, 100×, 1000×).
- Sequencer run simulation: stage-based timing (initialisation, cluster generation, sequencing, base calling) with progressive FASTQ file generation, Illumina file naming, paired-end R1/R2 output and quality-score decay.
- Sequencer configurations for PacBio Revio, ONT PromethION 24, MGI DNBSEQ-T20×2 and Element AVITI alongside the Illumina models.
- Cobra-based CLI with separate sequencer and enterprise configuration files (YAML or JSON, v1.0 schema).
- Steganographic fingerprinting through the stegano library over CGO, with read-ID tagging and a pure-Go legacy fallback.
- Prometheus metrics and alerting (`internal/monitoring`) and security utilities (`internal/security`).

### Changed
- The CLI moved from the standard `flag` package to cobra.

### Security
- Sequence generation uses `crypto/rand` (CWE-338).
- FFI size conversions are checked for integer overflow (CWE-190).
- File paths are validated against traversal (CWE-22).
- HTTP servers set read-header, write and idle timeouts.
- Created files use mode 0600 and directories 0750.

## [0.1.0-mvp] - 2025-07-02

### Added
- Basic FASTQ file generation with a flag-based command-line interface and sequencer configuration files.

[Unreleased]: https://github.com/scttfrdmn/phantom-science/compare/v0.18.0...HEAD
[0.18.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.17.0...v0.18.0
[0.17.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.16.0...v0.17.0
[0.16.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.15.0...v0.16.0
[0.15.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.14.0...v0.15.0
[0.14.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.13.0...v0.14.0
[0.13.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.12.0...v0.13.0
[0.12.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.10.2...v0.11.0
[0.10.2]: https://github.com/scttfrdmn/phantom-science/compare/v0.10.1...v0.10.2
[0.10.1]: https://github.com/scttfrdmn/phantom-science/compare/v0.10.0...v0.10.1
[0.10.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/scttfrdmn/phantom-science/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/scttfrdmn/phantom-science/releases/tag/v0.7.0
