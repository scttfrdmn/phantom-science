package cmd

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/scttfrdmn/phantom-science/internal/cli"
	"github.com/scttfrdmn/phantom-science/internal/genomics"
	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
	"github.com/scttfrdmn/phantom-science/internal/storage/s3sink"
	"github.com/scttfrdmn/phantom-science/pkg/types"
	"github.com/spf13/cobra"
	"github.com/spf13/pflag"
)

var generateCmd = &cobra.Command{
	Use:   "generate",
	Short: "Generate synthetic FASTQ reads, optionally streaming to stdout",
	Long: `Generate synthetic FASTQ reads from a sequencer config (--config; see configs/).

Bases come from an HMM model when one is configured (--hmm-model-path, hmm_model_path,
or --model-dir with --population; train one with the train subcommand) and are
otherwise uniform random. Without --stdout, reads are written to output_dir from the
config (or --output). With --stdout, reads are streamed to stdout (paired-end mates
interleaved) for piping into another tool:

  phantom-science generate --config configs/sequencer/simple-run.json --stdout \
    --total-reads 1000 --variants controlled.vcf --sample-id tumor > tumor.fastq

(controlled.vcf is your own VCF.)

--reference genome.fa samples every read (paired-end: every fragment) from a reference
genome, uniformly over its A/C/G/T positions and on either strand, so the reads align
back to it. The FASTA must be uncompressed (gunzip or bgzip -d it); a samtools faidx
.fai next to it is used when present. --region chr:start-end (1-based, inclusive) or
--region chr22 restricts sampling to that part, and only that part is loaded: a whole
GRCh38 takes about 3 GB of memory, a 1 Mb region about 1 MB. File output then also
writes a <name>.truth.tsv per batch (read name, contig, 0-based fragment start, strand,
fragment length), listed in the manifest with role "truth". --reference cannot be
combined with an HMM model.

With the whole --reference sampled (no --region) and a chrX in it, the reads are those of
a sample (#48): --sex female (the default; sample.sex) has two copies of chrX and none of
chrY, --sex male one of each, against two of every other contig, and the sample has
--mito-copies mitochondrial DNA copies per cell (sample.mito_copies; default 581, fitted
to NovaSeq 6000 runs) from the reference's chrM, or from the built-in rCRS (NC_012920.1)
added as chrM. --sex none samples every contig by its length, as releases before 0.19.0
did. With --variants-sample, the sex is the VCF sample's when its genotypes outside the
pseudoautosomal regions show it (haploid calls: male; heterozygous chrX: female), and a
male sample's genotypes on chrX and chrY outside them are planted from haplotype 1.

--variants (variants_path) plants known variants at their allele frequencies (AF= from
INFO; default 0.5), in file and --stdout output alike: each read (paired-end: each
fragment, so both mates) carries a variant's ALT with probability AF. Every ALT of a
multi-allelic record is used with its own AF; the ALTs at one position are one draw, and a
variant inside a longer REF keeps its AF too, never on the same fragment as the longer
one. With --reference, variants with a
CHROM/POS are applied in reference coordinates to every fragment that covers them; a
variant whose REF does not match the reference is skipped and counted in one warning
(--strict-ref makes it an error, before anything is written). ALTs that are not, or whose
REF is not, a sequence of A, C, G, T and N (symbolic alleles such as <DEL>, breakends, *)
are skipped the same way. Without --reference,
variants with a CHROM/POS are written at their exact coordinates: reads are placed in
--region chr:start-end (1-based, inclusive; variants_region), or, without --region, in the
span of the variants plus one read length on each side (all variants must then be on one
chromosome); read bases are then generated per read, not copied from a reference genome,
so an aligner will not place the reads at these coordinates in a real reference.
File output also writes a <name>.variants.tsv per batch (read name, CHROM, POS, ID, REF,
ALT, the allele the read or fragment carries, its offset), listed in the manifest with
role "truth"; the manifest records the VCF by name, size and sha256, and "verify
--manifest" needs the same VCF (--variants) to regenerate the run.
--variants-sample NAME (variants_sample) plants the phased genotype of one VCF sample
instead of drawing variants at their AF: each read (paired-end: each fragment) comes from
haplotype 1 or 2 with probability 1/2 and carries that haplotype's alleles (GT "0|1": ALT
on haplotype 2 only; "1|1": always ALT). Only the ALTs the sample carries are kept, and an
unphased heterozygous genotype ("0/1") is an error. The variants table gains the genotype
and the haplotype. For a diploid genome at depth D, --total-bases is D × the haploid
reference length, as without it.
--sample-id appends RG:Z:<id> to every read header; bwa mem -C copies this into the SAM RG tag.

Read names are Illumina 1.8+ (<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>):
instrument_id, run_id and flowcell_id from the config when set (a run_id that is a run
folder name, YYMMDD_<instrument>_<run>_<flow cell>, gives the others), else NovaSeq 6000
values derived from the seed; the lane (default 1); and a well of its own for every read
(pair) on the tiles of flow_cell_type (SP, S1, S2 or S4; default S4), in the measured
NovaSeq 6000 well positions. Names carry no read positions: reads placed on a --reference
or --region have them in the truth table (with --stdout: --truth FILE).

--seed makes a run reproducible: the same seed and config give byte-identical output.
Without --seed a random seed is drawn and logged to stderr. Diagnostics always go to
stderr, so --stdout output is clean FASTQ.

With fingerprinting enabled (a phantom config, -p, or the config's fingerprinting
section) the seed is derived from the fingerprint key, the customer ID and the
--dataset-id, with --seed (or a drawn, logged value) as the salt; the output is an
ordinary run with that seed, unchanged by the fingerprint. "phantom-science verify
--manifest" attributes files to the run with the key.

Output size and scale (file output):
  --total-bases 140G   write files until the target is met (within one read of it)
  --total-reads N      exactly N reads (read pairs for paired-end); last file partial
  --flow-cells 2       independent runs in per-flow-cell subdirectories, seed-derived IDs
  --workers 8          generate 8 files in parallel; output is identical for any count
  --output s3://bucket/prefix/   spool, finalize and multipart-upload each file
max_output_gb / max_output_tb in the config cap the bases of each flow cell. Every run
writes phantom-manifest.json (seed, sanitized config, size and sha256 of every output).`,
	RunE: func(cmd *cobra.Command, args []string) error {
		return runGenerate(cmd, os.Stdout)
	},
}

func init() {
	rootCmd.AddCommand(generateCmd)
	generateCmd.SilenceUsage = true
	f := generateCmd.Flags()
	f.Bool("stdout", false, "Stream FASTQ reads to stdout instead of writing files")
	f.String("truth", "", "With --stdout: write the truth table of reads placed on a --reference or --region to this file (file output writes one per batch)")
	f.String("variants", "", "VCF file of variants to plant at their AF (plain or .gz; variants_path)")
	f.String("sample-id", "", "Sample ID; appends RG:Z:<id> to each read header (use with BWA -C)")
	f.String("region", "", "With --reference: sample reads only from chr:start-end (1-based, inclusive) or a whole contig. Without: place reads in chr:start-end for positioned variants (variants_region)")
	f.String("reference", "", "Sample reads from this uncompressed reference FASTA (reference_path)")
	f.String("variants-sample", "", "Plant this VCF sample's phased genotype from --variants (variants_sample): each read or fragment comes from one of its two haplotypes")
	f.String("sex", "", "Sex of the sample sampled from a whole --reference with a chrX: female (default: two chrX, no chrY), male (one of each) or none (every contig by its length, as before 0.19.0)")
	f.Int("mito-copies", 0, "Mitochondrial DNA copies per cell of the sample (default 581; 0 for none), with --sex female or male")
	f.Bool("strict-ref", false, "Fail when a --variants REF does not match the --reference, or a REF or ALT is not a sequence (symbolic, breakend, *) (default: skip and warn)")
	// --config here shadows the persistent root flag so it shows in the subcommand help.
	f.String("config", "", "Sequencer configuration file path")

	f.Uint64("seed", 0, "Random seed for reproducible output (0 or unset: draw one and log it to stderr)")
	f.String("dataset-id", "", "Dataset ID (dataset_id); with fingerprinting it names the dataset the keyed seed is derived for")
	f.String("platform", "", "Sequencing platform: illumina (default) or ont")
	f.String("read-length-dist", "", "Read-length distribution: fixed (default), lognormal, gamma or empirical")
	f.Int("read-length-n50", 0, "Read-length N50 for the lognormal distribution")
	f.Int("read-length-median", 0, "Median read length for the lognormal distribution")
	f.Float64("read-length-mean", 0, "Mean read length")
	f.Float64("read-length-sd", 0, "Read-length standard deviation")
	f.String("basecaller-tier", "", "ONT basecaller tier for the error model: sup, hac or fast (platform ont only)")
	f.String("quality-model", "", "Illumina quality model: binned (default: a run profile fitted to a real run, see --illumina-profile; the NovaSeq 6000 profiles' bins Q2/Q11/Q25/Q37, the HiSeq X profiles' eight values, the HiSeq 2000 profiles' unbinned qualities) or linear (base_quality - cycle*quality_decay)")
	f.String("illumina-errors", "", "Illumina sequencing errors: quality (default for binned: substitutions at each quality's measured rate, Q2 as N, and indel errors at the profile's measured rates; linear: substitutions at 10^(-Q/10) only), substitutions (quality without indel errors: the output of earlier releases) or none")
	f.String("illumina-profile", "", "Illumina run profile: "+strings.Join(illumina.ProfileNames(), ", ")+" (default "+illumina.DefaultProfile+"; set explicitly, it also brings its run's insert sizes and, with --reference, its library GC bias; the hiseqx and hiseq2000 profiles have the latent quality model and none of the NovaSeq profiles' further effects)")
	f.String("illumina-gc-bias", "", "Library GC bias of paired-end fragments sampled from --reference: profile (the bias measured on the profile's run; novaseq6000-pooled and the hiseqx and hiseq2000 profiles have none) or none (uniform); default profile with --illumina-profile, none without")
	f.String("illumina-read-through", "", "Adapter read-through of paired-end reads: profile (the profile run's share of inserts shorter than the read, whose mates read on into the adapter and end in G; novaseq6000-pooled and the hiseqx and hiseq2000 profiles have none) or none; default profile with --illumina-profile, none without")
	f.String("illumina-read2-failures", "", "Read-2 failures of paired-end reads (read 2 mostly G calls): profile (the profile run's share; novaseq6000-pooled and the hiseqx and hiseq2000 profiles have none) or none; default profile with --illumina-profile, none without")
	f.String("illumina-homopolymer", "", "Loss of quality after runs of A or T: profile (default: the cycles after a run of 8 or more get more low calls, by its length and the distance from it, as in the profile's runs; the NovaSeq profiles only) or none")
	f.String("illumina-gc-quality", "", "Loss of quality of GC-rich and GC-poor reads: profile (default with the homopolymer effect: the read classes of a read without a run of A or T depend on its GC, as in the profile's runs; the NovaSeq profiles only) or none")
	f.String("illumina-channels", "", "Channel strengths of the reads' clusters: profile (default: each read draws how well the two dye channels show, as the profile run's reads differ, and its calls without a weak channel's signal get lower qualities; the NovaSeq profiles only) or none")
	f.Float64("insert-size-mean", 0, "Mean paired-end insert (fragment) size in bases (default: 455, lognormal; with --illumina-profile, the profile's measured insert sizes)")
	f.Float64("insert-size-sd", 0, "Standard deviation of the paired-end insert size (default: 100; with --illumina-profile, the profile's)")
	f.String("compress", "", "Output compression: none (default) or gzip")
	addScaleFlags(f)
	f.Int64("total-reads", 0, "Target number of reads (read pairs for paired-end) per flow cell, replacing total_batches")
	f.Int("workers", 0, "Output files generated in parallel (default 1); output is identical for any value")
	f.String("output", "", "Output directory or s3://bucket/prefix/ (overrides output_dir in the config)")
}

// addScaleFlags adds the output-size and parallelism flags shared by
// generate and bench.
func addScaleFlags(f *pflag.FlagSet) {
	f.String("total-bases", "", "Target output bases per flow cell, e.g. 140G (K/M/G/T suffixes); output stops within one read of it")
	f.Int("flow-cells", 0, "Number of independent flow-cell runs, each in its own subdirectory with seed-derived IDs")
}

// runGenerate implements the generate command, streaming to out with --stdout.
func runGenerate(cmd *cobra.Command, out io.Writer) error {
	flags := cmd.Flags()
	configPath, _ := flags.GetString("config")
	if configPath == "" {
		return fmt.Errorf("--config is required")
	}
	stdoutMode, _ := flags.GetBool("stdout")
	truthPath, _ := flags.GetString("truth")
	if truthPath != "" && !stdoutMode {
		return fmt.Errorf("--truth is for --stdout output: file output writes a <name>.truth.tsv per batch")
	}
	variantsFile, _ := flags.GetString("variants")
	sampleID, _ := flags.GetString("sample-id")
	regionFlag, _ := flags.GetString("region")

	// Persistent flags inherited from rootCmd.
	hmmModelPath, _ := cmd.InheritedFlags().GetString("hmm-model-path")
	population, _ := cmd.InheritedFlags().GetString("population")
	modelDir, _ := cmd.InheritedFlags().GetString("model-dir")

	loader := cli.NewConfigLoader(false)
	config, err := loader.LoadSequencerConfig(configPath)
	if err != nil {
		return fmt.Errorf("loading config: %w", err)
	}

	if hmmModelPath != "" {
		config.HMMModelPath = hmmModelPath
	}
	if population != "" {
		config.Population = population
	}
	if modelDir != "" {
		config.ModelDir = modelDir
	}
	if err := applyGenerateFlags(cmd, config); err != nil {
		return err
	}
	if variantsFile != "" {
		config.VariantsPath = variantsFile
	}
	// With a reference, --region restricts sampling; without one it places
	// reads for positioned variants.
	if regionFlag != "" {
		switch {
		case config.ReferencePath != "":
			config.ReferenceRegion = regionFlag
		case !stdoutMode && config.VariantsPath == "":
			return fmt.Errorf("--region without --reference places reads for positioned --variants: pass --variants, or --reference to sample from a region")
		default:
			config.VariantsRegion = regionFlag
		}
	}

	var phantomConfig *types.PhantomConfig
	if phantomPath, _ := cmd.InheritedFlags().GetString("phantom"); phantomPath != "" {
		if phantomConfig, err = loader.LoadPhantomConfig(phantomPath); err != nil {
			return fmt.Errorf("loading phantom config: %w", err)
		}
	}
	config.ResolveFingerprinting(phantomConfig)

	// The engine loads the variants (variants_path) and resolves where reads
	// are placed; a bad VCF, region or --strict-ref mismatch fails before any
	// output is written.
	engine := genomics.NewEngine(*config)
	defer engine.Close()
	engine.SetToolVersion(Version)

	if !stdoutMode {
		if err := engine.Generate(); err != nil {
			return err
		}
		if s3sink.IsURI(config.OutputDir) {
			if phantomConfig != nil {
				if _, ok := cli.EffectiveValidation(phantomConfig.Validation); ok {
					fmt.Fprintf(os.Stderr, "   [warn] validation skipped: output was uploaded to %s\n", config.OutputDir)
				}
			}
			return nil
		}
		// Validate the generated files when the phantom config enables validation.
		if phantomConfig != nil {
			if vcfg, ok := cli.EffectiveValidation(phantomConfig.Validation); ok {
				lengths, err := cli.ReadLengthValidation(*config)
				if err != nil {
					return err
				}
				return cli.ValidateFiles(out, engine.GeneratedFiles(), vcfg, lengths)
			}
		}
		return nil
	}

	opts := genomics.GenerateOpts{SampleID: sampleID}
	if truthPath != "" {
		tf, err := os.Create(truthPath) // #nosec G304 -- the user's --truth path
		if err != nil {
			return fmt.Errorf("--truth: %w", err)
		}
		defer tf.Close() // #nosec G307 -- closed explicitly on success
		opts.Truth = tf
	}
	w := bufio.NewWriterSize(out, 1<<20) // 1 MB output buffer
	if err := engine.GenerateToWriter(w, opts); err != nil {
		return err
	}
	if err := w.Flush(); err != nil {
		return err
	}
	if tf, ok := opts.Truth.(*os.File); ok {
		return tf.Close()
	}
	return nil
}

// applyGenerateFlags copies explicitly set generation flags into config.
func applyGenerateFlags(cmd *cobra.Command, config *types.SequencerConfig) error {
	flags := cmd.Flags()
	set := func(name string) bool { return flags.Changed(name) }
	if set("seed") {
		config.Seed, _ = flags.GetUint64("seed")
	}
	if set("dataset-id") {
		config.DatasetID, _ = flags.GetString("dataset-id")
	}
	if set("platform") {
		config.Platform, _ = flags.GetString("platform")
	}
	if set("read-length-dist") {
		config.ReadLengthDistribution.Dist, _ = flags.GetString("read-length-dist")
	}
	if set("read-length-n50") {
		config.ReadLengthDistribution.N50, _ = flags.GetInt("read-length-n50")
	}
	if set("read-length-median") {
		config.ReadLengthDistribution.Median, _ = flags.GetInt("read-length-median")
	}
	if set("read-length-mean") {
		config.ReadLengthDistribution.Mean, _ = flags.GetFloat64("read-length-mean")
	}
	if set("read-length-sd") {
		config.ReadLengthDistribution.SD, _ = flags.GetFloat64("read-length-sd")
	}
	if set("basecaller-tier") {
		config.ErrorModel.Tier, _ = flags.GetString("basecaller-tier")
	}
	if set("quality-model") {
		config.Illumina.QualityModel, _ = flags.GetString("quality-model")
	}
	if set("illumina-profile") {
		config.Illumina.Profile, _ = flags.GetString("illumina-profile")
	}
	if set("illumina-gc-bias") {
		config.Illumina.GCBias, _ = flags.GetString("illumina-gc-bias")
	}
	if set("illumina-read-through") {
		config.Illumina.ReadThrough, _ = flags.GetString("illumina-read-through")
	}
	if set("illumina-read2-failures") {
		config.Illumina.Read2Failures, _ = flags.GetString("illumina-read2-failures")
	}
	if set("illumina-channels") {
		config.Illumina.Channels, _ = flags.GetString("illumina-channels")
	}
	if set("illumina-homopolymer") {
		config.Illumina.Homopolymer, _ = flags.GetString("illumina-homopolymer")
	}
	if set("illumina-gc-quality") {
		config.Illumina.GCQuality, _ = flags.GetString("illumina-gc-quality")
	}
	if set("illumina-errors") {
		config.Illumina.Errors, _ = flags.GetString("illumina-errors")
	}
	if set("insert-size-mean") {
		config.Illumina.InsertSize.Mean, _ = flags.GetFloat64("insert-size-mean")
	}
	if set("insert-size-sd") {
		config.Illumina.InsertSize.SD, _ = flags.GetFloat64("insert-size-sd")
	}
	if set("compress") {
		config.Output.Compression, _ = flags.GetString("compress")
	}
	if set("total-bases") {
		s, _ := flags.GetString("total-bases")
		n, err := parseBaseCount(s)
		if err != nil {
			return fmt.Errorf("--total-bases: %w", err)
		}
		config.TotalBases = n
	}
	if set("total-reads") {
		config.TotalReads, _ = flags.GetInt64("total-reads")
	}
	if set("flow-cells") {
		config.FlowCells, _ = flags.GetInt("flow-cells")
	}
	if set("workers") {
		if n, err := flags.GetInt("workers"); err == nil {
			config.Workers = n
		}
	}
	if set("output") {
		config.OutputDir, _ = flags.GetString("output")
	}
	if set("reference") {
		config.ReferencePath, _ = flags.GetString("reference")
	}
	if set("sex") {
		config.Sample.Sex, _ = flags.GetString("sex")
	}
	if set("mito-copies") {
		n, _ := flags.GetInt("mito-copies")
		config.Sample.MitoCopies = &n
	}
	if set("strict-ref") {
		config.StrictRef, _ = flags.GetBool("strict-ref")
	}
	if set("variants-sample") {
		config.VariantsSample, _ = flags.GetString("variants-sample")
	}
	return nil
}

// parseBaseCount parses a base count with an optional K, M, G or T suffix
// (powers of 1000), e.g. "140G".
func parseBaseCount(s string) (int64, error) {
	t := strings.ToUpper(strings.TrimSpace(s))
	mult := int64(1)
	if n := len(t); n > 0 {
		switch t[n-1] {
		case 'K':
			mult = 1e3
		case 'M':
			mult = 1e6
		case 'G':
			mult = 1e9
		case 'T':
			mult = 1e12
		}
		if mult > 1 {
			t = t[:n-1]
		}
	}
	v, err := strconv.ParseFloat(t, 64)
	if err != nil || v <= 0 || v*float64(mult) > 9e18 {
		return 0, fmt.Errorf("invalid base count %q: want a positive number with an optional K, M, G or T suffix", s)
	}
	return int64(v * float64(mult)), nil
}
