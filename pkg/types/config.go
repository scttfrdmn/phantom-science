// Package types defines the configuration and result structures shared by
// the phantom-science packages: SequencerConfig (what to generate),
// PhantomConfig (fingerprinting and validation settings) and the validation
// result types.
//
// Several fields are parsed and carried through config conversion but not
// used by generation; their comments say so. They are kept so that existing
// configuration files keep loading.
package types

import (
	"fmt"
	"time"
)

// SequencerConfig describes one sequencing run to generate: instrument and
// run identity, read structure, quality model and output settings.
type SequencerConfig struct {
	// Sequencer Identity. SequencerModel is shown in the TUI and used by its
	// timing simulator; ChemistryVersion is parsed but not used by
	// generation. Illumina read names (#46) take InstrumentID, FlowCellID
	// and the run number from RunID (a run folder name,
	// YYMMDD_<instrument>_<run>_<flow cell>, gives all three), each derived
	// from the seed when unset, and their tiles from FlowCellType (a
	// NovaSeq 6000 type: SP, S1, S2 or S4, the default).
	SequencerModel   string `json:"sequencer_model"`
	FlowCellType     string `json:"flow_cell_type"`
	ChemistryVersion string `json:"chemistry_version,omitempty"`
	InstrumentID     string `json:"instrument_id"`
	RunID            string `json:"run_id"`
	FlowCellID       string `json:"flowcell_id"`

	// Basic Sequencer Parameters. BatchInterval is parsed but not used by
	// generation, which writes files as fast as it can. BaseQuality and
	// QualityDecay set the linear quality model: Illumina with
	// illumina.quality_model "linear", and ONT reads without a basecaller
	// tier. The default Illumina model (binned) does not use them.
	SampleName    string  `json:"sample_name"`
	Lane          int     `json:"lane"` // 0 or unset: 1
	OutputDir     string  `json:"output_dir"`
	ReadLength    int     `json:"read_length"`
	ReadsPerBatch int     `json:"reads_per_batch"`
	BatchInterval string  `json:"batch_interval"`
	TotalBatches  int     `json:"total_batches"`
	PairedEnd     bool    `json:"paired_end"`
	BaseQuality   int     `json:"base_quality"`
	QualityDecay  float64 `json:"quality_decay"`

	// Dataset Information
	DatasetID string `json:"dataset_id,omitempty"`

	// Enterprise holds a customer ID and, for older configs, nested
	// fingerprinting settings (see ResolveFingerprinting). Fingerprinting
	// holds the settings generation uses.
	Enterprise     EnterpriseConfig  `json:"enterprise,omitempty"`
	Fingerprinting FingerprintConfig `json:"fingerprinting,omitempty"`

	// Quality and Performance Metrics. Only MaxOutputTB and MaxOutputGB
	// affect generation (see MaxOutputBases); the other fields here are
	// descriptive instrument specifications, parsed but not used.
	Q30Percentage          float64 `json:"q30_percentage"`
	ClusterDensityKPerMM2  int     `json:"cluster_density_k_per_mm2,omitempty"`
	LoadingConcentrationPM float64 `json:"loading_concentration_pm,omitempty"`
	PhixSpikeInPercent     float64 `json:"phix_spike_in_percent,omitempty"`
	RunTimeHours           int     `json:"run_time_hours,omitempty"`
	MaxOutputTB            float64 `json:"max_output_tb,omitempty"`
	MaxOutputGB            float64 `json:"max_output_gb,omitempty"`
	MaxCycles              int     `json:"max_cycles,omitempty"`

	// Technology Flags: parsed but not used by generation.
	TwoChannelChemistry  bool `json:"two_channel_chemistry,omitempty"`
	FourChannelChemistry bool `json:"four_channel_chemistry,omitempty"`

	// HMMModelPath is an optional path to a serialized HMM model (.hmm.json).
	// When set, the engine loads the model and samples bases from it instead
	// of from the seeded uniform generator. If empty or the file cannot be
	// loaded, the engine falls back to uniform bases (logging the load error).
	// Takes priority over Population+ModelDir when both are set.
	HMMModelPath string `json:"hmm_model_path,omitempty" yaml:"hmm_model_path,omitempty"`

	// Population is a 1000 Genomes population code (e.g. "YRI", "CEU", "CHB").
	// When ModelDir is also set, the engine resolves ModelDir/<Population>.hmm.json
	// automatically. Ignored when HMMModelPath is set explicitly.
	Population string `json:"population,omitempty" yaml:"population,omitempty"`

	// ModelDir is a directory containing pre-trained .hmm.json model files named
	// <Population>.hmm.json (e.g. YRI.hmm.json). Used together with Population.
	// Ignored when HMMModelPath is set explicitly.
	ModelDir string `json:"model_dir,omitempty" yaml:"model_dir,omitempty"`

	// ReferencePath is an uncompressed FASTA (optionally indexed with
	// samtools faidx) that read and fragment bases are sampled from (#27):
	// every read (pair) is a fragment drawn uniformly from the reference's
	// A/C/G/T positions, on either strand. Cannot be combined with an HMM
	// model (HMMModelPath, or ModelDir with Population). Empty: bases come
	// from the HMM model or are uniform random.
	ReferencePath string `json:"reference_path,omitempty" yaml:"reference_path,omitempty"`

	// ReferenceRegion restricts sampling to part of the reference: a contig
	// name ("chr22") or "contig:start-end", 1-based inclusive. Only that
	// part is loaded into memory, so a region keeps runs on a whole genome
	// small. Needs ReferencePath.
	ReferenceRegion string `json:"reference_region,omitempty" yaml:"reference_region,omitempty"`

	// StrictRef makes a positioned variant whose VCF REF does not match the
	// reference an error (with ReferencePath), and so a VCF ALT that is
	// not, or whose REF is not, a sequence of A, C, G, T and N (symbolic,
	// breakend or * alleles, #40); by default such variants are skipped and
	// counted in one warning.
	StrictRef bool `json:"strict_ref,omitempty" yaml:"strict_ref,omitempty"`

	// VariantsPath is a VCF (plain, or gzip/bgzip compressed as .gz) of
	// variants planted in the reads, each ALT drawn with its INFO AF
	// (default 0.5) (#32); the ALTs at one position are one draw, and a
	// variant inside a longer REF keeps its AF (#41). With ReferencePath,
	// variants with CHROM/POS are applied in reference coordinates and
	// their REF is checked (StrictRef); without one, they place reads in
	// VariantsRegion. File output records the planted alleles in a
	// <name>.variants.tsv per batch, and the manifest records the VCF by
	// name, size and SHA-256 (not this path).
	VariantsPath string `json:"variants_path,omitempty" yaml:"variants_path,omitempty"`

	// VariantsSample, with VariantsPath, plants the phased genotype of this
	// VCF sample instead of drawing each variant at its AF (#42): each read
	// (paired-end: each fragment) comes from one of the sample's two
	// haplotypes, drawn with probability 1/2, and carries that haplotype's
	// alleles. Only the ALTs the sample carries are kept; an unphased
	// heterozygous genotype is an error. The variants table gains the
	// genotype and the haplotype.
	VariantsSample string `json:"variants_sample,omitempty" yaml:"variants_sample,omitempty"`

	// VariantsRegion is, without ReferencePath, the region reads are placed
	// in for positioned variants: "contig:start-end", 1-based inclusive.
	// Empty: the span of the positioned variants plus one read length on
	// each side (the variants must then be on one contig). Read bases are
	// generated, not copied from a reference. With ReferencePath, use
	// ReferenceRegion.
	VariantsRegion string `json:"variants_region,omitempty" yaml:"variants_region,omitempty"`

	// Platform selects the read model and output format: "illumina" (the
	// default when empty) or "ont" (Oxford Nanopore: MinKNOW-style headers and
	// a sequencing_summary.txt).
	Platform string `json:"platform,omitempty" yaml:"platform,omitempty"`

	// Seed makes generation reproducible: the same seed and configuration
	// produce byte-identical output. Zero means "draw a random seed"; the
	// drawn seed is logged to stderr so the run can be repeated.
	Seed uint64 `json:"seed,omitempty" yaml:"seed,omitempty"`

	// ReadLengthDistribution selects how read lengths are sampled. The zero
	// value (or Dist "fixed") gives every read exactly ReadLength bases.
	ReadLengthDistribution ReadLengthSpec `json:"read_length_distribution,omitzero" yaml:"read_length_distribution,omitempty"`

	// ErrorModel configures the ONT sequencing error model (platform ont
	// only). The zero value applies no ONT errors (#11); Illumina errors
	// are configured in Illumina.
	ErrorModel ErrorModelSpec `json:"error_model,omitzero" yaml:"error_model,omitempty"`

	// ONT holds Oxford Nanopore run metadata used when Platform is "ont".
	ONT ONTSpec `json:"ont,omitzero" yaml:"ont,omitempty"`

	// Illumina configures the Illumina read model: qualities, sequencing
	// errors and, for paired-end reads, the insert size. The zero value is
	// the realistic default (binned qualities, quality-matched errors,
	// inserts of 350 ± 50 bases). Rejected when Platform is "ont".
	Illumina IlluminaSpec `json:"illumina,omitzero" yaml:"illumina,omitempty"`

	// Sample sets the sample's composition (#48): its sex chromosomes and
	// mitochondrial DNA, for reads sampled from a whole reference genome
	// (ReferencePath without ReferenceRegion) that has a chrX. The zero
	// value is a female sample with the default mtDNA copy number. Runs
	// without a reference, or on a region, are not affected, but for a
	// region on chrY of a female sample, which is an error.
	Sample SampleSpec `json:"sample,omitzero" yaml:"sample,omitempty"`

	// Output controls file naming, compression and run summary files.
	Output OutputSpec `json:"output,omitzero" yaml:"output,omitempty"`

	// Output-size targets and parallelism (#16). Zero means unset.
	//
	// TotalBases and TotalReads (at most one may be set) replace
	// TotalBatches: output files of ReadsPerBatch reads are written until
	// the target is met. TotalReads is exact (read pairs for paired-end
	// output; the last file is partial). TotalBases stops after the read
	// (pair) that reaches the target, so the output holds at least
	// TotalBases and less than TotalBases plus one read (pair) length.
	// Both apply per flow cell.
	TotalBases int64 `json:"total_bases,omitempty" yaml:"total_bases,omitempty"`
	TotalReads int64 `json:"total_reads,omitempty" yaml:"total_reads,omitempty"`
	// FlowCells > 1 generates that many independent runs, each in its own
	// subdirectory with a run seed, run ID and flow-cell ID derived from
	// Seed, and each sized by the targets above.
	FlowCells int `json:"flow_cells,omitempty" yaml:"flow_cells,omitempty"`
	// Workers is the number of output files generated in parallel (0 or 1:
	// one at a time). Output does not depend on it.
	Workers int `json:"workers,omitempty" yaml:"workers,omitempty"`
}

// MaxOutputBases returns the hard cap on output bases per flow cell set by
// MaxOutputGB and MaxOutputTB, which are read as gigabases and terabases
// (sequencer output is quoted in bases); the smaller applies when both are
// set. Zero means no cap.
func (c SequencerConfig) MaxOutputBases() int64 {
	var limit int64
	for _, v := range []float64{c.MaxOutputGB * 1e9, c.MaxOutputTB * 1e12} {
		if !(v > 0) {
			continue
		}
		n := int64(9e18)
		if v < 9e18 {
			n = max(int64(v), 1)
		}
		if limit == 0 || n < limit {
			limit = n
		}
	}
	return limit
}

// Read-length distribution names for ReadLengthSpec.Dist.
const (
	ReadLengthFixed     = "fixed"
	ReadLengthLognormal = "lognormal"
	ReadLengthGamma     = "gamma"
	ReadLengthEmpirical = "empirical"
)

// ReadLengthSpec describes the read-length distribution (#10). Which fields
// apply depends on Dist: lognormal uses N50 and Median (or Mean and SD),
// gamma uses Shape and Scale (or Mean and SD), empirical loads a length
// histogram from EmpiricalPath. Min and Max clamp every sampler when set.
type ReadLengthSpec struct {
	Dist          string  `json:"dist,omitempty" yaml:"dist,omitempty"` // fixed | lognormal | gamma | empirical
	Mean          float64 `json:"mean,omitempty" yaml:"mean,omitempty"`
	SD            float64 `json:"sd,omitempty" yaml:"sd,omitempty"`
	Min           int     `json:"min,omitempty" yaml:"min,omitempty"`
	Max           int     `json:"max,omitempty" yaml:"max,omitempty"`
	N50           int     `json:"n50,omitempty" yaml:"n50,omitempty"`
	Median        int     `json:"median,omitempty" yaml:"median,omitempty"`
	Shape         float64 `json:"shape,omitempty" yaml:"shape,omitempty"`
	Scale         float64 `json:"scale,omitempty" yaml:"scale,omitempty"`
	EmpiricalPath string  `json:"empirical_path,omitempty" yaml:"empirical_path,omitempty"`
}

// ErrorModelSpec configures the ONT sequencing error model (#11).
type ErrorModelSpec struct {
	// Tier is the ONT basecaller tier: "sup", "hac" or "fast". Empty means
	// no ONT error model. A tier needs platform "ont"; Illumina errors are
	// set in IlluminaSpec.
	Tier string `json:"tier,omitempty" yaml:"tier,omitempty"`
}

// Illumina quality-model, error-model and insert-size distribution names
// for IlluminaSpec.
const (
	IlluminaQualityBinned = "binned"
	IlluminaQualityLinear = "linear"
	IlluminaErrorsQuality = "quality"
	// IlluminaErrorsSubstitutions is "quality" without indel errors (#30):
	// the output of releases before indel errors were modelled.
	IlluminaErrorsSubstitutions = "substitutions"
	IlluminaErrorsNone          = "none"
	InsertSizeNormal            = "normal"
	InsertSizeLognormal         = "lognormal"
	// IlluminaGCBiasProfile and IlluminaGCBiasNone are the values of
	// IlluminaSpec.GCBias.
	IlluminaGCBiasProfile = "profile"
	IlluminaGCBiasNone    = "none"
	// IlluminaReadThroughProfile and IlluminaReadThroughNone are the values
	// of IlluminaSpec.ReadThrough and Read2Failures.
	IlluminaReadThroughProfile = "profile"
	IlluminaReadThroughNone    = "none"
	// IlluminaChannelsProfile and IlluminaChannelsNone are the values of
	// IlluminaSpec.Channels.
	IlluminaChannelsProfile = "profile"
	IlluminaChannelsNone    = "none"
	// IlluminaHomopolymerProfile and IlluminaHomopolymerNone are the
	// values of IlluminaSpec.Homopolymer.
	IlluminaHomopolymerProfile = "profile"
	IlluminaHomopolymerNone    = "none"
	// IlluminaGCQualityProfile and IlluminaGCQualityNone are the values
	// of IlluminaSpec.GCQuality.
	IlluminaGCQualityProfile = "profile"
	IlluminaGCQualityNone    = "none"
	// The default insert size is lognormal with the mean and SD measured on
	// proper pairs of NovaSeq 6000 run DRR276626 aligned to GRCh38 (454.5 ±
	// 99.8, right-skewed; scripts/acceptance/illumina_calibrate.sh), the
	// default profile of earlier releases. It applies when illumina.profile
	// is not set (although the default profile is now novaseq6000-pooled,
	// whose runs' inserts are 465 ± 140), to the
	// linear quality model, and to the fields of a set insert_size left
	// empty. Insert size is a property of the library preparation, not the
	// instrument: an illumina.profile set explicitly brings its run's insert
	// sizes, and illumina.insert_size sets them for other libraries.
	DefaultInsertSizeMean  = 455.0
	DefaultInsertSizeSD    = 100.0
	maxInsertSizeParameter = 1 << 20
)

// Sample sexes for SampleSpec.Sex.
const (
	SexFemale = "female"
	SexMale   = "male"
	// SexNone samples every contig of the reference by its length, as
	// releases before 0.19.0 did: the sample has the autosomes' depth on
	// chrX and on chrY, and no mitochondrial DNA but what the reference's
	// own chrM gives.
	SexNone = "none"
	// DefaultSex is the sex of a sample that sets none.
	DefaultSex = SexFemale
	// MaxMitoCopies bounds SampleSpec.MitoCopies.
	MaxMitoCopies = 100000
)

// SampleSpec is the composition of the sample a run sequences (#48).
type SampleSpec struct {
	// Sex is "female" (the default when empty: chrX at two copies, no
	// chrY), "male" (one chrX, one chrY) or "none" (every contig by its
	// length, the output of releases before 0.19.0). The autosomes and
	// other contigs are at two copies. With VariantsSample and Sex empty,
	// the sex is the VCF sample's when its chrX or chrY genotypes show it,
	// and a set Sex that they contradict is an error.
	Sex string `json:"sex,omitempty" yaml:"sex,omitempty"`
	// MitoCopies is the sample's mitochondrial DNA copies per cell (nil:
	// the default fitted to NovaSeq 6000 runs; 0: none). Reads come from
	// the reference's chrM (or MT), or from the built-in revised Cambridge
	// Reference Sequence when the reference has none. Needs Sex female or
	// male.
	MitoCopies *int `json:"mito_copies,omitempty" yaml:"mito_copies,omitempty"`
}

// Validate checks the sample composition settings.
func (s SampleSpec) Validate() error {
	switch s.Sex {
	case "", SexFemale, SexMale:
	case SexNone:
		if s.MitoCopies != nil {
			return fmt.Errorf("sample mito_copies needs sex female or male, not none")
		}
	default:
		return fmt.Errorf("unknown sample sex %q: want female, male or none", s.Sex)
	}
	if s.MitoCopies != nil && (*s.MitoCopies < 0 || *s.MitoCopies > MaxMitoCopies) {
		return fmt.Errorf("sample mito_copies %d outside 0 to %d", *s.MitoCopies, MaxMitoCopies)
	}
	return nil
}

// IlluminaSpec configures the Illumina read model.
type IlluminaSpec struct {
	// QualityModel is "binned" (the default when empty): qualities in the
	// four values NovaSeq 6000 writes (Q2, Q11, Q25, Q37), from a model
	// fitted to a real NovaSeq 6000 run (Profile; package illumina); Q2
	// marks a no-call. "linear" keeps the earlier model, BaseQuality −
	// cycle·QualityDecay, and the earlier output.
	QualityModel string `json:"quality_model,omitempty" yaml:"quality_model,omitempty"`
	// Profile selects the run the binned model is fitted to (#35):
	// "novaseq6000-pooled" (the default when empty; three runs fitted
	// together, #36), "novaseq6000-drr394916" (the default in
	// 0.13.0–0.14.0), "novaseq6000-drr276626" (the default before) or
	// "novaseq6000-err15600747": its qualities, mate coupling, substitution
	// errors, context factors and, when Profile is set and InsertSize is
	// not, its run's insert sizes. Empty, the qualities are
	// novaseq6000-pooled's but the insert size is the lognormal
	// DefaultInsertSizeMean ± DefaultInsertSizeSD (455 ± 100), not its
	// runs' 465 ± 140; naming novaseq6000-pooled gives its 465 ± 140.
	// Names are checked by the engine (illumina.ProfileNames); it needs
	// quality_model binned.
	Profile string `json:"profile,omitempty" yaml:"profile,omitempty"`
	// Errors is "quality", "substitutions" or "none". "quality"
	// substitutes bases at the measured rate of their quality and cycle,
	// writes Q2 bases as N and, with the binned model, makes indel errors
	// at the profile's measured rates (#30; mostly in homopolymers and
	// tandem repeats); with the linear model it substitutes at
	// 10^(−Q/10) and makes no indels. "substitutions" is "quality"
	// without the indel errors (the binned output of earlier releases);
	// "none" leaves bases as generated. Empty means "quality" for the
	// binned model and "none" for the linear one.
	Errors string `json:"errors,omitempty" yaml:"errors,omitempty"`
	// InsertSize is the fragment-length distribution of paired-end reads.
	// Resolution, in order: set (any field), it wins, its empty fields
	// filled by WithDefaults; else, with Profile set (binned model), the
	// profile's measured distribution; else the WithDefaults default,
	// lognormal 455 ± 100.
	InsertSize InsertSizeSpec `json:"insert_size,omitzero" yaml:"insert_size,omitempty"`
	// GCBias is the library GC bias of paired-end fragments sampled from a
	// reference (#36): "profile", the bias measured on the profile's run
	// (the default profile's when Profile is empty; novaseq6000-pooled has
	// none), or "none", fragments drawn uniformly. Empty means "profile" when Profile is set and
	// "none" when it is not, the rule of InsertSize: the bias belongs to
	// the library. Single-end reads and reads without a reference are not
	// biased. It needs quality_model binned.
	GCBias string `json:"gc_bias,omitempty" yaml:"gc_bias,omitempty"`
	// ReadThrough is the adapter read-through of paired-end reads (#36):
	// "profile", the profile run's share of pairs whose insert is shorter
	// than the read, their inserts and each mate's read-through (adapter,
	// index, flow-cell primer, then G), or "none", no insert shorter than
	// the read. Empty means "profile" when the profile's insert sizes are
	// used (Profile set, InsertSize not) and "none" otherwise: the short
	// inserts are part of the profile's insert-size distribution, which a
	// set InsertSize replaces. novaseq6000-pooled has none. It needs
	// quality_model binned.
	ReadThrough string `json:"read_through,omitempty" yaml:"read_through,omitempty"`
	// Read2Failures are paired-end pairs whose read 2 gives no signal of
	// its own and is mostly G calls (#36): "profile", the profile run's
	// share of them and their calls by cycle, or "none". Empty means
	// "profile" when Profile is set and "none" when it is not, the rule of
	// GCBias; novaseq6000-pooled has none. It needs quality_model binned.
	Read2Failures string `json:"read2_failures,omitempty" yaml:"read2_failures,omitempty"`
	// Channels are the reads' channel strengths (#36): "profile", each read
	// draws how well each of the two dye channels shows in its cluster, as
	// the profile's run's reads differ, and its calls without that
	// channel's signal get lower qualities accordingly; or "none". Empty
	// means "profile": the effect belongs to the instrument's clusters, not
	// the library, so the default profile has it too. It needs
	// quality_model binned.
	Channels string `json:"channels,omitempty" yaml:"channels,omitempty"`
	// Homopolymer is the loss of quality after runs of A or T (#36):
	// "profile", the cycles after a run of 8 or more get more of the
	// lower bins, by its length and the distance from it, as in the
	// profile's run(s); or "none". Empty means "profile": like the
	// channels, it belongs to the instrument, so the default profile has
	// it too. It needs quality_model binned.
	Homopolymer string `json:"homopolymer,omitempty" yaml:"homopolymer,omitempty"`
	// GCQuality is the loss of quality of GC-rich and GC-poor reads
	// (#36): "profile", the read classes of a read without a run of A or T
	// depend on its GC, as in the profile's run(s); or "none". Empty means
	// "profile" with the homopolymer effect, whose read classes it
	// weights, and "none" without it. It needs quality_model binned and
	// homopolymer profile.
	GCQuality string `json:"gc_quality,omitempty" yaml:"gc_quality,omitempty"`
}

// InsertSizeSpec is the fragment (insert) length distribution of paired-end
// reads: Dist "normal" or "lognormal", with the fragment length's Mean and
// SD. When nothing is set the default (WithDefaults) is lognormal 455 ± 100
// (measured on NovaSeq 6000 run DRR276626), unless an explicitly set
// illumina.profile brings its run's (IlluminaSpec.InsertSize); a Mean or SD
// without Dist means normal. Draws outside
// [max(Min, read length), Max] are redrawn (Max 0: no upper bound).
type InsertSizeSpec struct {
	Dist string  `json:"dist,omitempty" yaml:"dist,omitempty"`
	Mean float64 `json:"mean,omitempty" yaml:"mean,omitempty"`
	SD   float64 `json:"sd,omitempty" yaml:"sd,omitempty"`
	Min  int     `json:"min,omitempty" yaml:"min,omitempty"`
	Max  int     `json:"max,omitempty" yaml:"max,omitempty"`
}

// WithDefaults returns s with empty fields set to their defaults.
func (s IlluminaSpec) WithDefaults() IlluminaSpec {
	if s.QualityModel == "" {
		s.QualityModel = IlluminaQualityBinned
	}
	if s.Errors == "" {
		s.Errors = IlluminaErrorsQuality
		if s.QualityModel == IlluminaQualityLinear {
			s.Errors = IlluminaErrorsNone
		}
	}
	if s.InsertSize.Dist == "" {
		// Unset: the measured lognormal default. A mean or SD given without
		// a distribution keeps the earlier normal.
		s.InsertSize.Dist = InsertSizeLognormal
		if s.InsertSize.Mean != 0 || s.InsertSize.SD != 0 {
			s.InsertSize.Dist = InsertSizeNormal
		}
	}
	if s.InsertSize.Mean == 0 {
		s.InsertSize.Mean = DefaultInsertSizeMean
	}
	if s.InsertSize.SD == 0 {
		s.InsertSize.SD = DefaultInsertSizeSD
	}
	return s
}

// Validate reports an unknown model name or an invalid insert-size
// distribution.
func (s IlluminaSpec) Validate() error {
	s = s.WithDefaults()
	switch s.QualityModel {
	case IlluminaQualityBinned, IlluminaQualityLinear:
	default:
		return fmt.Errorf("unknown illumina quality_model %q: want binned or linear", s.QualityModel)
	}
	switch s.Errors {
	case IlluminaErrorsQuality, IlluminaErrorsSubstitutions, IlluminaErrorsNone:
	default:
		return fmt.Errorf("unknown illumina errors %q: want quality, substitutions or none", s.Errors)
	}
	switch s.GCBias {
	case "", IlluminaGCBiasNone:
	case IlluminaGCBiasProfile:
		if s.QualityModel != IlluminaQualityBinned {
			return fmt.Errorf("illumina gc_bias profile needs quality_model binned, not %s", s.QualityModel)
		}
	default:
		return fmt.Errorf("unknown illumina gc_bias %q: want profile or none", s.GCBias)
	}
	switch s.ReadThrough {
	case "", IlluminaReadThroughNone:
	case IlluminaReadThroughProfile:
		if s.QualityModel != IlluminaQualityBinned {
			return fmt.Errorf("illumina read_through profile needs quality_model binned, not %s", s.QualityModel)
		}
	default:
		return fmt.Errorf("unknown illumina read_through %q: want profile or none", s.ReadThrough)
	}
	switch s.Read2Failures {
	case "", IlluminaReadThroughNone:
	case IlluminaReadThroughProfile:
		if s.QualityModel != IlluminaQualityBinned {
			return fmt.Errorf("illumina read2_failures profile needs quality_model binned, not %s", s.QualityModel)
		}
	default:
		return fmt.Errorf("unknown illumina read2_failures %q: want profile or none", s.Read2Failures)
	}
	switch s.Channels {
	case "", IlluminaChannelsNone:
	case IlluminaChannelsProfile:
		if s.QualityModel != IlluminaQualityBinned {
			return fmt.Errorf("illumina channels profile needs quality_model binned, not %s", s.QualityModel)
		}
	default:
		return fmt.Errorf("unknown illumina channels %q: want profile or none", s.Channels)
	}
	switch s.Homopolymer {
	case "", IlluminaHomopolymerNone:
	case IlluminaHomopolymerProfile:
		if s.QualityModel != IlluminaQualityBinned {
			return fmt.Errorf("illumina homopolymer profile needs quality_model binned, not %s", s.QualityModel)
		}
	default:
		return fmt.Errorf("unknown illumina homopolymer %q: want profile or none", s.Homopolymer)
	}
	switch s.GCQuality {
	case "", IlluminaGCQualityNone:
	case IlluminaGCQualityProfile:
		if s.QualityModel != IlluminaQualityBinned {
			return fmt.Errorf("illumina gc_quality profile needs quality_model binned, not %s", s.QualityModel)
		}
		if s.Homopolymer == IlluminaHomopolymerNone {
			return fmt.Errorf("illumina gc_quality profile needs homopolymer profile, whose read classes it weights")
		}
	default:
		return fmt.Errorf("unknown illumina gc_quality %q: want profile or none", s.GCQuality)
	}
	is := s.InsertSize
	switch is.Dist {
	case InsertSizeNormal, InsertSizeLognormal:
	default:
		return fmt.Errorf("unknown illumina insert_size dist %q: want normal or lognormal", is.Dist)
	}
	switch {
	case !(is.Mean > 0) || is.Mean > maxInsertSizeParameter:
		return fmt.Errorf("illumina insert_size mean %g: want 0 < mean <= %d", is.Mean, maxInsertSizeParameter)
	case !(is.SD > 0) || is.SD > maxInsertSizeParameter:
		return fmt.Errorf("illumina insert_size sd %g: want 0 < sd <= %d", is.SD, maxInsertSizeParameter)
	case is.Min < 0 || is.Max < 0:
		return fmt.Errorf("illumina insert_size min %d / max %d must not be negative", is.Min, is.Max)
	case is.Max > 0 && is.Max < is.Min:
		return fmt.Errorf("illumina insert_size max %d is below min %d", is.Max, is.Min)
	case is.Max > 0 && float64(is.Max) < is.Mean-3*is.SD:
		return fmt.Errorf("illumina insert_size max %d is far below the mean %g: almost every draw would be rejected", is.Max, is.Mean)
	case is.Min > 0 && float64(is.Min) > is.Mean+3*is.SD:
		return fmt.Errorf("illumina insert_size min %d is far above the mean %g: almost every draw would be rejected", is.Min, is.Mean)
	}
	return nil
}

// ONTSpec holds Oxford Nanopore run metadata written to read headers and the
// sequencing summary (#12). Empty values are generated.
type ONTSpec struct {
	RunID           string  `json:"run_id,omitempty" yaml:"run_id,omitempty"`
	FlowCellID      string  `json:"flow_cell_id,omitempty" yaml:"flow_cell_id,omitempty"`
	ProtocolGroupID string  `json:"protocol_group_id,omitempty" yaml:"protocol_group_id,omitempty"`
	Channels        int     `json:"channels,omitempty" yaml:"channels,omitempty"`
	SpeedBPS        float64 `json:"speed_bps,omitempty" yaml:"speed_bps,omitempty"` // translocation speed, bases per second
}

// OutputSpec controls output files.
type OutputSpec struct {
	// Compression is "none" (default when empty) or "gzip".
	Compression string `json:"compression,omitempty" yaml:"compression,omitempty"`
	// FilePattern overrides the output file naming with placeholders
	// {sample_name}, {flowcell_id}, {run_id}, {file_number}, {barcode}, {lane}
	// and {mate}. Empty keeps the platform default: Illumina
	// <sample>_S1_L<lane>_[R<mate>_]<batch>.fastq, or ONT
	// <sample>_<flowcell>_<run>_<n>.fastq.
	FilePattern string `json:"file_pattern,omitempty" yaml:"file_pattern,omitempty"`
	// SummaryFile, when set, names a per-run read summary (ONT
	// sequencing_summary.txt) written next to the FASTQ files.
	SummaryFile string `json:"summary_file,omitempty" yaml:"summary_file,omitempty"`
}

// PhantomConfig holds the fingerprinting and validation settings loaded with
// -p. Only Enterprise (customer ID and fingerprinting) and Validation affect
// a run.
type PhantomConfig struct {
	Enterprise EnterpriseConfig `json:"enterprise"`
	Validation ValidationConfig `json:"validation"`

	// Scientific Configuration: placeholders with no fields, not used.
	ReferenceGenome     GenomeConfig     `json:"reference_genome"`
	Contamination       ContamConfig     `json:"contamination"`
	AdapterSequences    AdapterConfig    `json:"adapter_sequences"`
	ErrorProfile        ErrorConfig      `json:"error_profile"`
	InsertSizeProfile   InsertConfig     `json:"insert_size_profile"`
	VariantSimulation   VariantConfig    `json:"variant_simulation"`
	AmpliconBias        AmpliconConfig   `json:"amplicon_bias"`
	CoverageProfile     CoverageConfig   `json:"coverage_profile"`
	AWSDataSources      AWSConfig        `json:"aws_data_sources"`
	DiseaseModels       DiseaseConfig    `json:"disease_models"`
	PopulationGenetics  PopGenConfig     `json:"population_genetics"`
	GenomicsIntegration GenomicsDBConfig `json:"genomics_integration"`
}

// EnterpriseConfig holds the customer ID and fingerprinting settings.
// LicenseKey is never serialized and is not checked; ComplianceLevel,
// AuditLogging, ValidationLevel and ServiceTier are parsed but not used:
// setting them does not enable any compliance or audit behaviour.
type EnterpriseConfig struct {
	CustomerID      string            `json:"customer_id"`
	LicenseKey      string            `json:"-" yaml:"-"`
	ComplianceLevel string            `json:"compliance_level"`
	AuditLogging    AuditConfig       `json:"audit_logging"`
	Fingerprinting  FingerprintConfig `json:"fingerprinting"`
	ValidationLevel string            `json:"validation_level"`
	ServiceTier     string            `json:"service_tier"`
}

// AuditConfig is parsed from configuration but not used; no audit log is
// written.
type AuditConfig struct {
	Enable           bool   `json:"enable"`
	LogLevel         string `json:"log_level"`
	RetentionDays    int    `json:"retention_days"`
	ComplianceFormat string `json:"compliance_format"`
	ExportEndpoint   string `json:"export_endpoint"`
}

// ResolveFingerprinting sets c.Fingerprinting to the fingerprinting settings
// generation should use. A phantom config that enables fingerprinting takes
// precedence (with its customer ID); otherwise settings nested under the
// sequencer config's "enterprise" section are used when the top-level
// "fingerprinting" section does not enable them. phantom may be nil.
func (c *SequencerConfig) ResolveFingerprinting(phantom *PhantomConfig) {
	if phantom != nil && phantom.Enterprise.Fingerprinting.Enable {
		c.Fingerprinting = phantom.Enterprise.Fingerprinting
		if phantom.Enterprise.CustomerID != "" {
			c.Enterprise.CustomerID = phantom.Enterprise.CustomerID
		}
		return
	}
	if !c.Fingerprinting.Enable && c.Enterprise.Fingerprinting.Enable {
		c.Fingerprinting = c.Enterprise.Fingerprinting
	}
}

// FingerprintConfig controls fingerprinting of generated data. A
// fingerprint never changes the data (docs/CHARTER.md, principle 2): it is
// carried by the run seed (see internal/fingerprinting, DeriveSeed).
type FingerprintConfig struct {
	// Enable turns fingerprinting on: with the keyed_seed layer (the
	// default), the run seed is derived from the key, Enterprise.CustomerID,
	// DatasetID and Seed (the salt), all of which are then required.
	Enable bool `json:"enable"`
	// CustomerFingerprint and DatasetFingerprint add visible read-ID
	// labels, XC:Z:<customer> and XD:Z:<dataset> fields in every header
	// comment. They are labels, not fingerprints, and are off unless set.
	CustomerFingerprint bool `json:"customer_fingerprint"`
	DatasetFingerprint  bool `json:"dataset_fingerprint"`
	// SteganographyLayers: "keyed_seed" (the default when empty) derives
	// the run seed from the key; "read_ids" alone writes only the labels,
	// without a keyed seed. "quality_scores" (phantom-science 0.9.0 and
	// earlier) edited quality values and is rejected; other names are
	// errors.
	SteganographyLayers []string `json:"steganography_layers"`
	// KeyFile holds the fingerprint key (mode 0600); when empty the
	// PHANTOM_FINGERPRINT_KEY environment variable is used.
	KeyFile string `json:"key_file,omitempty"`
	// Plaintext was the opt-in for unencrypted quality-score fingerprints.
	// It is parsed and ignored: a keyed seed always needs the key.
	Plaintext bool `json:"plaintext,omitempty"`
	// CryptographicSigning and TamperDetection are parsed but not
	// implemented: no signature is written and no tampering is detected.
	CryptographicSigning bool `json:"cryptographic_signing"`
	TamperDetection      bool `json:"tamper_detection"`
}

// ValidationConfig lists the validation tests to run (see package
// internal/validation). AcademicValidation is parsed but not used;
// RegulatoryCompliance only sets the labels described on ValidationResults.
type ValidationConfig struct {
	Enable                     bool             `json:"enable"`
	StatisticalTests           []string         `json:"statistical_tests"`
	PopulationGeneticsTests    []string         `json:"population_genetics_tests"`
	PipelineCompatibilityTests []string         `json:"pipeline_compatibility_tests"`
	RegulatoryCompliance       RegulatoryConfig `json:"regulatory_compliance"`
	AcademicValidation         AcademicConfig   `json:"academic_validation"`
}

// RegulatoryConfig records regulatory intentions. The validation framework
// does not implement an FDA/EMA procedure, so these settings never make
// ValidationResults.RegulatoryReady true.
type RegulatoryConfig struct {
	FDACompliance     bool     `json:"fda_compliance"`
	EMACompliance     bool     `json:"ema_compliance"`
	ValidationStudies []string `json:"validation_studies"`
	QualityMetrics    []string `json:"quality_metrics"`
}

// AcademicConfig is parsed from configuration but not used.
type AcademicConfig struct {
	PeerReviewReady   bool     `json:"peer_review_ready"`
	PublicationFormat string   `json:"publication_format"`
	BenchmarkDatasets []string `json:"benchmark_datasets"`
	StatisticalPower  float64  `json:"statistical_power"`
}

// GenomeConfig is parsed from configuration but not used by generation.
type GenomeConfig struct {
	UseReference      bool               `json:"use_reference"`
	ReferencePath     string             `json:"reference_path"`
	ChromosomeWeights map[string]float64 `json:"chromosome_weights"`
	GCBias            float64            `json:"gc_bias"`
	DownloadReference bool               `json:"download_reference"`
	ReferenceSource   string             `json:"reference_source"`
}

// ValidationResult is the outcome of one validation test. Confidence is a
// fixed value chosen per test (the Hardy-Weinberg test reports its p-value),
// not a computed confidence. ComplianceOK equals Passed. EffectSize and
// PValue are not set by any current test.
type ValidationResult struct {
	TestName     string    `json:"test_name"`
	Passed       bool      `json:"passed"`
	PValue       float64   `json:"p_value,omitempty"`
	EffectSize   float64   `json:"effect_size,omitempty"`
	Confidence   float64   `json:"confidence"`
	Message      string    `json:"message"`
	Timestamp    time.Time `json:"timestamp"`
	ComplianceOK bool      `json:"compliance_ok"`
}

// ValidationResults is the outcome of one validation-framework run.
type ValidationResults struct {
	// OverallPass is true only if at least one test ran and every test passed.
	OverallPass bool `json:"overall_pass"`
	// ComplianceLevel reflects only what ran: "none" (disabled, no tests, or
	// a test failed), "tests_passed" (all tests passed), or "academic" (all
	// tests passed and academic validation was requested). Config flags alone
	// never raise it, and no "regulatory" level is produced.
	ComplianceLevel string             `json:"compliance_level"`
	Tests           []ValidationResult `json:"tests"`
	Summary         string             `json:"summary"`
	// RegulatoryReady is always false: no FDA/EMA validation procedure is
	// implemented, so RegulatoryConfig flags cannot establish readiness. The
	// field is kept for JSON compatibility.
	RegulatoryReady bool `json:"regulatory_ready"`
	// AcademicReady is OverallPass && AcademicValidation.PeerReviewReady.
	AcademicReady bool `json:"academic_ready"`
}

// Placeholder types for PhantomConfig sections that have no settings yet.
// They accept any JSON object and ignore its contents.
type ContamConfig struct{}
type AdapterConfig struct{}
type ErrorConfig struct{}
type InsertConfig struct{}
type VariantConfig struct{}
type AmpliconConfig struct{}
type CoverageConfig struct{}
type AWSConfig struct{}
type DiseaseConfig struct{}
type PopGenConfig struct{}
type GenomicsDBConfig struct{}
