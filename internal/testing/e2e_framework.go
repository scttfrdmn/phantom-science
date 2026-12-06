// Package testing is the end-to-end test harness used by cmd/run_e2e_tests,
// cmd/run_workflow_tests, tests/e2e and tests/integration.
//
// Reads are produced by the real generator: GenerateSyntheticData builds a
// pkg/types.SequencerConfig for the platform, streams FASTQ from
// genomics.Engine.GenerateToWriter with an explicit seed and parses it back.
// Only platforms the engine models (Illumina and Oxford Nanopore) can be
// generated; the others return ErrPlatformNotModeled. Every statistic the
// package reports (ReadStats, PlatformBenchmark) is computed from the
// generated reads or measured while generating them.
//
// The package also writes the reads as FASTQ, SAM, BAM, VCF and FASTA for
// external tools, and provides read-set classifiers for comparing read sets
// (HoldoutAccuracyFor): Multinomial Naive Bayes on 4-mer counts (the
// sequence feature set) and logistic regression on per-read quality
// profiles (quality) and on both (combined), with the controls that
// calibrate them (GCSkewed, AlternativeQualityModel, SplitAlternate). Reads
// are generated from uniform random bases or, with
// PlatformConfig.ReferencePath, sampled from a reference FASTA. No real
// sequencing data is bundled; LoadFASTQ reads a real FASTQ the caller
// supplies.
package testing

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"io"
	"maps"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"sort"
	"strings"
	"sync"
	"time"

	"github.com/scttfrdmn/phantom-science/internal/genomics"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// SequencingPlatform names a sequencing instrument profile.
type SequencingPlatform string

const (
	// Short-read platforms
	IlluminaNovaSeq6000 SequencingPlatform = "illumina_novaseq_6000"
	IlluminaNextSeq2000 SequencingPlatform = "illumina_nextseq_2000"
	IlluminaMiSeq       SequencingPlatform = "illumina_miseq"

	// Long-read platforms
	PacBioRevio     SequencingPlatform = "pacbio_revio"
	ONTPromethION24 SequencingPlatform = "ont_promethion_24"

	// Global alternative platforms
	MGI_DNBSEQ_T20x2 SequencingPlatform = "mgi_dnbseq_t20x2"
	ElementAVITI     SequencingPlatform = "element_aviti"
)

// AllPlatforms lists every platform profile, modeled or not.
var AllPlatforms = []SequencingPlatform{
	IlluminaNovaSeq6000,
	IlluminaNextSeq2000,
	IlluminaMiSeq,
	PacBioRevio,
	ONTPromethION24,
	MGI_DNBSEQ_T20x2,
	ElementAVITI,
}

// ErrPlatformNotModeled is returned when the generator has no read model for
// a platform (PacBio, MGI and Element AVITI), so no reads can be produced.
var ErrPlatformNotModeled = errors.New("platform not modeled by the generator")

// DefaultSeed is the generation seed set by CreatePlatformConfig.
const DefaultSeed uint64 = 1

// E2EFramework holds the per-platform generation profiles.
type E2EFramework struct {
	platformConfigs map[SequencingPlatform]*PlatformConfig
	mu              sync.RWMutex
}

// PlatformConfig describes how reads for one platform are generated. The
// engine fields map onto pkg/types.SequencerConfig; their values come from
// the sequencer templates under configs/.
type PlatformConfig struct {
	Platform SequencingPlatform
	// Population is passed to the engine as SequencerConfig.Population. No
	// model directory is configured, so it does not change the reads; it
	// labels them (SAM @RG SM).
	Population string
	// Reads is the number of reads to generate.
	Reads int
	// ReadLength is the fixed read length, or the nominal length when
	// ReadLengthDistribution is set.
	ReadLength int
	// Seed makes generation reproducible; it must be non-zero.
	Seed uint64

	// EnginePlatform is the SequencerConfig.Platform value ("illumina" or
	// "ont"); empty means the platform is not modeled.
	EnginePlatform         string
	BaseQuality            int
	QualityDecay           float64
	ErrorTier              string
	ReadLengthDistribution types.ReadLengthSpec
	// IlluminaQualityModel is SequencerConfig.Illumina.QualityModel:
	// empty or "binned" (the model fitted to a NovaSeq 6000 run, see
	// IlluminaProfile),
	// or "linear" (BaseQuality − cycle·QualityDecay).
	IlluminaQualityModel string
	// IlluminaProfile is SequencerConfig.Illumina.Profile: the run the
	// binned model is fitted to (empty: the default profile's qualities,
	// novaseq6000-pooled, with lognormal 455 ± 100 inserts; set, the profile's own
	// inserts).
	IlluminaProfile string
	// IlluminaChannels is SequencerConfig.Illumina.Channels: empty or
	// "profile" (the profile's channel strengths), or "none".
	IlluminaChannels string
	// IlluminaHomopolymer is SequencerConfig.Illumina.Homopolymer: empty
	// or "profile" (the profile's homopolymer effect), or "none".
	IlluminaHomopolymer string
	// IlluminaGCQuality is SequencerConfig.Illumina.GCQuality: empty or
	// "profile" (the profile's GC quality effect, with the homopolymer
	// effect), or "none".
	IlluminaGCQuality string

	// ReferencePath and ReferenceRegion are SequencerConfig.ReferencePath
	// and ReferenceRegion: with a reference FASTA every read is a fragment
	// sampled from it (optionally only from the region, "contig" or
	// "contig:start-end"); without one the bases are uniform random.
	ReferencePath   string
	ReferenceRegion string

	// PairedEnd is SequencerConfig.PairedEnd (Illumina): Reads read pairs,
	// the two ends of fragments with the default insert-size distribution,
	// returned as read 1 with read 2 in SyntheticData.Mates.
	PairedEnd bool

	// TechnologyParams are descriptive labels (chemistry and so on). The
	// generator does not read them.
	TechnologyParams map[string]string
}

// Modeled reports whether the generator can produce reads for the config.
func (c *PlatformConfig) Modeled() bool { return c != nil && c.EnginePlatform != "" }

// clone returns a deep copy of c.
func (c *PlatformConfig) clone() *PlatformConfig {
	out := *c
	out.TechnologyParams = maps.Clone(c.TechnologyParams)
	return &out
}

// sequencerConfig returns the engine configuration for c.
func (c *PlatformConfig) sequencerConfig() types.SequencerConfig {
	return types.SequencerConfig{
		Platform:               c.EnginePlatform,
		SampleName:             "e2e",
		Lane:                   1,
		ReadLength:             c.ReadLength,
		ReadsPerBatch:          c.Reads,
		TotalBatches:           1,
		BaseQuality:            c.BaseQuality,
		QualityDecay:           c.QualityDecay,
		Seed:                   c.Seed,
		Population:             c.Population,
		ErrorModel:             types.ErrorModelSpec{Tier: c.ErrorTier},
		ReadLengthDistribution: c.ReadLengthDistribution,
		Illumina:               types.IlluminaSpec{QualityModel: c.IlluminaQualityModel, Profile: c.IlluminaProfile, Channels: c.IlluminaChannels, Homopolymer: c.IlluminaHomopolymer, GCQuality: c.IlluminaGCQuality},
		ReferencePath:          c.ReferencePath,
		ReferenceRegion:        c.ReferenceRegion,
		PairedEnd:              c.PairedEnd,
	}
}

// Base sources reported by PlatformConfig.BaseSource.
const (
	BasesUniform   = "uniform"
	BasesReference = "reference"
)

// BaseSource reports where generated bases come from: BasesReference when
// a reference FASTA is set, BasesUniform otherwise.
func (c *PlatformConfig) BaseSource() string {
	if c.ReferencePath != "" {
		return BasesReference
	}
	return BasesUniform
}

// AlternativeQualityModel returns a copy of c that generates the same kind
// of reads with a different quality model, the positive control for the
// quality-aware feature sets: Illumina switches between the binned and the
// linear model, ONT between its basecaller tier's model and the linear
// model of reads without a tier. It returns nil for unmodeled platforms.
func (c *PlatformConfig) AlternativeQualityModel() *PlatformConfig {
	if !c.Modeled() {
		return nil
	}
	out := c.clone()
	switch c.EnginePlatform {
	case "ont":
		if c.ErrorTier != "" {
			out.ErrorTier = ""
		} else {
			out.ErrorTier = "sup"
		}
	default:
		if c.IlluminaQualityModel == types.IlluminaQualityLinear {
			out.IlluminaQualityModel = types.IlluminaQualityBinned
		} else {
			out.IlluminaQualityModel = types.IlluminaQualityLinear
			out.IlluminaProfile = "" // profiles are binned models
			out.IlluminaChannels = ""
			out.IlluminaHomopolymer = ""
			out.IlluminaGCQuality = ""
		}
	}
	return out
}

// SyntheticData is a set of reads: generated by GenerateSyntheticData, or
// loaded from a FASTQ by LoadFASTQ or LoadPairedFASTQ (Platform is then
// empty).
type SyntheticData struct {
	Sequences     [][]byte
	QualityScores [][]byte // Phred+33
	Headers       []string // FASTQ header lines without the leading '@'
	Platform      SequencingPlatform
	Population    string
	Seed          uint64

	// Stats is computed from Sequences and QualityScores.
	Stats ReadStats

	// Mates, for paired reads, holds the second read of each pair in the
	// same order (Mates.Sequences[i] is the mate of Sequences[i]); nil for
	// single-end reads.
	Mates *SyntheticData
}

// ReadStats are summary statistics computed from a set of reads.
type ReadStats struct {
	Reads          int
	Bases          int64
	MeanReadLength float64
	MinReadLength  int
	MaxReadLength  int
	// N50 is the length L such that reads of length >= L hold at least half
	// of all bases.
	N50 int
	// MeanQuality is the mean Phred score over all bases.
	MeanQuality float64
	// GCContent is the G+C fraction of A, C, G and T bases (N excluded).
	GCContent float64
}

// ComputeReadStats computes ReadStats from reads and their Phred+33
// qualities.
func ComputeReadStats(seqs, quals [][]byte) ReadStats {
	s := ReadStats{Reads: len(seqs)}
	if len(seqs) == 0 {
		return s
	}
	lengths := make([]int, len(seqs))
	var gc, acgt int64
	s.MinReadLength = len(seqs[0])
	for i, seq := range seqs {
		lengths[i] = len(seq)
		s.Bases += int64(len(seq))
		s.MinReadLength = min(s.MinReadLength, len(seq))
		s.MaxReadLength = max(s.MaxReadLength, len(seq))
		for _, b := range seq {
			switch b {
			case 'G', 'C', 'g', 'c':
				gc++
				acgt++
			case 'A', 'T', 'a', 't':
				acgt++
			}
		}
	}
	s.MeanReadLength = float64(s.Bases) / float64(len(seqs))
	if acgt > 0 {
		s.GCContent = float64(gc) / float64(acgt)
	}

	var qsum, qn int64
	for _, q := range quals {
		for _, c := range q {
			qsum += int64(c) - 33
			qn++
		}
	}
	if qn > 0 {
		s.MeanQuality = float64(qsum) / float64(qn)
	}

	sort.Sort(sort.Reverse(sort.IntSlice(lengths)))
	var acc int64
	for _, l := range lengths {
		acc += int64(l)
		if 2*acc >= s.Bases {
			s.N50 = l
			break
		}
	}
	return s
}

// PlatformBenchmark holds values measured while generating one dataset.
type PlatformBenchmark struct {
	Platform SequencingPlatform
	Seed     uint64
	// WallTime is the elapsed time of GenerateSyntheticData.
	WallTime time.Duration
	// CPUSeconds is process user+system CPU time used during generation
	// (0 where the platform cannot report it).
	CPUSeconds float64
	// CPUPercent is CPUSeconds / (wall seconds × logical CPUs) × 100.
	CPUPercent float64
	// AllocatedBytes is heap memory allocated during generation
	// (runtime.MemStats.TotalAlloc delta), not peak resident memory.
	AllocatedBytes uint64
	// BasesPerSecond is Stats.Bases / wall seconds.
	BasesPerSecond float64
	Stats          ReadStats
}

// NewE2EFramework creates a framework with the default platform profiles.
func NewE2EFramework() *E2EFramework {
	f := &E2EFramework{platformConfigs: make(map[SequencingPlatform]*PlatformConfig)}
	f.initializePlatformConfigs()
	return f
}

// initializePlatformConfigs sets up the platform profiles. Illumina values
// are taken from configs/sequencer/{novaseq-6000-s2,nextseq-2000-p3,miseq-v3}.json,
// the ONT values from configs/sequencers/ont_promethion24.yaml (sup tier,
// lognormal read lengths, scaled down to keep test runs short).
func (f *E2EFramework) initializePlatformConfigs() {
	illumina := func(p SequencingPlatform, readLength, baseQ int, decay float64, params map[string]string) *PlatformConfig {
		return &PlatformConfig{
			Platform: p, Reads: 1000, ReadLength: readLength, Seed: DefaultSeed,
			EnginePlatform: "illumina", BaseQuality: baseQ, QualityDecay: decay,
			TechnologyParams: params,
		}
	}
	f.platformConfigs[IlluminaNovaSeq6000] = illumina(IlluminaNovaSeq6000, 150, 35, 0.05,
		map[string]string{"chemistry": "SBS", "flow_cell": "S2"})
	f.platformConfigs[IlluminaNextSeq2000] = illumina(IlluminaNextSeq2000, 150, 33, 0.08,
		map[string]string{"chemistry": "two_color_SBS", "flow_cell": "P3"})
	f.platformConfigs[IlluminaMiSeq] = illumina(IlluminaMiSeq, 300, 30, 0.12,
		map[string]string{"chemistry": "SBS", "kit": "v3"})

	f.platformConfigs[ONTPromethION24] = &PlatformConfig{
		Platform: ONTPromethION24, Reads: 200, ReadLength: 8000, Seed: DefaultSeed,
		EnginePlatform: "ont", BaseQuality: 20, ErrorTier: "sup",
		ReadLengthDistribution: types.ReadLengthSpec{
			Dist: types.ReadLengthLognormal, Median: 6000, N50: 10000, Min: 200, Max: 60000,
		},
		TechnologyParams: map[string]string{"chemistry": "R10.4.1", "flow_cell": "FLO-PRO114M", "basecaller": "sup"},
	}

	// Profiles the generator has no read model for.
	f.platformConfigs[PacBioRevio] = &PlatformConfig{Platform: PacBioRevio, Reads: 200, ReadLength: 15000, Seed: DefaultSeed,
		TechnologyParams: map[string]string{"chemistry": "HiFi"}}
	f.platformConfigs[MGI_DNBSEQ_T20x2] = &PlatformConfig{Platform: MGI_DNBSEQ_T20x2, Reads: 1000, ReadLength: 150, Seed: DefaultSeed,
		TechnologyParams: map[string]string{"chemistry": "DNB"}}
	f.platformConfigs[ElementAVITI] = &PlatformConfig{Platform: ElementAVITI, Reads: 1000, ReadLength: 150, Seed: DefaultSeed,
		TechnologyParams: map[string]string{"chemistry": "SBB"}}
}

// Modeled reports whether the generator can produce reads for platform.
func (f *E2EFramework) Modeled(platform SequencingPlatform) bool {
	f.mu.RLock()
	defer f.mu.RUnlock()
	return f.platformConfigs[platform].Modeled()
}

// CreatePlatformConfig returns a copy of platform's profile labelled with
// population, or nil for an unknown platform. The copy shares nothing with
// the framework or with other returned configs.
func (f *E2EFramework) CreatePlatformConfig(platform SequencingPlatform, population string) *PlatformConfig {
	f.mu.RLock()
	base, ok := f.platformConfigs[platform]
	f.mu.RUnlock()
	if !ok {
		return nil
	}
	c := base.clone()
	c.Population = population
	return c
}

// GenerateSyntheticData generates config.Reads reads (read pairs, with
// PairedEnd) with the real engine (genomics.Engine.GenerateToWriter) and
// parses the FASTQ it writes. The same config, including Seed, gives
// identical data. Platforms without a read model return
// ErrPlatformNotModeled.
func (f *E2EFramework) GenerateSyntheticData(config *PlatformConfig) (*SyntheticData, error) {
	if config == nil {
		return nil, fmt.Errorf("configuration cannot be nil")
	}
	if !config.Modeled() {
		return nil, fmt.Errorf("%w: %s", ErrPlatformNotModeled, config.Platform)
	}
	if config.Reads <= 0 {
		return nil, fmt.Errorf("reads must be positive, got %d", config.Reads)
	}
	if config.Seed == 0 {
		return nil, fmt.Errorf("seed must be non-zero so the data can be reproduced")
	}

	engine := genomics.NewEngine(config.sequencerConfig())
	defer engine.Close()
	var buf bytes.Buffer
	if err := engine.GenerateToWriter(&buf, genomics.GenerateOpts{}); err != nil {
		return nil, fmt.Errorf("generate %s reads: %w", config.Platform, err)
	}
	data, err := parseFASTQ(&buf, 0)
	if err != nil {
		return nil, fmt.Errorf("parse generated FASTQ: %w", err)
	}
	if config.PairedEnd {
		// The stream interleaves the mates: read 1, read 2, read 1, ...
		if data, err = deinterleave(data); err != nil {
			return nil, fmt.Errorf("generated pairs: %w", err)
		}
	}
	if len(data.Sequences) != config.Reads {
		return nil, fmt.Errorf("engine wrote %d reads, want %d", len(data.Sequences), config.Reads)
	}
	for d := data; d != nil; d = d.Mates {
		d.Platform = config.Platform
		d.Population = config.Population
		d.Seed = config.Seed
	}
	return data, nil
}

// LoadFASTQ reads up to maxReads records (all when maxReads <= 0) from a
// FASTQ file, for example real reads to compare with generated ones.
func LoadFASTQ(path string, maxReads int) (*SyntheticData, error) {
	fh, err := os.Open(path) // #nosec G304 -- caller-supplied input file
	if err != nil {
		return nil, err
	}
	defer fh.Close()
	return parseFASTQ(fh, maxReads)
}

// parseFASTQ parses four-line FASTQ records and computes their stats.
func parseFASTQ(r io.Reader, maxReads int) (*SyntheticData, error) {
	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 1<<20), 1<<30)
	data := &SyntheticData{}
	next := func() (string, bool) {
		if !sc.Scan() {
			return "", false
		}
		return sc.Text(), true
	}
	for maxReads <= 0 || len(data.Sequences) < maxReads {
		header, ok := next()
		if !ok {
			break
		}
		if header == "" {
			continue
		}
		if !strings.HasPrefix(header, "@") {
			return nil, fmt.Errorf("record %d: header %q does not start with '@'", len(data.Sequences)+1, header)
		}
		seq, ok1 := next()
		plus, ok2 := next()
		qual, ok3 := next()
		if !ok1 || !ok2 || !ok3 {
			return nil, fmt.Errorf("record %d: truncated", len(data.Sequences)+1)
		}
		if !strings.HasPrefix(plus, "+") {
			return nil, fmt.Errorf("record %d: separator %q does not start with '+'", len(data.Sequences)+1, plus)
		}
		if len(seq) != len(qual) {
			return nil, fmt.Errorf("record %d: %d bases but %d qualities", len(data.Sequences)+1, len(seq), len(qual))
		}
		data.Headers = append(data.Headers, header[1:])
		data.Sequences = append(data.Sequences, []byte(seq))
		data.QualityScores = append(data.QualityScores, []byte(qual))
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}
	data.Stats = ComputeReadStats(data.Sequences, data.QualityScores)
	return data, nil
}

// RunBenchmark generates one dataset for config and reports what was
// measured: wall time, process CPU time, heap allocation, bases per second
// and the dataset's ReadStats.
func (f *E2EFramework) RunBenchmark(config *PlatformConfig) (*PlatformBenchmark, error) {
	if config == nil {
		return nil, fmt.Errorf("configuration cannot be nil")
	}
	var before, after runtime.MemStats
	runtime.ReadMemStats(&before)
	cpuBefore := cpuSecondsSinceStart()
	start := time.Now()
	data, err := f.GenerateSyntheticData(config)
	wall := time.Since(start)
	cpuAfter := cpuSecondsSinceStart()
	runtime.ReadMemStats(&after)
	if err != nil {
		return nil, err
	}

	b := &PlatformBenchmark{
		Platform:       config.Platform,
		Seed:           config.Seed,
		WallTime:       wall,
		CPUSeconds:     cpuAfter - cpuBefore,
		AllocatedBytes: after.TotalAlloc - before.TotalAlloc,
		Stats:          data.Stats,
	}
	if s := wall.Seconds(); s > 0 {
		b.BasesPerSecond = float64(data.Stats.Bases) / s
		b.CPUPercent = b.CPUSeconds / (s * float64(runtime.NumCPU())) * 100
	}
	return b, nil
}

// WriteFASTQ writes data to r1File and its mates (data.Mates) to r2File.
// For single-end data, for tools that expect a pair, it writes the same
// reads again to r2File, so the two files are identical.
func (f *E2EFramework) WriteFASTQ(data *SyntheticData, r1File, r2File string) error {
	if err := writeFASTQ(data, r1File); err != nil {
		return err
	}
	if data.Mates != nil {
		return writeFASTQ(data.Mates, r2File)
	}
	return writeFASTQ(data, r2File)
}

// WriteFASTQFile writes the reads of data (not its mates) as FASTQ to
// filename.
func WriteFASTQFile(data *SyntheticData, filename string) error { return writeFASTQ(data, filename) }

// writeFASTQ writes data as FASTQ to filename.
func writeFASTQ(data *SyntheticData, filename string) error {
	var b strings.Builder
	for i, seq := range data.Sequences {
		header := fmt.Sprintf("read_%d", i)
		if i < len(data.Headers) && data.Headers[i] != "" {
			header = strings.TrimPrefix(data.Headers[i], "@")
		}
		b.WriteString("@" + header + "\n")
		b.Write(seq)
		b.WriteString("\n+\n")
		if i < len(data.QualityScores) && len(data.QualityScores[i]) == len(seq) {
			b.Write(data.QualityScores[i])
		} else {
			b.WriteString(strings.Repeat("I", len(seq))) // Q40 when no qualities are present
		}
		b.WriteString("\n")
	}
	return os.WriteFile(filename, []byte(b.String()), 0600)
}

// WriteReferenceFromData writes a FASTA reference genome derived from the
// generated sequences. Concatenating the synthetic reads as a single contig
// guarantees that BWA/minimap2 can map the reads back to the reference,
// enabling end-to-end pipeline validation with real tools.
func (f *E2EFramework) WriteReferenceFromData(data *SyntheticData, filename string) error {
	if len(data.Sequences) == 0 {
		return fmt.Errorf("no sequences in synthetic data")
	}
	var content strings.Builder
	content.WriteString(">chr1\n")
	for _, seq := range data.Sequences {
		content.Write(seq)
	}
	content.WriteString("\n")
	return os.WriteFile(filename, []byte(content.String()), 0600)
}

// WriteRandomReference writes a FASTA of uniform random A/C/G/T contigs
// named ctg1, ctg2, ... with the given lengths (60 bases per line), seeded
// so the same arguments give the same file. It is a small reference for
// tests of generation from a reference (PlatformConfig.ReferencePath).
func WriteRandomReference(path string, lengths []int, seed uint64) error {
	rng := rand.New(rand.NewPCG(seed, 0x726566)) // #nosec G404 -- deterministic test fixture
	var b strings.Builder
	for i, n := range lengths {
		fmt.Fprintf(&b, ">ctg%d\n", i+1)
		for j := range n {
			b.WriteByte("ACGT"[rng.IntN(4)])
			if (j+1)%60 == 0 || j == n-1 {
				b.WriteByte('\n')
			}
		}
	}
	return os.WriteFile(path, []byte(b.String()), 0600)
}

// vcfSiteSpacing is the distance between the sites WriteVCF writes.
const vcfSiteSpacing = 1000

// vcfMaxSites caps the number of sites WriteVCF writes.
const vcfMaxSites = 100

// transition returns the transition partner of an upper-case base.
func transition(b byte) (byte, bool) {
	switch b {
	case 'A':
		return 'G', true
	case 'G':
		return 'A', true
	case 'C':
		return 'T', true
	case 'T':
		return 'C', true
	}
	return 0, false
}

// WriteVCF writes a sites-only VCF against the reference written by
// WriteReferenceFromData: one transition SNV every 1000 bp of chr1 (at most
// 100), whose REF is the reference base at that position. Positions whose
// base is not A, C, G or T are skipped.
func (f *E2EFramework) WriteVCF(data *SyntheticData, filename string) error {
	var b strings.Builder
	b.WriteString("##fileformat=VCFv4.2\n")
	b.WriteString("##FILTER=<ID=PASS,Description=\"All filters passed\">\n")
	var refLen int64
	for _, seq := range data.Sequences {
		refLen += int64(len(seq))
	}
	fmt.Fprintf(&b, "##contig=<ID=chr1,length=%d>\n", refLen)
	b.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

	sites := 0
	var offset int64 // 0-based position of the current read's first base
	pos := int64(vcfSiteSpacing)
	for _, seq := range data.Sequences {
		for sites < vcfMaxSites && pos-1 < offset+int64(len(seq)) {
			ref := seq[pos-1-offset]
			if ref >= 'a' && ref <= 'z' {
				ref -= 'a' - 'A'
			}
			if alt, ok := transition(ref); ok {
				fmt.Fprintf(&b, "chr1\t%d\t.\t%c\t%c\t40.0\tPASS\t.\n", pos, ref, alt)
				sites++
			}
			pos += vcfSiteSpacing
		}
		offset += int64(len(seq))
	}
	return os.WriteFile(filename, []byte(b.String()), 0600)
}

// ErrBAMUnsupported is returned by WriteBAM when samtools, which performs the
// SAM-to-BAM conversion, is not on PATH. No file is written in that case.
var ErrBAMUnsupported = errors.New("writing BAM requires samtools on PATH")

// lookPath locates external tools; tests replace it to simulate missing tools.
var lookPath = exec.LookPath

// samReadGroupID is the read group assigned to every record by WriteSAM.
const samReadGroupID = "synthetic"

// samPlatform maps a sequencing platform to its SAM @RG PL value.
func samPlatform(p SequencingPlatform) string {
	switch p {
	case IlluminaNovaSeq6000, IlluminaNextSeq2000, IlluminaMiSeq:
		return "ILLUMINA"
	case PacBioRevio:
		return "PACBIO"
	case ONTPromethION24:
		return "ONT"
	case MGI_DNBSEQ_T20x2:
		return "DNBSEQ"
	case ElementAVITI:
		return "ELEMENT"
	default:
		return "OTHER"
	}
}

// WriteSAM writes data as an unaligned SAM file: an @HD/@SQ/@RG/@PG header
// and one unmapped record per read (FLAG 4, RNAME *, POS 0, MAPQ 0, CIGAR *)
// tagged with the read group. The @SQ line describes chr1 as the
// concatenation of all reads, matching the reference written by
// WriteReferenceFromData.
func (f *E2EFramework) WriteSAM(data *SyntheticData, filename string) error {
	if data == nil || len(data.Sequences) == 0 {
		return fmt.Errorf("no sequences in synthetic data")
	}
	refLen := 0
	for _, seq := range data.Sequences {
		refLen += len(seq)
	}

	var b strings.Builder
	b.WriteString("@HD\tVN:1.6\tSO:unsorted\n")
	fmt.Fprintf(&b, "@SQ\tSN:chr1\tLN:%d\n", refLen)
	sample := data.Population
	if sample == "" {
		sample = "synthetic"
	}
	fmt.Fprintf(&b, "@RG\tID:%s\tSM:%s\tPL:%s\n", samReadGroupID, sample, samPlatform(data.Platform))
	b.WriteString("@PG\tID:phantom-science\tPN:phantom-science\n")
	for i, seq := range data.Sequences {
		name := fmt.Sprintf("read_%d", i)
		if i < len(data.Headers) {
			if fields := strings.Fields(strings.TrimPrefix(data.Headers[i], "@")); len(fields) > 0 {
				name = fields[0]
			}
		}
		qual := "*"
		if i < len(data.QualityScores) && len(data.QualityScores[i]) == len(seq) {
			qual = string(data.QualityScores[i]) // already Phred+33 encoded
		}
		seqStr := string(seq)
		if seqStr == "" {
			seqStr = "*"
		}
		fmt.Fprintf(&b, "%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\tRG:Z:%s\n", name, seqStr, qual, samReadGroupID)
	}
	return os.WriteFile(filename, []byte(b.String()), 0600)
}

// WriteBAM writes data as an unaligned BAM file. It writes the SAM produced
// by WriteSAM to a temporary file and converts it with
// "samtools view -b -o filename". If samtools is not on PATH it returns
// ErrBAMUnsupported without writing anything.
func (f *E2EFramework) WriteBAM(data *SyntheticData, filename string) error {
	samtools, err := lookPath("samtools")
	if err != nil {
		return ErrBAMUnsupported
	}

	tmp, err := os.CreateTemp(filepath.Dir(filename), filepath.Base(filename)+".*.sam")
	if err != nil {
		return fmt.Errorf("create temporary SAM: %w", err)
	}
	samFile := tmp.Name()
	tmp.Close()
	defer os.Remove(samFile)

	if err := f.WriteSAM(data, samFile); err != nil {
		return err
	}
	out, err := exec.Command(samtools, "view", "-b", "-o", filename, samFile).CombinedOutput() // #nosec G204 -- samtools resolved via LookPath, paths are caller-supplied files
	if err != nil {
		return fmt.Errorf("samtools view -b: %v: %s", err, strings.TrimSpace(string(out)))
	}
	return nil
}
