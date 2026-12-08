package genomics

// Output extension points: read headers, file names, stream wrapping, file
// finalisation and read observers (#12, #16).
//
// Contract:
//
//   - checkOutput validates the platform and output settings before any
//     output is written. Planned-but-missing features wrap ErrNotImplemented.
//   - headerFormatter is called once per output stream and returns a function
//     called once per read (each mate separately) with the stream's generator
//     and the read's record (provenance, Seq and Qual already final). It
//     returns the read name and header comment; the header line is
//     "@name comment". It may also set platform fields on rec (Channel,
//     StartTime, Duration) for observers. It must draw only from r. The
//     pipeline appends "\tRG:Z:<id>" to the comment when a read group is set,
//     then, with the read-ID labels enabled, the tab-separated SAM-style
//     fields "\tXC:Z:<customer>" and "\tXD:Z:<dataset>" (see
//     fingerprinting.ReadTags); the read name is never changed. The default
//     writes Illumina 1.8+ headers
//     "<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y> <mate>:N:0:1"
//     (illumina.Names, #46): instrument_id, run_id and flowcell_id when set
//     (a run_id that is a run folder name gives the others), else NovaSeq
//     6000 values derived from the seed; lane (default 1); and, for read
//     (pair) n of the flow cell in output order, a well of its own on the
//     tiles of flow_cell_type (default S4), so that names are unique and
//     the same for both mates. Where a read came from is in the truth
//     table, not its name.
//   - maxPhred caps Phred scores when they are encoded as ASCII (Phred+33).
//   - outputPath returns the file written for one batch and mate (mate is 1,
//     or 2 for the second file of a paired-end batch).
//   - wrapOutput wraps every output stream (each file, or the GenerateToWriter
//     writer) before records are written, e.g. for streaming compression. The
//     pipeline closes the returned writer (not the underlying one) when the
//     stream is complete. The default passes writes through.
//   - finalize runs on each closed output file and returns the path of the
//     finished file (which may differ, e.g. after renaming). Nothing edits a
//     file after it is written: a fingerprint is carried by the seed
//     (engine_fingerprint.go), never by changing the data.
//   - observer returns the run's ReadObserver (nil for none, the default). It
//     is opened once per GenerateToWriter / GenerateFASTQFile call, sees
//     every written read, and is closed at the end of that call (e.g. to
//     write an ONT sequencing_summary.txt). Generate instead opens one
//     summaryObserver per output unit, writing to a part file, and
//     concatenates the parts in unit order (see generateRun), so parallel
//     generation gives the same summary.
//
// Oxford Nanopore output (Platform "ont", #12):
//
//   - Headers are MinKNOW's: "@<uuid4> runid=<hex> read=<n> ch=<channel>
//     start_time=<RFC 3339> flow_cell_id=<id> protocol_group_id=<id>
//     sample_id=<id>" (see package nanopore for the per-channel timing
//     model). Read-ID labels, when enabled, follow as tab-separated
//     SAM-style fields (XC:Z:, XD:Z:), as for Illumina.
//   - Reads are single-end; paired_end is rejected. Phred scores are capped
//     at 50 (Dorado's maximum) instead of Illumina's 41.
//   - The observer writes sequencing_summary.txt: for file output to
//     Output.SummaryFile (default "sequencing_summary.txt") in the output
//     directory; for GenerateToWriter only when Output.SummaryFile is set
//     (relative to the output directory when one is configured, else to the
//     working directory). Each call truncates the summary, so callers that
//     write one file per GenerateFASTQFile call get the last call's reads.
//   - Default file names are "<sample>_<flowcell>_<run8>_<n>.fastq", n
//     0-based as in MinKNOW.
//
// Compression "gzip" (any platform): files are named "<name>.gz" and the
// stream is gzip-compressed while it is written (wrapOutput). GeneratedFiles
// lists the final .gz paths. GenerateToWriter output is gzip-compressed as a
// stream.
//
// Output.FilePattern (any platform) names output files with placeholders
// {sample_name}, {flowcell_id}, {run_id} (8 characters for ONT, as MinKNOW
// file names), {file_number} (0-based batch), {barcode} ("barcode01"),
// {lane} and {mate}. Multi-batch runs need {file_number}, paired-end runs
// {mate}; ".gz" is appended for gzip output when the pattern lacks it.

import (
	"compress/gzip"
	"crypto/sha256"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"

	"math/rand/v2"

	"github.com/scttfrdmn/phantom-science/internal/fingerprinting"
	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
	"github.com/scttfrdmn/phantom-science/internal/genomics/nanopore"
	"github.com/scttfrdmn/phantom-science/internal/genomics/seqread"
	"github.com/scttfrdmn/phantom-science/internal/security"
	"github.com/scttfrdmn/phantom-science/internal/storage/s3sink"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// Platform names for SequencerConfig.Platform.
const (
	platformIllumina = "illumina"
	platformONT      = "ont"
)

// maxIlluminaPhred is the highest Phred score written for Illumina reads ('J').
const maxIlluminaPhred = 41

// maxONTPhred is the highest Phred score written for ONT reads (Dorado caps
// its quality scores at 50, 'S').
const maxONTPhred = 50

// Output compression names for OutputSpec.Compression.
const (
	compressionNone = "none"
	compressionGzip = "gzip"
)

// defaultONTFilePattern names ONT output files when no pattern is set.
const defaultONTFilePattern = "{sample_name}_{flowcell_id}_{run_id}_{file_number}.fastq"

// defaultBarcode is the {barcode} file-name placeholder value.
const defaultBarcode = "barcode01"

// ReadObserver sees every read the pipeline writes. Implementations must be
// safe for concurrent use: output streams may be generated in parallel.
type ReadObserver interface {
	// ObserveRead is called after rec has been written. rec and its slices
	// are only valid during the call.
	ObserveRead(rec *seqread.Record) error
	// Close is called once when the run's output is complete.
	Close() error
}

// platform returns the normalised platform name ("" means illumina).
func (e *Engine) platform() string {
	p := strings.ToLower(e.config.Platform)
	if p == "" {
		return platformIllumina
	}
	return p
}

func (e *Engine) isONT() bool { return e.platform() == platformONT }

// gzipOutput reports whether output is gzip-compressed.
func (e *Engine) gzipOutput() bool {
	return strings.EqualFold(e.config.Output.Compression, compressionGzip)
}

// checkOutput validates the platform and output configuration.
func (e *Engine) checkOutput() error {
	if err := e.checkIllumina(); err != nil {
		return err
	}
	switch e.platform() {
	case platformIllumina:
	case platformONT:
		if e.config.PairedEnd {
			return fmt.Errorf("platform %q reads are single-end: paired_end is not supported", e.config.Platform)
		}
		if err := e.ontRunInfo().Validate(); err != nil {
			return err
		}
	default:
		return fmt.Errorf("unknown platform %q: want illumina or ont", e.config.Platform)
	}
	if s3sink.IsURI(e.config.OutputDir) {
		if _, err := s3sink.ParseURI(e.config.OutputDir); err != nil {
			return fmt.Errorf("output_dir: %w", err)
		}
	}
	out := e.config.Output
	switch c := strings.ToLower(out.Compression); c {
	case "", compressionNone, compressionGzip:
	default:
		return fmt.Errorf("unknown output compression %q: want none or gzip", out.Compression)
	}
	if out.SummaryFile != "" {
		if !e.isONT() {
			return fmt.Errorf("output summary_file is only written for platform ont")
		}
		if filepath.Base(out.SummaryFile) != out.SummaryFile || out.SummaryFile == "." || out.SummaryFile == ".." {
			return fmt.Errorf("output summary_file %q must be a file name (it is written in the output directory)", out.SummaryFile)
		}
	}
	return e.checkFilePattern()
}

// ontRunInfo returns the ONT run metadata, with defaults derived from the
// run seed.
func (e *Engine) ontRunInfo() nanopore.RunInfo {
	o := e.config.ONT
	flowCell := o.FlowCellID
	if flowCell == "" {
		flowCell = e.config.FlowCellID
	}
	return nanopore.RunInfo{
		RunID:           o.RunID,
		FlowCellID:      flowCell,
		ProtocolGroupID: o.ProtocolGroupID,
		SampleID:        e.config.SampleName,
		Channels:        o.Channels,
		SpeedBPS:        o.SpeedBPS,
	}.WithDefaults(e.seed)
}

// slotBases is the read length the ONT channel model sizes each output
// stream's time window for: the fixed read length, or, for distributions,
// twice the largest configured length scale capped at Max. Reads longer
// than this may overlap the next file's reads on the same channel (see
// nanopore.ChannelModel).
func (e *Engine) slotBases() int {
	d := e.config.ReadLengthDistribution
	if d.Dist == "" || d.Dist == types.ReadLengthFixed {
		return max(e.config.ReadLength, 1)
	}
	n := 2 * max(e.config.ReadLength, d.N50, d.Median, int(d.Mean+float64(2*d.SD)), 1)
	if d.Max > 0 && n > d.Max {
		n = d.Max
	}
	return n
}

// headerFormatter returns the per-read header function for the platform.
func (e *Engine) headerFormatter() (func(r *rand.Rand, rec *seqread.Record) (name, comment string), error) {
	if e.isONT() {
		return nanopore.NewHeaderFormatter(e.ontRunInfo(), e.config.ReadsPerBatch, e.slotBases()), nil
	}
	names := e.illuminaNames()
	per := int64(e.config.ReadsPerBatch)
	return func(_ *rand.Rand, rec *seqread.Record) (string, string) {
		g := int64(rec.Batch-1)*per + int64(rec.Index-1)
		return names.Name(g), strconv.Itoa(rec.Mate) + ":N:0:1"
	}, nil
}

// lane returns the Illumina lane: the configured one, or 1.
func (e *Engine) lane() int { return max(e.config.Lane, 1) }

// Seed tags of the Illumina run identity (#46).
const (
	instrumentTag = "illumina instrument"
	runTag        = "illumina run"
	positionsTag  = "illumina positions"
)

// nameSeed returns a seed for the run identity derived from seed through
// SHA-256, so that names, which every file shows, reveal nothing of the
// run seed (a keyed-seed run's is secret, see recordedSeed).
func nameSeed(seed uint64, tag string) uint64 {
	h := sha256.New()
	h.Write([]byte(tag)) // #nosec G104 -- hash writes do not fail
	var b [8]byte
	binary.BigEndian.PutUint64(b[:], seed)
	h.Write(b[:]) // #nosec G104
	return binary.BigEndian.Uint64(h.Sum(nil))
}

// illuminaRun returns the run's Illumina instrument, run number and
// flow-cell ID: instrument_id and flowcell_id when set, else those of a
// run_id that is a run folder name (YYMMDD_<instrument>_<run>_<flow
// cell>), else NovaSeq 6000 values derived from the seed (the instrument
// from the run's, the rest from the flow cell's).
func (e *Engine) illuminaRun() (instrument string, run int, flowCell string) {
	c := e.config
	instrument, run, flowCell, _ = illumina.ParseRunFolder(c.RunID)
	root := e
	for root.parent != nil {
		root = root.parent
	}
	if c.InstrumentID != "" {
		instrument = c.InstrumentID
	} else if instrument == "" {
		instrument = illumina.DefaultInstrument(nameSeed(root.seed, instrumentTag))
	}
	dRun, dFlowCell := illumina.DefaultRun(nameSeed(e.seed, runTag), illumina.FlowCellOf(c.FlowCellType))
	if run == 0 {
		run = dRun
	}
	if c.FlowCellID != "" {
		flowCell = c.FlowCellID
	} else if flowCell == "" {
		flowCell = dFlowCell
	}
	return instrument, run, flowCell
}

// illuminaNames returns the read names of the flow cell's Illumina reads.
func (e *Engine) illuminaNames() *illumina.Names {
	instrument, run, flowCell := e.illuminaRun()
	return illumina.NewNames(instrument, run, flowCell, e.lane(), illumina.FlowCellOf(e.config.FlowCellType),
		e.plannedReads(), nameSeed(e.seed, positionsTag))
}

// plannedReads returns the reads (pairs) the flow cell's plan writes: exact
// for a number of files or reads, estimated for a bases target.
func (e *Engine) plannedReads() int64 {
	p := e.outputPlan()
	switch {
	case p.units > 0:
		return int64(p.units-1)*int64(p.perUnit) + int64(p.reads(p.units))
	case p.bases > 0:
		per, _ := e.pairBasesEstimate()
		return (p.bases + per - 1) / max(per, 1)
	}
	return int64(p.perUnit)
}

// readTags returns the read-ID label fields appended to every header
// comment ("\tXC:Z:<customer>\tXD:Z:<dataset>" without the leading tab), or
// "" when the labels are off. They are visible labels, not a fingerprint:
// they are written only when customer_fingerprint or dataset_fingerprint is
// set.
func (e *Engine) readTags() string {
	fp := e.config.Fingerprinting
	if !fp.Enable {
		return ""
	}
	var cust, ds string
	if fp.CustomerFingerprint {
		cust = e.customerID
	}
	if fp.DatasetFingerprint {
		ds = e.config.DatasetID
	}
	return strings.Join(fingerprinting.ReadTags(cust, ds), "\t")
}

// maxPhred returns the highest Phred score encoded in FASTQ output: for
// binned Illumina qualities the profile's top value when it is above
// maxIlluminaPhred (HiSeq X's Q42, #39).
func (e *Engine) maxPhred() byte {
	if e.isONT() {
		return maxONTPhred
	}
	if e.binnedQualities() {
		if prof, err := e.illuminaProfile(); err == nil {
			if b := prof.Bins(); len(b) > 0 && b[len(b)-1] > maxIlluminaPhred {
				return b[len(b)-1]
			}
		}
	}
	return maxIlluminaPhred
}

// placeholderRE matches one {name} file-pattern placeholder.
var placeholderRE = regexp.MustCompile(`\{([^{}]*)\}`)

// filePattern returns the configured or platform default file pattern, or
// "" for the Illumina default names.
func (e *Engine) filePattern() string {
	if p := e.config.Output.FilePattern; p != "" {
		return p
	}
	if e.isONT() {
		return defaultONTFilePattern
	}
	return ""
}

// expandPattern substitutes the file-pattern placeholders for batch and mate.
func (e *Engine) expandPattern(pattern string, batch, mate int) (string, error) {
	c := e.config
	var info nanopore.RunInfo
	if e.isONT() {
		info = e.ontRunInfo()
	}
	var err error
	name := placeholderRE.ReplaceAllStringFunc(pattern, func(m string) string {
		key := m[1 : len(m)-1]
		var v string
		switch key {
		case "sample_name":
			v = c.SampleName
		case "flowcell_id", "flow_cell_id":
			v = info.FlowCellID
			if !e.isONT() {
				_, _, v = e.illuminaRun()
			}
		case "run_id":
			v = info.ShortRunID()
			if !e.isONT() {
				v = c.RunID
			}
		case "file_number":
			v = strconv.Itoa(batch - 1)
		case "barcode":
			v = defaultBarcode
		case "lane":
			v = strconv.Itoa(e.lane())
		case "mate":
			v = strconv.Itoa(mate)
		default:
			err = errors.Join(err, fmt.Errorf("unknown placeholder %s (want {sample_name}, {flowcell_id}, {run_id}, {file_number}, {barcode}, {lane} or {mate})", m))
			return m
		}
		if v == "" {
			err = errors.Join(err, fmt.Errorf("placeholder %s has no value for this configuration", m))
		}
		return v
	})
	if err != nil {
		return "", fmt.Errorf("output file_pattern %q: %w", pattern, err)
	}
	if strings.ContainsAny(name, "{}") {
		return "", fmt.Errorf("output file_pattern %q: unbalanced braces", pattern)
	}
	return name, nil
}

// checkFilePattern validates the file pattern: known placeholders, a plain
// file name, and distinct names for every batch and mate.
func (e *Engine) checkFilePattern() error {
	pattern := e.filePattern()
	if pattern == "" {
		return nil
	}
	name, err := e.expandPattern(pattern, 1, 1)
	if err != nil {
		return err
	}
	if name == "" || name == "." || name == ".." || filepath.Base(name) != name {
		return fmt.Errorf("output file_pattern %q must give a file name without directories, got %q", pattern, name)
	}
	if e.multiFile() && !strings.Contains(pattern, "{file_number}") {
		return fmt.Errorf("output file_pattern %q needs {file_number}: the run writes more than one file (total_batches %d, total_reads %d, total_bases %d)", pattern, e.config.TotalBatches, e.config.TotalReads, e.config.TotalBases)
	}
	if e.config.PairedEnd && !strings.Contains(pattern, "{mate}") {
		return fmt.Errorf("output file_pattern %q needs {mate} for paired-end output", pattern)
	}
	if !e.gzipOutput() && strings.HasSuffix(name, ".gz") {
		return fmt.Errorf("output file_pattern %q ends in .gz but compression is not gzip", pattern)
	}
	return nil
}

// outputPath returns the FASTQ file for batch and mate: the file the
// pipeline writes, which for compress-after-embed output is the plain file
// that finalize compresses.
func (e *Engine) outputPath(batch, mate int) string {
	c := e.config
	var name string
	if pattern := e.filePattern(); pattern != "" {
		name, _ = e.expandPattern(pattern, batch, mate) // validated by checkOutput
	} else if c.PairedEnd {
		name = fmt.Sprintf("%s_S1_L%03d_R%d_%03d.fastq", c.SampleName, e.lane(), mate, batch)
	} else {
		name = fmt.Sprintf("%s_S1_L%03d_%03d.fastq", c.SampleName, e.lane(), batch)
	}
	if e.gzipOutput() {
		name = gzName(name)
	}
	return filepath.Join(c.OutputDir, name)
}

// wrapOutput wraps an output stream before records are written to it.
func (e *Engine) wrapOutput(w io.Writer) (io.WriteCloser, error) {
	if e.gzipOutput() {
		return gzip.NewWriter(w), nil
	}
	return nopWriteCloser{w}, nil
}

// finalize finishes a closed output file and returns its final path.
func (e *Engine) finalize(path string) (string, error) {
	if !e.gzipOutput() {
		return path, nil
	}
	final := gzName(path)
	if final != path { // compressed while written, under a caller-chosen plain name
		if err := os.Rename(path, final); err != nil {
			os.Remove(path) // #nosec G104 -- best effort cleanup; the error is returned
			return "", fmt.Errorf("renaming %s: %w", filepath.Base(path), err)
		}
	}
	return final, nil
}

// gzName returns name with a ".gz" suffix.
func gzName(name string) string {
	if strings.HasSuffix(name, ".gz") {
		return name
	}
	return name + ".gz"
}

// observer returns the run's read observer, or nil for none.
func (e *Engine) observer() (ReadObserver, error) {
	if !e.isONT() {
		return nil, nil
	}
	explicit := e.config.Output.SummaryFile
	outDir := e.config.OutputDir
	open := func(rec *seqread.Record) (io.WriteCloser, error) {
		name := explicit
		if name == "" {
			if rec.File == "" {
				return nil, nil // streamed output: no summary unless requested
			}
			name = nanopore.SummaryFileName
		}
		return security.SecureFileCreate(filepath.Join(outDir, name), outDir)
	}
	return nanopore.NewSummaryWriter(e.ontRunInfo(), e.maxPhred(), open, e.summaryFileName), nil
}

// summaryFileName is the filename_fastq value of a read written to file.
func (e *Engine) summaryFileName(file string) string {
	if file == "" {
		return ""
	}
	if e.gzipOutput() {
		return gzName(filepath.Base(file))
	}
	return filepath.Base(file)
}

// summaryObserver returns a summary writer for one output unit of Generate,
// writing its rows (with a header line) to part; Generate concatenates the
// parts in unit order, so the summary does not depend on scheduling.
func (e *Engine) summaryObserver(part string) ReadObserver {
	dir := e.config.OutputDir
	open := func(*seqread.Record) (io.WriteCloser, error) { return security.SecureFileCreate(part, dir) }
	return nanopore.NewSummaryWriter(e.ontRunInfo(), e.maxPhred(), open, e.summaryFileName)
}

type nopWriteCloser struct{ io.Writer }

func (nopWriteCloser) Close() error { return nil }
