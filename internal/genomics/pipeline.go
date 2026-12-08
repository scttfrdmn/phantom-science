package genomics

// The shared per-read pipeline used by file output (Generate,
// GenerateFASTQFile) and streamed output (GenerateToWriter).
//
// Per output stream the hooks are instantiated once (lengthSampler,
// qualityModel, errorModel, headerFormatter; see engine_readlen.go,
// engine_errors.go and engine_output.go). Then, per read (pair), in this
// draw order:
//
// Single-end, legacy qualities (ONT, and Illumina quality_model linear):
//
//	shared: L → (region) read start
//	r:      L+slack bases → qualities (unless HMM gave them) → variants →
//	        trim to L → errors → header
//
// Single-end, binned Illumina qualities:
//
//	shared: L → (region) read start
//	r:      L+slack bases → variants → trim to L → qualities → errors → header
//
// Paired-end (Illumina): each pair is the two ends of one fragment.
//
//	shared: L → insert size F (≥ L) → (region) fragment start →
//	        F+slack fragment bases → variants, applied once → trim to F →
//	        (binned qualities) both mates' quality classes
//	per mate, from r: R1 = frag[:L], R2 = revcomp(frag[F−L:]) →
//	        qualities (of that mate, in its class) → errors → header
//
// Each stream draws only from its own generator (see rng.go), so output is a
// pure function of (seed, configuration, stream ID). The "shared" generator
// is the stream itself when one stream holds both mates (interleaved
// output) or the read is single-end, else the batch's pair stream, so the R1
// and R2 files of a batch regenerate the same fragments independently. For
// paired file output the HMM model (when configured) is seeded from the pair
// stream for the same reason. Fragment HMM qualities are not used: each
// mate's qualities come from the quality model.
//
// With a FragmentSampler (reference_path, see engine_reference.go) the bases
// of every read (pair) come from it instead, drawn from the shared stream:
// single-end, shared: L → sampled read of L bases (+ positioned variants),
// then qualities and errors from r; paired-end, shared: L → F → sampled
// fragment of F bases (+ variants) → quality classes, then the mates as
// above.
//
// Output-size targets, flow cells and parallel file generation (#16) are at
// the end of this file (see generateRun).

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"math/rand/v2"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"sync/atomic"
	"time"

	"github.com/scttfrdmn/phantom-science/internal/genomics/authenticity"
	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/scttfrdmn/phantom-science/internal/genomics/nanopore"
	"github.com/scttfrdmn/phantom-science/internal/genomics/seqread"
	"github.com/scttfrdmn/phantom-science/internal/security"
	"github.com/scttfrdmn/phantom-science/internal/storage/s3sink"
)

// ErrNotImplemented marks configuration values for planned features that the
// engine does not support yet. Test with errors.Is.
var ErrNotImplemented = errors.New("not implemented yet")

// errAborted stops speculative generation that the run no longer needs.
var errAborted = errors.New("generation aborted")

// checkScale validates the output-size targets, flow cells and workers.
func (e *Engine) checkScale() error {
	c := e.config
	switch {
	case c.TotalBases < 0:
		return fmt.Errorf("invalid total_bases %d", c.TotalBases)
	case c.TotalReads < 0:
		return fmt.Errorf("invalid total_reads %d", c.TotalReads)
	case c.TotalBases > 0 && c.TotalReads > 0:
		return fmt.Errorf("set total_bases or total_reads, not both")
	case c.FlowCells < 0:
		return fmt.Errorf("invalid flow_cells %d", c.FlowCells)
	case c.Workers < 0:
		return fmt.Errorf("invalid workers %d", c.Workers)
	}
	if limit := c.MaxOutputBases(); limit > 0 && c.TotalBases > limit {
		return fmt.Errorf("total_bases %d exceeds the max output of %d bases per flow cell (max_output_gb / max_output_tb)", c.TotalBases, limit)
	}
	if c.FlowCells > 1 && e.isONT() {
		for name, v := range map[string]string{"ont.run_id": c.ONT.RunID, "ont.flow_cell_id": c.ONT.FlowCellID, "flowcell_id": c.FlowCellID} {
			if v != "" {
				return fmt.Errorf("%s %q cannot be shared by %d flow cells: leave it unset to derive one per flow cell from the seed", name, v, c.FlowCells)
			}
		}
	}
	return nil
}

// checkExtensions validates every configured extension before any output is
// written, so unsupported settings fail fast with a clear error.
func (e *Engine) checkExtensions() error {
	if e.fpErr != nil {
		return e.fpErr
	}
	if e.seedErr != nil {
		return e.seedErr
	}
	if e.modelErr != nil {
		return e.modelErr
	}
	if e.refErr != nil {
		return e.refErr
	}
	if e.varErr != nil {
		return e.varErr
	}
	if err := e.config.Sample.Validate(); err != nil {
		return fmt.Errorf("sample: %w", err)
	}
	if err := e.checkScale(); err != nil {
		return err
	}
	if err := e.checkOutput(); err != nil {
		return err
	}
	_, err := e.newPipeline(GenerateOpts{}, nil)
	return err
}

// readPipeline holds one output stream's hooks and prepared variants.
type readPipeline struct {
	e            *Engine
	sampleLength func(r *rand.Rand) int
	fixedLength  bool
	qualities    func(r *rand.Rand, seq []byte, n, mate int, d illumina.ReadDraw) []byte
	// pairDraws, when set, draws both mates' quality classes of a pair,
	// and their channel values, from its shared stream (binned Illumina
	// qualities), given its fragment and read length.
	pairDraws   func(r *rand.Rand, frag []byte, n int) [2]illumina.ReadDraw
	applyErrors func(r *rand.Rand, seq, qual []byte) ([]byte, []byte)
	// indels, when set, makes Illumina indel errors (#30): each read takes
	// its bases from its template (the fragment, or the single-end read)
	// with the errors, before its qualities are drawn.
	indels *illumina.IndelModel
	// heads are the profile's head cycles of read 1 and read 2
	// (illumina.QualityParams.HeadCycles, #39), whose qualities indel
	// errors keep.
	heads    [2]int
	header   func(r *rand.Rand, rec *seqread.Record) (string, string)
	observer ReadObserver
	maxPhred byte
	// legacy selects the single-end flow that draws qualities before variant
	// injection (ONT, linear Illumina qualities); binned Illumina qualities
	// are drawn per read after it.
	legacy bool
	// inserts samples paired-end fragment lengths (nil for single-end).
	inserts *illumina.InsertSampler
	// gcBias keeps paired-end fragments from the FragmentSampler by their
	// GC (#36); nil keeps every fragment.
	gcBias *illumina.GCBias
	// through makes the profile's share of paired-end inserts shorter than
	// the read, whose mates read on into the adapter (#36), with the
	// profile's quality values bins; nil makes none.
	through *illumina.ReadThrough
	// failure fails the profile's share of reads 2 (#36); nil fails none.
	failure *illumina.Read2Failure
	bins    []byte
	// fragments, when set, supplies fragment bases (and their reference
	// position) in place of the HMM model or uniform bases.
	fragments FragmentSampler
	// tags is appended to every header comment: the read-ID fingerprint
	// tags ("\tXC:Z:<customer>\tXD:Z:<dataset>"), or "".
	tags string

	// model generates bases (nil: uniform random bases). It is the
	// stream's own instance for file output.
	model authenticity.SequenceGenerator
	// admit, when set, is asked before each read (pair) is written with its
	// total bases; false stops the batch before that read.
	admit func(bases int64) bool
	// tally, when set, is told the total bases of each written read (pair).
	tally func(bases int)
	// abort, when set and true, stops the batch with errAborted.
	abort *atomic.Bool

	sampleID string
	region   *GenomicRegion
	// positioned holds the variants applied by coordinate (region mode);
	// nil for none.
	positioned *posVariants
	// refVars holds the positioned variants of reference mode, by contig
	// (see engine_reference.go); nil for none.
	refVars *refVariants
	// origin is the position of the last read (pair) placed on a reference
	// or region; truth, when set, receives one truth-table line per such
	// read (pair).
	origin origin
	truth  *bufio.Writer
	// blind holds position-blind variants; blindSlack is their total
	// deletion length.
	blind      []VariantRecord
	blindSlack int
	// planted, when set, collects the alleles written into the read (pair)
	// being generated, and variants receives them as variants-table lines
	// (file output with variants; see engine_variants.go).
	planted  *plantLog
	variants *bufio.Writer
	// draws is the scratch space of positioned-variant allele draws.
	draws siteDraws
	// unmet counts the stream's unmet variant draws (see
	// countUnmetDraws). The caller adds them to the run's count for output
	// it keeps: once per fragment, not for read 2's file, which regenerates
	// read 1's fragments, nor for units discarded or cut.
	unmet int

	pending []seqread.Record // the mates of the read being written
}

// FragmentSampler supplies the bases of one fragment (or single-end read)
// of n bases: seq is the fragment as read 1 reads it, chrom and start (0-based)
// its reference position, and minus reports that seq is the reverse
// complement of the reference there. It must draw only from r. It is the
// hook for sampling reads from a reference genome; nil (the default) uses
// the HMM model or uniform bases.
type FragmentSampler func(r *rand.Rand, n int) (chrom string, start int64, minus bool, seq []byte, err error)

// newPipeline instantiates the hooks for one output stream.
func (e *Engine) newPipeline(opts GenerateOpts, obs ReadObserver) (*readPipeline, error) {
	p := &readPipeline{e: e, observer: obs, sampleID: opts.SampleID, region: opts.RefRegion, maxPhred: e.maxPhred(),
		fixedLength: e.fixedLengthReads(), legacy: !e.binnedQualities(), fragments: e.fragments, tags: e.readTags()}
	p.draws.genotyped = e.config.VariantsSample != "" // planting a sample's genotypes (#42)
	var err error
	if p.sampleLength, err = e.lengthSampler(); err != nil {
		return nil, err
	}
	p.sampleLength = e.fitLengths(p.sampleLength)
	if p.qualities, err = e.qualityModel(); err != nil {
		return nil, err
	}
	p.pairDraws = e.pairDraws()
	if p.applyErrors, err = e.errorModel(); err != nil {
		return nil, err
	}
	if p.indels, err = e.indelModel(); err != nil {
		return nil, err
	}
	if p.indels != nil {
		prof, err := e.illuminaProfile()
		if err != nil {
			return nil, err
		}
		p.heads = [2]int{prof.Read1.HeadCycles(), prof.Read2.HeadCycles()}
	}
	if p.header, err = e.headerFormatter(); err != nil {
		return nil, err
	}
	if e.config.PairedEnd {
		spec, err := e.insertSizes()
		if err != nil {
			return nil, err
		}
		if p.inserts, err = illumina.NewInsertSampler(spec); err != nil {
			return nil, err
		}
		if p.gcBias, err = e.gcBias(); err != nil {
			return nil, err
		}
		if p.through, err = e.readThrough(); err != nil {
			return nil, err
		}
		if p.failure, err = e.read2Failure(); err != nil {
			return nil, err
		}
		if p.through != nil || p.failure != nil {
			prof, err := e.illuminaProfile()
			if err != nil {
				return nil, err
			}
			p.bins = prof.Bins()
		}
	}
	if e.ref != nil {
		if p.region != nil {
			return nil, fmt.Errorf("a reference region (RefRegion) cannot be combined with reference_path: set reference_region instead")
		}
		return p, nil // variants: see referenceVariants
	}
	var positioned []VariantRecord
	for _, v := range opts.Variants {
		if len(v.Ref) == 0 || len(v.Alt) == 0 {
			continue
		}
		if p.region == nil {
			p.blind = append(p.blind, v)
			p.blindSlack += max(0, len(v.Ref)-len(v.Alt))
			continue
		}
		if v.Chromosome == "" || v.Position <= 0 || !sameChromosome(v.Chromosome, p.region.Chromosome) {
			continue // region mode applies only positioned variants on the region's chromosome
		}
		positioned = append(positioned, v)
	}
	if len(positioned) > 0 {
		p.positioned = newPosVariants(positioned)
	}
	return p, nil
}

// sameChromosome compares chromosome names, ignoring a "chr" prefix. An
// empty region chromosome matches every variant.
func sameChromosome(a, region string) bool {
	if region == "" {
		return true
	}
	return strings.TrimPrefix(a, "chr") == strings.TrimPrefix(region, "chr")
}

// batchSpec says what one writeBatch call writes.
type batchSpec struct {
	batch int
	reads int   // reads (pairs) to write
	mates []int // {1} or {2} for one file of a batch, {1, 2} for interleaved pairs
	file  string
	// shared draws the per-read values both mates share: the read length,
	// and for paired-end reads the fragment (insert size, start, bases and
	// variant alleles); for single-end reads, in region mode, the read start.
	shared *rand.Rand
}

// writeBatch writes one batch of reads to bw, drawing from r (and s.shared).
// file is the output file name recorded on each read ("" for streams). It
// reports whether p.admit stopped the batch early.
func (p *readPipeline) writeBatch(bw *bufio.Writer, r *rand.Rand, s batchSpec, serial *int64) (stopped bool, err error) {
	rec := seqread.Record{Batch: s.batch, ReadGroup: p.sampleID, File: s.file}
	if p.region != nil {
		rec.Positioned = true
		rec.Chromosome = p.region.Chromosome
	}
	for readNum := 1; readNum <= s.reads; readNum++ {
		if p.abort != nil && p.abort.Load() {
			return false, errAborted
		}
		p.planted.reset()
		length := p.sampleLength(s.shared)
		// frag is the pair's fragment, or for single-end reads from a
		// FragmentSampler the read itself; nil for other single-end reads.
		var frag []byte
		var readStart int64
		switch {
		case p.inserts != nil:
			frag, readStart, err = p.fragment(s.shared, length, &rec)
		case p.fragments != nil:
			frag, readStart, err = p.sampled(s.shared, length, &rec, p.fixedLength, nil)
		case p.region != nil:
			readStart, err = p.start(s.shared, length)
		}
		if err != nil {
			return false, err
		}
		if p.region != nil && p.fragments == nil {
			n := length
			if frag != nil {
				n = len(frag)
			}
			p.origin = origin{chrom: p.region.Chromosome, start: readStart, length: n}
		}
		draws := [2]illumina.ReadDraw{{Class: -1}, {Class: -1}}
		if p.inserts != nil && p.pairDraws != nil {
			draws = p.pairDraws(s.shared, frag, length)
		}
		failed := p.inserts != nil && p.failure != nil && p.failure.Fails(s.shared)
		rec.RefStart = readStart
		p.pending = p.pending[:0]
		var bases int
		for i, mate := range s.mates {
			var seq, qual []byte
			if frag != nil {
				n := length
				if p.inserts == nil {
					n = len(frag) // single-end: the whole read, which an indel may resize
				}
				var edits []illumina.Indel
				if failed && mate == 2 {
					seq, qual = p.failure.Read(r, n, p.bins)
				} else {
					seq, qual, edits = p.mate(r, frag, n, mate, draws[mate-1])
				}
				if p.inserts == nil && len(edits) > 0 {
					p.placeSingle(&rec, len(seq), edits)
				}
			} else if seq, qual, err = p.read(r, length, readStart); err != nil {
				return false, err
			}
			rec.Index, rec.Mate, rec.Serial = readNum, mate, *serial+int64(i)
			rec.Seq, rec.Qual = seq, qual
			rec.Name, rec.Comment = p.header(r, &rec)
			if p.sampleID != "" {
				rec.Comment = joinComment(rec.Comment, "RG:Z:"+p.sampleID)
			}
			if p.tags != "" {
				rec.Comment = joinComment(rec.Comment, p.tags)
			}
			p.pending = append(p.pending, rec)
			bases += len(seq)
		}
		if p.admit != nil && !p.admit(int64(bases)) {
			return true, nil
		}
		for i := range p.pending {
			if err := p.writeRecord(bw, &p.pending[i]); err != nil {
				return false, err
			}
			if p.observer != nil {
				if err := p.observer.ObserveRead(&p.pending[i]); err != nil {
					return false, fmt.Errorf("observing read: %w", err)
				}
			}
			*serial++
		}
		if p.truth != nil && rec.Positioned {
			writeTruth(p.truth, &p.pending[0], p.origin)
		}
		if p.variants != nil {
			writePlanted(p.variants, &p.pending[0], p.planted)
		}
		if p.tally != nil {
			p.tally(bases)
		}
	}
	return false, nil
}

// joinComment appends tab-separated fields to a header comment.
func joinComment(comment, fields string) string {
	if comment == "" {
		return fields
	}
	return comment + "\t" + fields
}

// start draws the 0-based start of a read (or fragment) of n bases in the
// region.
func (p *readPipeline) start(r *rand.Rand, n int) (int64, error) {
	span := p.region.End - p.region.Start - int64(n)
	if span <= 0 {
		return 0, fmt.Errorf("region [%s:%d-%d) too small for a read or fragment of %d bases (pass a wider --region / variants_region)",
			p.region.Chromosome, p.region.Start, p.region.End, n)
	}
	return p.region.Start + r.Int64N(span), nil
}

// fragment draws one paired-end fragment from r (the pair's shared stream):
// its insert size F >= length (or, with read-through, a short insert F <
// length at the profile's rate: one r.Float64() for every pair), its start
// in region mode, F bases with the variants applied once, trimmed back to
// F. With a FragmentSampler the bases and position come from it instead,
// and rec's position is set.
func (p *readPipeline) fragment(r *rand.Rand, length int, rec *seqread.Record) ([]byte, int64, error) {
	n, short := 0, false
	if p.through != nil {
		n, short = p.through.ShortInsert(r, length)
	}
	if !short {
		n = p.inserts.Sample(r, length)
	}
	if p.fragments != nil {
		return p.sampled(r, n, rec, true, p.gcBias)
	}
	var start int64
	if p.region != nil {
		var err error
		if start, err = p.start(r, n); err != nil {
			return nil, 0, err
		}
	}
	seq, _, err := p.bases(r, n, start, true, nil)
	return seq, start, err
}

// sampled returns n bases from the FragmentSampler, with the reference
// mode's positioned variants applied (see applyReferenceVariants; trim keeps
// the length at n), and records their position on rec and p.origin. With
// a GC bias, fragments of n bases are drawn until bias keeps one (one
// r.Float64() after each), before the variants are applied.
func (p *readPipeline) sampled(r *rand.Rand, n int, rec *seqread.Record, trim bool, bias *illumina.GCBias) ([]byte, int64, error) {
	chrom, start, minus, seq, err := p.fragments(r, n)
	for attempt := 1; err == nil && bias != nil && !bias.Kept(r, seq); attempt++ {
		if attempt == illumina.MaxGCAttempts {
			return nil, 0, fmt.Errorf("sampling a fragment: none of %d fragments of %d bases kept by the GC bias (illumina.gc_bias none turns it off)", attempt, n)
		}
		chrom, start, minus, seq, err = p.fragments(r, n)
	}
	if err != nil {
		return nil, 0, fmt.Errorf("sampling a fragment: %w", err)
	}
	if len(seq) != n {
		return nil, 0, fmt.Errorf("fragment sampler returned %d bases, want %d", len(seq), n)
	}
	rec.Positioned, rec.Chromosome, rec.RefStart = true, chrom, start
	p.origin = origin{chrom: chrom, start: start, minus: minus, length: n}
	if p.refVars != nil {
		if pv := p.refVars.byChrom[chromKey(chrom)]; pv != nil {
			seq = p.applyReferenceVariants(r, pv, p.origin, seq, trim)
		}
	}
	return seq, start, nil
}

// mate returns the bases and qualities of one mate of frag: R1 reads the
// first length bases, R2 the reverse complement of the last length bases.
// Qualities (of the pair's draw d: its class, -1 to draw it, and channel
// values) and errors come from r,
// the mate's stream. With indel errors (p.indels) the mate reads on into
// the fragment (R1 towards its end, R2 towards its start) to make up for
// deletions and reads fewer of its bases after insertions, so its length
// stays length; a single-end read from a reference reads on into the
// reference (fixed-length reads; variable-length reads change length
// instead). The indel errors are returned, in cycle order.
func (p *readPipeline) mate(r *rand.Rand, frag []byte, length, mate int, d illumina.ReadDraw) ([]byte, []byte, []illumina.Indel) {
	if p.through != nil && p.inserts != nil && len(frag) < length {
		seq, qual := p.throughMate(r, frag, length, mate, d)
		return seq, qual, nil
	}
	var seq []byte
	var edits []illumina.Indel
	switch {
	case p.indels != nil:
		tmpl, n := frag, length
		var more func(int) []byte
		switch {
		case mate == 2:
			tmpl = seqread.ReverseComplement(frag)
		case p.inserts == nil && !p.fixedLength:
			n = -1 // variable-length single-end reads keep the length the indels give them
		case p.inserts == nil:
			more = p.readOn(p.origin)
		}
		seq, edits = p.indels.Read(r, tmpl, n, more)
		length = len(seq)
	case mate == 2:
		seq = seqread.ReverseComplement(frag[len(frag)-length:])
	default:
		seq = append([]byte(nil), frag[:length]...)
	}
	qual := p.qualities(r, seq, length, mate, d)
	if len(edits) > 0 {
		p.indels.QualitiesAfter(r, qual, edits, p.heads[min(max(mate, 1), 2)-1])
	}
	if p.applyErrors != nil {
		seq, qual = p.applyErrors(r, seq, qual)
	}
	return seq, qual, edits
}

// throughMate returns one mate of a pair whose fragment is shorter than
// the read (#36): the insert's bases (reverse complemented for read 2)
// with the qualities and substitution errors of any read, then the
// read-through calls, drawn from p.through. The read-through bases stand
// in for the quality model's context past the insert. Short pairs get no
// indel errors.
func (p *readPipeline) throughMate(r *rand.Rand, frag []byte, length, mate int, d illumina.ReadDraw) ([]byte, []byte) {
	f := len(frag)
	seq := make([]byte, length)
	if mate == 2 {
		copy(seq, seqread.ReverseComplement(frag))
	} else {
		copy(seq, frag)
	}
	for c := f; c < length; c++ {
		seq[c] = p.through.Base(mate, c-f)
	}
	qual := p.qualities(r, seq, length, mate, d)
	if p.applyErrors != nil && f > 0 {
		s, q := p.applyErrors(r, seq[:f:f], qual[:f:f])
		copy(seq, s)
		copy(qual, q)
	}
	p.through.Read(r, mate, f, seq, qual, p.bins)
	return seq, qual
}

// readOn returns the template extension of a single-end read sampled from
// the reference at o: the reference bases that follow it in sequencing
// orientation (after its end on the plus strand, before its start, reverse
// complemented, on the minus strand), or none at the end of the loaded
// sequence or at an N. Positioned variants are not applied to them.
func (p *readPipeline) readOn(o origin) func(k int) []byte {
	if p.e.ref == nil {
		return nil
	}
	done := int64(0) // bases already handed out
	return func(k int) []byte {
		lo, hi := o.start+int64(o.length)+done, o.start+int64(o.length)+done+int64(k)
		if o.minus {
			lo, hi = o.start-done-int64(k), o.start-done
		}
		if lo < 0 {
			return nil
		}
		b, err := p.e.ref.Bases(o.chrom, lo, hi)
		if err != nil || !allACGT(b) {
			return nil
		}
		done += int64(k)
		if o.minus {
			return seqread.ReverseComplement(b)
		}
		return b
	}
}

// placeSingle updates the record of a single-end read of n bases with indel
// errors edits: its reference span (truth table, read position) and the
// offsets of its planted alleles become those of the read as written.
func (p *readPipeline) placeSingle(rec *seqread.Record, n int, edits []illumina.Indel) {
	o := p.origin
	n0 := o.length // the template bases sampled
	used := illumina.TemplateUsed(n, edits)
	if p.fragments != nil {
		if o.minus {
			o.start += int64(o.length - used)
			rec.RefStart = o.start
		}
		o.length = used
		p.origin = o
	}
	p.planted.remap(func(off, size int) (int, bool) {
		if !o.minus || p.fragments == nil {
			x := illumina.ReadOffset(off, edits)
			return x, x < n
		}
		// Minus strand: offsets are on the forward strand, the template
		// is in sequencing orientation, so the allele at forward offset
		// off ends before template index n0 − off; the read's forward
		// strand is its reverse complement.
		x := n - illumina.ReadOffset(n0-off, edits)
		return x, x >= 0 && x < n
	})
}

// bases generates the bases of a read or fragment of length bases starting
// at the 0-based reference position start, from r: length plus slack bases
// (enough to absorb the deletions that can apply), then the variants, then,
// when trim is set, trimmed back to length. qualFn, when set, gives the
// qualities of bases without HMM qualities; they are generated before the
// variants and kept aligned with the bases (the legacy order). Without
// qualFn the returned qualities are nil.
func (p *readPipeline) bases(r *rand.Rand, length int, start int64, trim bool, qualFn func(n int) []byte) ([]byte, []byte, error) {
	n := length
	var local []VariantRecord // positioned variants that can touch this read
	if p.positioned != nil {
		hi := start + int64(length)
		if trim {
			hi += int64(p.positioned.maxSlack)
		}
		var spans []seqread.Span
		local, spans = p.positioned.window(start, hi)
		if trim {
			n += seqread.WindowSlack(start, length, spans)
		}
	} else if trim && p.region == nil {
		n += p.blindSlack
	}
	gen := func(n int) ([]byte, []byte, error) {
		seq, qual, err := generateFrom(p.model, r, n)
		if err != nil {
			return nil, nil, fmt.Errorf("failed to generate sequence: %w", err)
		}
		switch {
		case qualFn == nil:
			qual = nil
		case len(qual) != len(seq):
			qual = qualFn(len(seq))
		}
		return seq, qual, nil
	}
	seq, qual, err := gen(n)
	if err != nil {
		return nil, nil, err
	}
	switch {
	case len(local) > 0:
		var unmet int
		seq, qual, unmet = injectAtPositionLog(r, seq, qual, start, local, p.planted, &p.draws)
		p.unmet += unmet
	case len(p.blind) > 0:
		seq, qual = injectVariantsLog(r, seq, qual, p.blind, p.planted)
	}
	if trim {
		if len(seq) < length { // cannot happen with correct slack; never pad with N
			extra, extraQ, err := gen(length - len(seq))
			if err != nil {
				return nil, nil, err
			}
			seq = append(seq, extra...)
			if qual != nil {
				qual = append(qual, extraQ...)
			}
		}
		seq = seq[:length]
		if qual != nil {
			qual = qual[:length]
		}
		p.planted.trim(length)
	}
	return seq, qual, nil
}

// read produces the final bases and Phred qualities of one single-end read,
// drawing everything from r.
func (p *readPipeline) read(r *rand.Rand, length int, readStart int64) ([]byte, []byte, error) {
	var seq, qual []byte
	var err error
	switch {
	case p.legacy:
		seq, qual, err = p.bases(r, length, readStart, p.fixedLength, func(n int) []byte { return p.qualities(r, nil, n, 1, illumina.ReadDraw{Class: -1}) })
	case p.indels != nil:
		if seq, _, err = p.bases(r, length, readStart, p.fixedLength, nil); err == nil {
			return p.readIndels(r, seq)
		}
	default:
		if seq, _, err = p.bases(r, length, readStart, p.fixedLength, nil); err == nil {
			qual = p.qualities(r, seq, len(seq), 1, illumina.ReadDraw{Class: -1})
		}
	}
	if err != nil {
		return nil, nil, err
	}
	if p.applyErrors != nil {
		seq, qual = p.applyErrors(r, seq, qual)
	}
	return seq, qual, nil
}

// readIndels makes the indel errors of a single-end read without a
// reference (bases tmpl, before errors), then draws its qualities and
// substitutions: a fixed-length read reads on into new bases drawn as the
// read's were (from the HMM model, or uniform from r).
func (p *readPipeline) readIndels(r *rand.Rand, tmpl []byte) ([]byte, []byte, error) {
	n := len(tmpl)
	var more func(int) []byte
	if p.fixedLength {
		more = func(k int) []byte {
			b, _, err := generateFrom(p.model, r, k)
			if err != nil {
				return nil
			}
			return b
		}
	} else {
		n = -1
	}
	seq, edits := p.indels.Read(r, tmpl, n, more)
	qual := p.qualities(r, seq, len(seq), 1, illumina.ReadDraw{Class: -1})
	if len(edits) > 0 {
		p.indels.QualitiesAfter(r, qual, edits, p.heads[0])
		p.planted.remap(func(off, _ int) (int, bool) {
			x := illumina.ReadOffset(off, edits)
			return x, x < len(seq)
		})
	}
	if p.applyErrors != nil {
		seq, qual = p.applyErrors(r, seq, qual)
	}
	return seq, qual, nil
}

// writeRecord writes rec as a FASTQ record.
func (p *readPipeline) writeRecord(bw *bufio.Writer, rec *seqread.Record) error {
	bw.WriteString(rec.Header()) // #nosec G104 -- bufio errors are sticky and surface below
	bw.WriteByte('\n')
	bw.Write(rec.Seq)
	bw.WriteString("\n+\n")
	for _, q := range rec.Qual {
		bw.WriteByte('!' + min(q, p.maxPhred))
	}
	if err := bw.WriteByte('\n'); err != nil {
		return fmt.Errorf("writing FASTQ record: %w", err)
	}
	return nil
}

// injectVariants applies position-blind variants in order: each variant is
// drawn ALT with probability Freq (r.Float64() < Freq, so Freq >= 1 always
// and Freq <= 0 never), then its first REF occurrence is replaced by ALT.
// qual (may be nil) stays aligned with seq; the read length changes by the
// indel size, and the pipeline trims fixed-length reads afterwards.
func injectVariants(r *rand.Rand, seq, qual []byte, variants []VariantRecord) ([]byte, []byte) {
	return injectVariantsLog(r, seq, qual, variants, nil)
}

// injectVariantsLog is injectVariants recording the applied alleles in log
// (nil for none).
func injectVariantsLog(r *rand.Rand, seq, qual []byte, variants []VariantRecord, log *plantLog) ([]byte, []byte) {
	for i := range variants {
		v := &variants[i]
		if len(v.Ref) == 0 || len(v.Alt) == 0 {
			continue
		}
		if !(r.Float64() < v.Freq) {
			continue
		}
		idx := strings.Index(string(seq), v.Ref)
		if idx < 0 {
			continue
		}
		seq, qual = seqread.Splice(seq, qual, idx, len(v.Ref), []byte(v.Alt))
		log.splice(v, true, idx, len(v.Ref), len(v.Alt))
	}
	return seq, qual
}

// injectAtPosition writes the allele drawn for each positioned variant (see
// variant_draw.go) at its offset in a read whose first base is the 0-based
// reference position readStart. variants must be sorted by descending
// position. Variants that do not fit entirely in the read are ignored. REF
// alleles are written first, then ALT alleles right to left, which keeps
// the offsets of variants further left valid after an indel. qual (may be
// nil) stays aligned with seq. The count returned is the number of site
// draws that could not give every variant its AF, because the AFs of
// overlapping variants sum to more than 1.
func injectAtPosition(r *rand.Rand, seq, qual []byte, readStart int64, variants []VariantRecord) ([]byte, []byte, int) {
	return injectAtPositionLog(r, seq, qual, readStart, variants, nil, nil)
}

// injectAtPositionLog is injectAtPosition recording the drawn alleles (REF or
// ALT) in log (nil for none), with d as scratch space (nil: allocated).
func injectAtPositionLog(r *rand.Rand, seq, qual []byte, readStart int64, variants []VariantRecord, log *plantLog, d *siteDraws) ([]byte, []byte, int) {
	if d == nil {
		d = &siteDraws{}
	}
	unmet := d.draw(r, readStart, int64(len(seq)), variants)
	if d.genotyped && log != nil {
		log.hap = d.hap + 1
	}
	for _, a := range d.refs {
		seq, qual = seqread.Splice(seq, qual, int(a.off), len(a.v.Ref), []byte(a.v.Ref))
		log.add(a.v, false, int(a.off), len(a.v.Ref))
	}
	for _, a := range d.alts {
		seq, qual = seqread.Splice(seq, qual, int(a.off), len(a.v.Ref), []byte(a.v.Alt))
		log.splice(a.v, true, int(a.off), len(a.v.Ref), len(a.v.Alt))
	}
	return seq, qual, unmet
}

// generateFrom returns n bases and their Phred qualities from model, or
// uniform random bases drawn from r (with nil qualities) when model is nil
// or fails.
func generateFrom(model authenticity.SequenceGenerator, r *rand.Rand, n int) ([]byte, []byte, error) {
	if model != nil {
		result, err := model.GenerateSequence(n)
		if err == nil {
			return result.Sequence, result.Qualities, nil
		}
		// fall through to uniform bases on per-call HMM failure
	}
	return randomBases(r, n), nil, nil
}

// runStart is the run's seed-derived acquisition start (the ONT start_time
// origin), recorded in the manifest instead of a wall-clock time.
func (e *Engine) runStart() time.Time {
	return nanopore.RunInfo{}.WithDefaults(e.seed).Start
}

// Output plan, flow cells and parallel file generation (#16).
//
// File plan. Generate writes units: unit n is batch n, one FASTQ file (two
// for paired-end, R1 and R2) of up to ReadsPerBatch reads (read pairs). A
// unit's bytes are a pure function of (flow-cell seed, configuration, n,
// number of reads), and a unit cut to k reads is exactly the first k reads
// of the full unit. Per flow cell the plan is:
//
//   - default: TotalBatches full units;
//   - TotalReads: ceil(TotalReads / ReadsPerBatch) units, the last partial;
//     fixed up front, exact;
//   - TotalBases: units until the target is met. This is streaming: the
//     number of files depends on the generated reads and is not known up
//     front, but it is still a pure function of the seed.
//
// The budget (the TotalBases target and the MaxOutputBases cap) is applied
// to the actual bases of each read (pair), after error-model indels, in
// output order: a read is written while the total is below the target and
// writing it does not exceed the cap. Output therefore stops within one read
// (pair) length of the target, and never exceeds the cap.
//
// Parallelism. Up to Workers units are generated at once, each by its own
// goroutine into a spool directory, with its own RNG streams and its own HMM
// model instance (loaded from the model path and seeded from the unit's
// stream), so workers share no mutable state. One coordinator commits units
// strictly in unit order (moving them into place, or uploading them) and
// applies the budget: when the budget stops inside unit n, unit n is
// regenerated with the admitted number of reads and the speculative units
// after it are discarded. With a bases target, a unit is started only while
// the bases expected from the committed and running units fall short of it
// (#44), so a large batch size does not start units the target does not
// need. When every read (pair) has the same number of bases (fixed-length
// Illumina reads), that number is exact, and the last unit is started with
// exactly the reads the target admits, so it is not generated twice. A unit
// started short on a wrong estimate, which cannot happen for exact counts,
// is regenerated in full. ONT sequencing-summary rows are written per unit
// to a part file and concatenated in unit order. Files, summaries and the
// manifest are therefore the same for any number of workers.

// plan is the output plan of one flow cell.
type plan struct {
	units     int   // units to write; 0: until the budget stops the output
	perUnit   int   // reads (pairs) per unit
	lastReads int   // reads in unit `units` (TotalReads); 0: perUnit
	bases     int64 // TotalBases target; 0: none
	cap       int64 // max output bases; 0: none
}

// outputPlan returns the configured output plan (per flow cell).
func (e *Engine) outputPlan() plan {
	c := e.config
	p := plan{perUnit: c.ReadsPerBatch, bases: c.TotalBases, cap: c.MaxOutputBases()}
	switch per := int64(max(c.ReadsPerBatch, 1)); {
	case c.TotalBases > 0:
	case c.TotalReads > 0:
		p.units = int((c.TotalReads + per - 1) / per)
		p.lastReads = int(c.TotalReads - int64(p.units-1)*per)
	default:
		p.units = c.TotalBatches
	}
	return p
}

// has reports whether unit is part of the plan.
func (p plan) has(unit int) bool { return p.units == 0 || unit <= p.units }

// reads returns the number of reads (pairs) planned for unit.
func (p plan) reads(unit int) int {
	if p.lastReads > 0 && unit == p.units {
		return p.lastReads
	}
	return p.perUnit
}

// multiFile reports whether the run may write more than one file per mate.
func (e *Engine) multiFile() bool {
	c := e.config
	switch {
	case c.TotalBases > 0:
		return true
	case c.TotalReads > 0:
		return c.TotalReads > int64(c.ReadsPerBatch)
	}
	return c.TotalBatches > 1
}

// budget applies a plan's bases target and cap, read by read in output order.
type budget struct {
	p            plan
	reads, bases int64 // admitted reads (pairs) and bases
	capped       bool  // the cap stopped the output
}

// admit reports whether the next read (pair), of n bases, is written; false
// ends the output before it.
func (b *budget) admit(n int64) bool {
	if b.p.bases > 0 && b.bases >= b.p.bases {
		return false
	}
	if b.p.cap > 0 && b.bases+n > b.p.cap {
		b.capped = true
		return false
	}
	b.reads++
	b.bases += n
	return true
}

// mates returns the mate numbers of one batch.
func (e *Engine) mates() []int {
	if e.config.PairedEnd {
		return []int{1, 2}
	}
	return []int{1}
}

// destination receives a run's finished files.
type destination interface {
	// spool is the local directory files are written and finalized in.
	spool() string
	// commit moves the finished local file to rel (slash-separated, relative
	// to the output root) and returns its final location and S3 key.
	commit(local, rel string, tags map[string]string) (final, key string, err error)
	uri() string // S3 URI of the output root; "" for local output
	close() error
}

// localDest writes to an output directory through a spool inside it, so
// commits are renames on one file system.
type localDest struct{ root, dir string }

func (d *localDest) spool() string { return d.dir }
func (d *localDest) uri() string   { return "" }
func (d *localDest) close() error  { return os.RemoveAll(d.dir) }

func (d *localDest) commit(local, rel string, _ map[string]string) (string, string, error) {
	dst := filepath.Join(d.root, filepath.FromSlash(rel))
	if err := security.SecureMkdirAll(filepath.Dir(dst), d.root); err != nil {
		return "", "", err
	}
	if err := os.Rename(local, dst); err != nil {
		return "", "", fmt.Errorf("moving %s into place: %w", rel, err)
	}
	return dst, "", nil
}

// s3Dest uploads files from a temporary spool directory.
type s3Dest struct {
	sink *s3sink.Sink
	dir  string
}

func (d *s3Dest) spool() string { return d.dir }
func (d *s3Dest) uri() string   { return d.sink.Location().URI() }
func (d *s3Dest) close() error  { return os.RemoveAll(d.dir) }

func (d *s3Dest) commit(local, rel string, tags map[string]string) (string, string, error) {
	key, err := d.sink.Put(context.Background(), local, rel, tags)
	if err != nil {
		return "", "", err
	}
	return s3sink.Scheme + d.sink.Location().Bucket + "/" + key, key, nil
}

// openDestination prepares the configured output: a local directory, or an
// S3 prefix when OutputDir is an s3:// URI.
func (e *Engine) openDestination() (destination, error) {
	out := e.config.OutputDir
	if s3sink.IsURI(out) {
		loc, err := s3sink.ParseURI(out)
		if err != nil {
			return nil, err
		}
		up := e.uploader
		if up == nil {
			if up, err = s3sink.NewDefaultUploader(); err != nil {
				return nil, err
			}
		}
		dir, err := os.MkdirTemp("", "phantom-spool-")
		if err != nil {
			return nil, fmt.Errorf("creating spool directory: %w", err)
		}
		return &s3Dest{sink: s3sink.New(loc, up), dir: dir}, nil
	}
	if err := security.SecureMkdirAll(out, ""); err != nil {
		return nil, fmt.Errorf("failed to create output directory: %w", err)
	}
	dir, err := os.MkdirTemp(out, ".phantom-spool-")
	if err != nil {
		return nil, fmt.Errorf("creating spool directory: %w", err)
	}
	return &localDest{root: out, dir: dir}, nil
}

// generateRun writes every flow cell of the run and the manifest, which is
// committed last.
func (e *Engine) generateRun() (err error) {
	dest, err := e.openDestination()
	if err != nil {
		return err
	}
	defer func() { err = errors.Join(err, dest.close()) }()

	m := manifest.New(e.toolVersion, e.recordedSeed(e.seed), e.runStart(), e.config)
	m.Config.Seed = e.recordedSeed(e.seed)
	if fp := e.manifestFingerprint(); fp != nil {
		// The configured seed (or drawn salt) with the key reproduces the run.
		m.Config.Seed = fp.Salt
		m.Fingerprint = fp
	}
	m.Destination = dest.uri()
	if err := e.recordInputs(m); err != nil {
		return err
	}
	n := max(e.config.FlowCells, 1)
	seen := map[string]bool{}
	for k := 1; k <= n; k++ {
		fc, rel, err := e.flowCellEngine(k, n, dest.spool(), seen)
		if err != nil {
			return err
		}
		if err := e.runFlowCell(fc, k, rel, dest, m); err != nil {
			return err
		}
	}
	data, err := m.Marshal()
	if err != nil {
		return err
	}
	local := filepath.Join(dest.spool(), manifest.FileName)
	if err := security.SecureWriteFile(local, data, dest.spool()); err != nil {
		return fmt.Errorf("writing manifest: %w", err)
	}
	if _, _, err := dest.commit(local, manifest.FileName, nil); err != nil {
		return err
	}
	e.manifest = m
	return nil
}

// flowCellSeedAttempts bounds the search for distinct flow-cell IDs.
const flowCellSeedAttempts = 64

// flowCellEngine returns the engine generating flow cell k of n into its
// spool subdirectory, and that subdirectory relative to the output root
// ("" for a single flow cell). With n > 1 each flow cell is an independent
// run with a seed derived from the run seed (and, for ONT, distinct derived
// run and flow-cell IDs; explicit Illumina run_id / flowcell_id values get a
// "-<k>" suffix).
func (e *Engine) flowCellEngine(k, n int, spool string, seen map[string]bool) (*Engine, string, error) {
	fc, rel, err := e.newFlowCellEngine(k, n, seen)
	if err != nil {
		return nil, "", err
	}
	fc.config.OutputDir = filepath.Join(spool, rel)
	if err := security.SecureMkdirAll(fc.config.OutputDir, spool); err != nil {
		return nil, "", err
	}
	return fc, rel, nil
}

// newFlowCellEngine returns the engine of flow cell k of n and its
// subdirectory, without an output directory. Flow cells must be created in
// order 1..n with one seen map, which resolves flow-cell ID collisions.
func (e *Engine) newFlowCellEngine(k, n int, seen map[string]bool) (*Engine, string, error) {
	c := e.config
	c.FlowCells, c.Workers = 0, 0
	if n > 1 {
		if c.RunID != "" {
			c.RunID += "-" + strconv.Itoa(k)
		}
		if c.FlowCellID != "" {
			c.FlowCellID += "-" + strconv.Itoa(k)
		}
	}
	fc := &Engine{
		config: c, parent: e, logw: e.logw, seed: e.seed, fpErr: e.fpErr,
		hmmModel: e.hmmModel, modelPath: e.modelPath, modelErr: e.modelErr, toolVersion: e.toolVersion,
		customerID: e.customerID, fragments: e.fragments, ref: e.ref, refErr: e.refErr, refMaxRead: e.refMaxRead,
		variants: e.variants, variantsInput: e.variantsInput, varRegion: e.varRegion, refVars: e.refVars, varErr: e.varErr,
		indelParams: e.indelParams,
	}
	rel := ""
	if n > 1 {
		for attempt := 0; ; attempt++ {
			if attempt == flowCellSeedAttempts {
				return nil, "", fmt.Errorf("flow cell %d: no distinct flow-cell ID derived from the run seed", k)
			}
			fc.seed = flowCellSeed(e.seed, k, attempt)
			rel = fc.flowCellDir(k)
			id := rel
			if fc.isONT() {
				id += "/" + fc.ontRunInfo().RunID
			}
			if !seen[rel] && !seen[id] {
				seen[rel], seen[id] = true, true
				break
			}
		}
		if rel == "" || rel == "." || rel == ".." || filepath.Base(rel) != rel {
			return nil, "", fmt.Errorf("flow cell %d: %q is not a valid directory name", k, rel)
		}
	}
	fc.config.Seed = fc.seed
	return fc, rel, nil
}

// flowCellDir names flow cell k's subdirectory: the ONT flow-cell ID, the
// Illumina flowcell_id, or flowcell_<k>.
func (e *Engine) flowCellDir(k int) string {
	switch {
	case e.isONT():
		return e.ontRunInfo().FlowCellID
	case e.config.FlowCellID != "":
		return e.config.FlowCellID
	}
	return "flowcell_" + strconv.Itoa(k)
}

// unitFile is one finished file of a unit, in the spool.
type unitFile struct {
	path         string
	bytes        int64
	sha256       string
	reads, bases int64
}

// unitResult is the outcome of generating one unit.
type unitResult struct {
	unit    int
	files   []unitFile
	truth   *unitFile // the truth table (reference mode); nil for none
	vtab    *unitFile // the variants table (variants_path); nil for none
	unmet   int       // unmet variant draws of the unit's fragments
	pairs   []int64   // total bases of each read (pair)
	part    string    // sequencing-summary part file; "" for none
	elapsed time.Duration
	err     error
}

// generateUnit writes unit (batch) with reads reads (pairs) into the spool
// and hashes the finished files.
func (e *Engine) generateUnit(unit, reads int, abort *atomic.Bool) unitResult {
	start := time.Now()
	res := unitResult{unit: unit}
	var obs ReadObserver
	if e.isONT() {
		res.part = filepath.Join(e.config.OutputDir, fmt.Sprintf(".summary-%06d.part", unit))
		obs = e.summaryObserver(res.part)
	}
	for i, mate := range e.mates() {
		lens := make([]int64, 0, reads)
		job := fileJob{
			path: e.outputPath(unit, mate), batch: unit, mate: mate, reads: reads,
			obs: obs, abort: abort, tally: func(n int) { lens = append(lens, int64(n)) },
		}
		if i == 0 && (e.ref != nil || e.varRegion != nil) {
			job.truth = truthPath(job.path)
		}
		if i == 0 && e.variantsInput != nil {
			job.variants = variantsPath(job.path)
		}
		if i == 0 {
			job.unmet = &res.unmet
		}
		final, err := e.generateFASTQFile(job)
		if err == nil && job.truth != "" {
			t := unitFile{path: job.truth, reads: int64(len(lens))}
			t.bytes, t.sha256, err = manifest.HashFile(job.truth)
			res.truth = &t
		}
		if err == nil && job.variants != "" {
			t := unitFile{path: job.variants}
			t.bytes, t.sha256, err = manifest.HashFile(job.variants)
			res.vtab = &t
		}
		if err == nil {
			f := unitFile{path: final, reads: int64(len(lens))}
			for _, n := range lens {
				f.bases += n
			}
			f.bytes, f.sha256, err = manifest.HashFile(final)
			res.files = append(res.files, f)
		}
		if err != nil {
			closeObserver(obs) // #nosec G104 -- the generation error is returned
			if e.config.PairedEnd {
				err = fmt.Errorf("failed to generate R%d file: %w", mate, err)
			} else {
				err = fmt.Errorf("failed to generate FASTQ file: %w", err)
			}
			res.err = err
			return res
		}
		if i == 0 {
			res.pairs = lens
			root := e
			for root.parent != nil {
				root = root.parent
			}
			root.unitReads.Add(int64(len(lens)))
		} else {
			for j := range min(len(lens), len(res.pairs)) {
				res.pairs[j] += lens[j]
			}
		}
	}
	res.err = closeObserver(obs)
	res.elapsed = time.Since(start)
	return res
}

// pairBasesEstimate returns the bases expected per read (pair) of a bases
// target, and whether every read (pair) has exactly that many: fixed-length
// reads other than ONT's, whose error-model indels change the length. For
// other reads it is the mean of 4,096 lengths drawn from the read-length
// distribution on a stream of its own, so it does not change the output.
func (e *Engine) pairBasesEstimate() (int64, bool) {
	root := e
	for root.parent != nil {
		root = root.parent
	}
	if root.estimateOverride > 0 { // tests: a wrong estimate must not change the output
		return root.estimateOverride, true
	}
	mates := int64(len(e.mates()))
	if e.fixedLengthReads() && !e.isONT() {
		return mates * int64(max(e.config.ReadLength, 1)), true
	}
	sample, err := e.lengthSampler()
	if err != nil {
		return mates * int64(max(e.config.ReadLength, 1)), false
	}
	r := newStream(e.seed, estimateStream)
	const n = 4096
	var sum int64
	for range n {
		sum += int64(sample(r))
	}
	return max(1, sum*mates/n), false
}

// discardUnit removes a unit's spooled files.
func discardUnit(r unitResult) {
	for _, f := range r.files {
		os.Remove(f.path) // #nosec G104 -- best effort; the spool is removed at the end
	}
	for _, t := range []*unitFile{r.truth, r.vtab} {
		if t != nil {
			os.Remove(t.path) // #nosec G104
		}
	}
	if r.part != "" {
		os.Remove(r.part) // #nosec G104
	}
}

// runFlowCell generates and commits the units of flow cell k.
func (e *Engine) runFlowCell(fc *Engine, k int, rel string, dest destination, m *manifest.Manifest) error {
	p := fc.outputPlan()
	b := &budget{p: p}
	workers := max(e.config.Workers, 1)
	if fc.hmmModel != nil && fc.modelPath == "" {
		workers = 1 // a model without a path cannot be instantiated per worker
	}
	entry := manifest.FlowCell{Index: k, Seed: fc.recordedSeed(fc.seed), Dir: rel, RunID: fc.config.RunID, FlowCellID: fc.config.FlowCellID}
	if fc.isONT() {
		info := fc.ontRunInfo()
		entry.RunID, entry.FlowCellID = info.RunID, info.FlowCellID
	}
	summary := fc.newSummaryMerger()
	defer summary.discard()

	var abort atomic.Bool
	results := make(chan unitResult, workers)
	pending := map[int]unitResult{}
	inflight, next, commit := 0, 1, 1
	// expected holds the bases expected from each started, uncommitted
	// unit, and ahead their sum (bases target only).
	perRead, exact := fc.pairBasesEstimate()
	expected := map[int]int64{}
	var ahead int64
	done := !p.has(1)
	defer func() {
		abort.Store(true)
		for ; inflight > 0; inflight-- {
			discardUnit(<-results)
		}
		for _, r := range pending {
			discardUnit(r)
		}
	}()
	for {
		for !done && inflight < workers && p.has(next) && next-commit < 2*workers {
			unit, reads := next, p.reads(next)
			if p.bases > 0 {
				need := p.bases - b.bases - ahead
				if need <= 0 {
					break // the started units are expected to meet the target
				}
				if want := (need + perRead - 1) / perRead; exact && want < int64(reads) {
					reads = int(want) // the last unit, cut to the reads the target admits
				}
				expected[unit] = int64(reads) * perRead
				ahead += expected[unit]
			}
			go func() { results <- fc.generateUnit(unit, reads, &abort) }()
			next++
			inflight++
		}
		if inflight == 0 {
			break
		}
		r := <-results
		inflight--
		pending[r.unit] = r
		for !done {
			r, ok := pending[commit]
			if !ok {
				break
			}
			delete(pending, commit)
			ahead -= expected[commit]
			delete(expected, commit)
			if r.err != nil {
				discardUnit(r)
				return r.err
			}
			before := *b
			cut := 0
			for cut < len(r.pairs) && b.admit(r.pairs[cut]) {
				cut++
			}
			if full := p.reads(commit); cut == len(r.pairs) && cut < full && b.bases < p.bases && !b.capped {
				// Started short on an estimate the reads did not meet:
				// the unit is not the last, so it is written in full.
				discardUnit(r)
				*b = before
				if r = fc.generateUnit(commit, full, nil); r.err != nil {
					discardUnit(r)
					return r.err
				}
				cut = 0
				for cut < len(r.pairs) && b.admit(r.pairs[cut]) {
					cut++
				}
			}
			if cut < len(r.pairs) {
				done = true
				abort.Store(true)
				discardUnit(r)
				if cut == 0 {
					break
				}
				if r = fc.generateUnit(commit, cut, nil); r.err != nil {
					discardUnit(r)
					return r.err
				}
				if len(r.pairs) != cut {
					discardUnit(r)
					return fmt.Errorf("batch %d regenerated with %d reads, want %d", commit, len(r.pairs), cut)
				}
			}
			if err := e.commitUnit(fc, r, k, rel, dest, summary, m, &entry); err != nil {
				return err
			}
			if p.units > 0 {
				fmt.Printf("   Wrote batch %d/%d\n", commit, p.units)
			} else {
				fmt.Printf("   Wrote batch %d (%d bases so far)\n", commit, b.bases)
			}
			commit++
			if !p.has(commit) || (p.bases > 0 && b.bases >= p.bases) {
				done = true
			}
		}
		if done {
			abort.Store(true)
		}
	}
	if entry.Reads == 0 {
		if b.capped {
			return fmt.Errorf("flow cell %d: no reads written: the max output of %d bases is smaller than the first read", k, p.cap)
		}
		return fmt.Errorf("flow cell %d: no reads written", k)
	}
	if b.capped {
		entry.Capped = true
		fmt.Fprintf(e.logw, "   [warn] flow cell %d stopped at the max output of %d bases (max_output_gb / max_output_tb)\n", k, p.cap)
	}
	path, err := summary.finish()
	if err != nil {
		return err
	}
	if path != "" {
		n, sum, err := manifest.HashFile(path)
		if err != nil {
			return err
		}
		relPath := joinRel(rel, filepath.Base(path))
		_, key, err := dest.commit(path, relPath, fc.objectTags(n, 0))
		if err != nil {
			return err
		}
		m.Add(manifest.Output{Path: relPath, Key: key, Role: manifest.RoleSummary, FlowCell: k, Bytes: n, SHA256: sum})
	}
	m.FlowCells = append(m.FlowCells, entry)
	return nil
}

// commitUnit commits a unit's files and summary rows and records them.
func (e *Engine) commitUnit(fc *Engine, r unitResult, k int, rel string, dest destination, summary *summaryMerger, m *manifest.Manifest, entry *manifest.FlowCell) error {
	fc.countUnmetDraws(r.unmet)
	for _, f := range r.files {
		relPath := joinRel(rel, filepath.Base(f.path))
		final, key, err := dest.commit(f.path, relPath, fc.objectTags(f.bytes, r.elapsed))
		if err != nil {
			return err
		}
		m.Add(manifest.Output{Path: relPath, Key: key, Role: manifest.RoleFASTQ, FlowCell: k, Bytes: f.bytes, SHA256: f.sha256, Reads: f.reads, Bases: f.bases})
		entry.Files++
		entry.Reads += f.reads
		entry.Bases += f.bases
		e.filesMu.Lock()
		e.files = append(e.files, final)
		e.filesMu.Unlock()
	}
	for _, t := range []*unitFile{r.truth, r.vtab} {
		if t == nil {
			continue
		}
		relPath := joinRel(rel, filepath.Base(t.path))
		_, key, err := dest.commit(t.path, relPath, fc.objectTags(t.bytes, r.elapsed))
		if err != nil {
			return err
		}
		m.Add(manifest.Output{Path: relPath, Key: key, Role: manifest.RoleTruth, FlowCell: k, Bytes: t.bytes, SHA256: t.sha256, Reads: t.reads})
	}
	return summary.add(r.part)
}

// joinRel joins an optional subdirectory and a file name with "/".
func joinRel(dir, name string) string {
	if dir == "" {
		return name
	}
	return dir + "/" + name
}

// objectTags are the S3 object tags of an uploaded output: it is
// regenerable from the seed, its size, and the resource time spent making
// it (wall-clock hours of the worker that generated its batch).
//
// A keyed-seed run is regenerable only with the key: its tags name the
// scheme and carry no seed.
func (e *Engine) objectTags(bytes int64, elapsed time.Duration) map[string]string {
	tags := map[string]string{
		"phantom:regenerable":    "seed",
		"phantom:output-bytes":   strconv.FormatInt(bytes, 10),
		"phantom:resource-hours": strconv.FormatFloat(elapsed.Hours(), 'f', 6, 64),
	}
	if seed := e.recordedSeed(e.seed); seed != 0 {
		tags["phantom:seed"] = strconv.FormatUint(seed, 10)
	} else {
		tags["phantom:regenerable"] = "keyed_seed"
	}
	return tags
}

// summaryMerger concatenates per-unit sequencing-summary parts, in unit
// order, into the flow cell's summary (one header line).
type summaryMerger struct {
	path string
	f    *os.File
	bw   *bufio.Writer
	dir  string
}

// newSummaryMerger returns the flow cell's merger, or nil when the platform
// writes no summary.
func (e *Engine) newSummaryMerger() *summaryMerger {
	if !e.isONT() {
		return nil
	}
	name := e.config.Output.SummaryFile
	if name == "" {
		name = nanopore.SummaryFileName
	}
	return &summaryMerger{path: filepath.Join(e.config.OutputDir, name), dir: e.config.OutputDir}
}

// add appends the part file (if it exists) and removes it.
func (s *summaryMerger) add(part string) error {
	if s == nil || part == "" {
		return nil
	}
	in, err := os.Open(part) // #nosec G304 -- a spooled part file of this run
	if errors.Is(err, os.ErrNotExist) {
		return nil // the unit wrote no reads
	}
	if err != nil {
		return err
	}
	defer os.Remove(part) // #nosec G104 -- spool cleanup
	defer in.Close()
	br := bufio.NewReader(in)
	if s.f == nil {
		if s.f, err = security.SecureFileCreate(s.path, s.dir); err != nil {
			return fmt.Errorf("creating sequencing summary: %w", err)
		}
		s.bw = bufio.NewWriterSize(s.f, 256*1024)
	} else if _, err := br.ReadSlice('\n'); err != nil && !errors.Is(err, io.EOF) {
		return fmt.Errorf("reading summary part: %w", err) // skip the repeated header
	}
	if _, err := io.Copy(s.bw, br); err != nil {
		return fmt.Errorf("writing sequencing summary: %w", err)
	}
	return nil
}

// finish closes the merged summary and returns its path ("" when no unit
// wrote a summary).
func (s *summaryMerger) finish() (string, error) {
	if s == nil || s.f == nil {
		return "", nil
	}
	err := errors.Join(s.bw.Flush(), s.f.Close())
	s.f = nil
	if err != nil {
		return "", fmt.Errorf("writing sequencing summary: %w", err)
	}
	return s.path, nil
}

// discard closes an unfinished summary.
func (s *summaryMerger) discard() {
	if s != nil && s.f != nil {
		s.f.Close() // #nosec G104 -- abandoned with the spool
		s.f = nil
	}
}
