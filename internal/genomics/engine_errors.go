package genomics

// Quality and sequencing-error extension points (#11, #27).
//
// Contract:
//
//   - qualityModel is called once per output stream and returns a function
//     that produces n Phred scores (0..93, not ASCII) for one read of mate
//     (1, or 2 for the second read of a pair). seq is the read's bases in
//     sequencing orientation (len(seq) == n) before sequencing errors, or
//     nil where qualities are drawn before the bases (the legacy flows of
//     ONT and linear Illumina qualities). d is what the pair drew for the
//     read (pairDraws): its quality class and channel values, or Class -1
//     for the model to draw them. It must draw only from r.
//   - pairDraws is called once per output stream and returns nil, or a
//     function that draws both mates' quality classes of one pair, and
//     their channel values, from r (the pair's shared stream), so that the
//     R1 and R2 files regenerate the same draws; it is given the pair's
//     fragment (true bases, before sequencing errors) and read length.
//   - errorModel is called once per output stream and returns a function
//     applied to every read after variant injection and trimming, before the
//     header is formatted. It receives the read's bases and Phred qualities
//     (same length), may modify them in place or return new slices of any
//     (equal) length, and must draw only from r. A nil function means no
//     sequencing errors.
//
// Platform models:
//
//   - ONT with a basecaller tier (ErrorModel.Tier): the tier's quality
//     distribution and its substitution, insertion, deletion and
//     homopolymer-deletion rates (package nanopore/errmodel). Without a
//     tier, ONT reads get the linear decay and no errors.
//   - Illumina, quality_model "binned" (the default): qualities in the
//     NovaSeq 6000 bins (Q2/Q11/Q25/Q37) from package illumina, fitted to
//     a real run (illumina.profile, #35; by default
//     novaseq6000-pooled, three runs pooled, #36) and drawn
//     given the read's bases (each cycle's Q11 and
//     Q25 probabilities depend on its 4-base context, #35; the two reads of
//     a pair draw their quality classes together, #35; each read draws how
//     weakly its cluster shows each dye channel, and its calls at the bases
//     of the weak channel get more of the lower bins, the mates alike, #36:
//     illumina.ChannelEffect, illumina.channels), and with errors
//     "quality" (the default for binned)
//     substitutions at the measured rate of each bin and cycle, with the
//     measured spectrum, Q2 bases written as N, and indel errors at the
//     profile's measured rates (#30, mostly slips in homopolymers and
//     tandem repeats; illumina.IndelModel). Indel errors are made before
//     the qualities are drawn: the read takes its bases from its template
//     (the fragment) with the errors and keeps its length, and the
//     qualities at the errors are redrawn from the measured ones. Errors
//     "substitutions" leaves out the indels. The binned model replaces
//     HMM qualities. Paired-end reads of a profile's run also get its
//     adapter read-through and read-2 failures (#36; readThrough,
//     read2Failure): a short pair's mates read the insert with the
//     qualities and substitution errors above (no indels), then the
//     read-through with calls drawn from the profile's tables; a failed
//     read 2 is drawn whole from the profile's failed reads.
//   - Illumina, quality_model "linear": the earlier model,
//     BaseQuality − i·QualityDecay clamped to [2, 41], which draws nothing;
//     errors default to "none". Single-end linear output is byte-identical
//     to the output before #27 (HMM qualities are kept when the model has
//     them).
//
// A basecaller tier on a non-ONT platform is a configuration error (it used
// to apply the ONT model to Illumina reads).
//
// Either factory returns an error for an unsupported configuration (wrap
// ErrNotImplemented for planned features).

import (
	"fmt"
	"math/rand/v2"

	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
	"github.com/scttfrdmn/phantom-science/internal/genomics/nanopore/errmodel"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// tierModel returns the ONT error model of the configured basecaller tier,
// or nil when no tier is set.
func (e *Engine) tierModel() (*errmodel.Model, error) {
	tier := e.config.ErrorModel.Tier
	if tier == "" {
		return nil, nil
	}
	if !e.isONT() {
		return nil, fmt.Errorf("error_model tier %q is an Oxford Nanopore basecaller tier: it needs platform ont, not %s (Illumina errors are set with illumina.errors)", tier, e.platform())
	}
	t, err := errmodel.ParseTier(tier)
	if err != nil {
		return nil, err
	}
	return errmodel.New(t)
}

// illuminaSpec returns the Illumina read model with defaults applied.
func (e *Engine) illuminaSpec() types.IlluminaSpec {
	return e.config.Illumina.WithDefaults()
}

// checkIllumina validates the illumina section: it must be valid, and is
// only accepted on the Illumina platform; a profile must exist and needs
// the binned quality model.
func (e *Engine) checkIllumina() error {
	if e.isONT() {
		if e.config.Illumina != (types.IlluminaSpec{}) {
			return fmt.Errorf("the illumina section applies to platform illumina, not ont")
		}
		return nil
	}
	if err := e.config.Illumina.Validate(); err != nil {
		return err
	}
	if e.config.Lane < 0 {
		return fmt.Errorf("invalid lane %d: lanes are numbered from 1 (0 or unset: 1)", e.config.Lane)
	}
	if e.config.Illumina.Profile != "" && e.illuminaSpec().QualityModel != types.IlluminaQualityBinned {
		return fmt.Errorf("illumina profile %q needs quality_model binned, not %s", e.config.Illumina.Profile, e.illuminaSpec().QualityModel)
	}
	_, err := e.illuminaProfile()
	return err
}

// illuminaProfile returns the configured Illumina run profile (the default
// when none is set).
func (e *Engine) illuminaProfile() (*illumina.Profile, error) {
	return illumina.LookupProfile(e.config.Illumina.Profile)
}

// insertSizes returns the insert-size distribution of paired-end reads, with
// defaults applied: illumina.insert_size when set (any field); else, with
// illumina.profile set and binned qualities, that profile's measured one;
// else the types default, lognormal 455 ± 100. An unset profile thus gives
// the default profile's qualities (illumina.DefaultProfile) but not its
// run's inserts; see the illumina package's profile documentation.
func (e *Engine) insertSizes() (types.InsertSizeSpec, error) {
	il := e.config.Illumina
	if il.InsertSize != (types.InsertSizeSpec{}) || il.Profile == "" || !e.binnedQualities() {
		return e.illuminaSpec().InsertSize, nil
	}
	prof, err := e.illuminaProfile()
	if err != nil {
		return types.InsertSizeSpec{}, err
	}
	return prof.InsertSize, nil
}

// gcBias returns the library GC bias of paired-end fragments sampled from
// a reference (#36), or nil: with binned qualities, illumina.gc_bias
// "profile", or empty with illumina.profile set, gives the profile's (the
// default profile's when none is set); "none", or empty without a profile,
// none. Single-end reads and fragments of generated bases are not biased.
func (e *Engine) gcBias() (*illumina.GCBias, error) {
	il := e.config.Illumina
	if !e.config.PairedEnd || e.fragments == nil || !e.binnedQualities() ||
		il.GCBias == types.IlluminaGCBiasNone || (il.GCBias == "" && il.Profile == "") {
		return nil, nil
	}
	prof, err := e.illuminaProfile()
	if err != nil || !prof.GCBias.Enabled() {
		return nil, err
	}
	return &prof.GCBias, nil
}

// readThrough returns the adapter read-through of paired-end reads (#36),
// or nil: with binned qualities, illumina.read_through "profile", or empty
// when the profile's insert sizes are used (illumina.profile set and
// illumina.insert_size not), gives the profile's (the default profile's
// when none is set); "none", or empty otherwise, none. Its short inserts
// are part of the profile's insert-size distribution, which a set
// insert_size replaces.
func (e *Engine) readThrough() (*illumina.ReadThrough, error) {
	il := e.config.Illumina
	if !e.config.PairedEnd || !e.binnedQualities() || il.ReadThrough == types.IlluminaReadThroughNone ||
		(il.ReadThrough == "" && (il.Profile == "" || il.InsertSize != (types.InsertSizeSpec{}))) {
		return nil, nil
	}
	prof, err := e.illuminaProfile()
	if err != nil || !prof.ReadThrough.Enabled() {
		return nil, err
	}
	return &prof.ReadThrough, nil
}

// read2Failure returns the read-2 failures of paired-end reads (#36), or
// nil: with binned qualities, illumina.read2_failures "profile", or empty
// with illumina.profile set, gives the profile's; "none", or empty without
// a profile, none.
func (e *Engine) read2Failure() (*illumina.Read2Failure, error) {
	il := e.config.Illumina
	if !e.config.PairedEnd || !e.binnedQualities() ||
		il.Read2Failures == types.IlluminaReadThroughNone || (il.Read2Failures == "" && il.Profile == "") {
		return nil, nil
	}
	prof, err := e.illuminaProfile()
	if err != nil || !prof.Read2Failure.Enabled() {
		return nil, err
	}
	return &prof.Read2Failure, nil
}

// binnedQualities reports whether reads get Illumina binned qualities.
func (e *Engine) binnedQualities() bool {
	return !e.isONT() && e.illuminaSpec().QualityModel == types.IlluminaQualityBinned
}

// qualityModel returns the quality generator for reads without HMM
// qualities (and, for binned Illumina qualities, for every read).
func (e *Engine) qualityModel() (func(r *rand.Rand, seq []byte, n, mate int, d illumina.ReadDraw) []byte, error) {
	m, err := e.tierModel()
	if err != nil {
		return nil, err
	}
	if m != nil {
		return func(r *rand.Rand, _ []byte, n, _ int, _ illumina.ReadDraw) []byte { return m.Qualities(r, n) }, nil
	}
	if e.binnedQualities() {
		prof, err := e.illuminaProfile()
		if err != nil {
			return nil, err
		}
		r1, r2 := e.mateParams(prof)
		return func(r *rand.Rand, seq []byte, n, mate int, d illumina.ReadDraw) []byte {
			q := r1
			if mate == 2 {
				q = r2
			}
			if len(seq) != n {
				return q.Qualities(r, n)
			}
			return q.QualitiesForDraw(r, seq, d)
		}, nil
	}
	base, decay := e.config.BaseQuality, e.config.QualityDecay
	return func(_ *rand.Rand, _ []byte, n, _ int, _ illumina.ReadDraw) []byte {
		q := make([]byte, n)
		for i := range q {
			v := base - int(float64(i)*decay)
			if v < 2 {
				v = 2
			}
			if v > maxIlluminaPhred {
				v = maxIlluminaPhred
			}
			q[i] = byte(v) // #nosec G115 -- clamped to [2, 41]
		}
		return q
	}, nil
}

// mateParams returns the binned quality models of the two mates of prof:
// without their channel effects when illumina.channels is "none", without
// their homopolymer effects (and the GC quality effects, which weight
// their classes) when illumina.homopolymer is "none", and without their GC
// quality effects when illumina.gc_quality is "none" (#36).
func (e *Engine) mateParams(prof *illumina.Profile) (illumina.QualityParams, illumina.QualityParams) {
	r1, r2 := prof.Read1, prof.Read2
	if e.config.Illumina.Channels == types.IlluminaChannelsNone {
		r1, r2 = r1.WithoutChannels(), r2.WithoutChannels()
	}
	if e.config.Illumina.Homopolymer == types.IlluminaHomopolymerNone {
		r1, r2 = r1.WithoutHomopolymer(), r2.WithoutHomopolymer()
	}
	if e.config.Illumina.GCQuality == types.IlluminaGCQualityNone {
		r1, r2 = r1.WithoutGCQuality(), r2.WithoutGCQuality()
	}
	return r1, r2
}

// pairDraws returns the draw of a pair's two quality classes and, when
// the mates have channel effects, their channel values
// (illumina.PairParams.Draw), or nil when the mates' qualities are drawn
// independently (single-end reads, models other than binned Illumina
// qualities). It draws from r. With homopolymer effects the classes' joint
// weights are those for whether each mate of n cycles of the fragment frag
// has a run (illumina.PairParams.WithHomopolymer), and with GC quality
// effects also for each run-free mate's GC (illumina.GCPairs).
func (e *Engine) pairDraws() func(r *rand.Rand, frag []byte, n int) [2]illumina.ReadDraw {
	if !e.config.PairedEnd || !e.binnedQualities() {
		return nil
	}
	prof, err := e.illuminaProfile()
	if err != nil || !prof.Pairs.Coupled() {
		return nil // an unknown profile fails in qualityModel
	}
	r1, r2 := e.mateParams(prof)
	pp, channels := prof.Pairs, r1.HasChannels() || r2.HasChannels()
	h1, h2 := r1.Homopolymer, r2.Homopolymer
	if h1 == nil || h2 == nil {
		return func(r *rand.Rand, _ []byte, _ int) [2]illumina.ReadDraw { return pp.Draw(r, channels) }
	}
	if gp := pp.WithGCQuality(r1, r2); gp != nil {
		return func(r *rand.Rand, frag []byte, n int) [2]illumina.ReadDraw {
			// Read 2 reads the fragment's end reverse complemented: its
			// runs of A or T and its GC are the end's.
			w := min(n, len(frag))
			return gp.For(frag[:w], frag[len(frag)-w:]).Draw(r, channels)
		}
	}
	return func(r *rand.Rand, frag []byte, n int) [2]illumina.ReadDraw {
		// Read 2 reads the fragment's end reverse complemented: its runs
		// of A or T are the end's.
		w := min(n, len(frag))
		return pp.WithHomopolymer(h1.HasRun(frag[:w]), h2.HasRun(frag[len(frag)-w:])).Draw(r, channels)
	}
}

// errorModel returns the sequencing-error model, or nil for none: the ONT
// tier model when a tier is set (qualities are kept as baselines and
// penalised at and next to errors, see package errmodel), else, on
// Illumina with errors "quality", quality-matched substitutions (the
// profile's, for binned qualities).
func (e *Engine) errorModel() (func(r *rand.Rand, seq, qual []byte) ([]byte, []byte), error) {
	m, err := e.tierModel()
	if err != nil {
		return nil, err
	}
	if m != nil {
		return m.ApplyQualities, nil
	}
	if errs := e.illuminaSpec().Errors; !e.isONT() && (errs == types.IlluminaErrorsQuality || errs == types.IlluminaErrorsSubstitutions) {
		if !e.binnedQualities() {
			return illumina.ApplyErrors, nil
		}
		prof, err := e.illuminaProfile()
		if err != nil {
			return nil, err
		}
		return prof.Errors.Apply, nil
	}
	return nil, nil
}

// indelModel returns the Illumina indel-error model (#30), or nil for
// none: the profile's with binned qualities and errors "quality". The
// linear quality model makes no indel errors (its output is unchanged), nor
// do errors "substitutions" and "none".
func (e *Engine) indelModel() (*illumina.IndelModel, error) {
	if !e.binnedQualities() || e.illuminaSpec().Errors != types.IlluminaErrorsQuality {
		return nil, nil
	}
	prof, err := e.illuminaProfile()
	if err != nil {
		return nil, err
	}
	if e.indelParams != nil {
		return illumina.NewIndelModel(*e.indelParams, prof.Bins()), nil
	}
	return illumina.NewIndelModel(prof.Indels, prof.Bins()), nil
}
