package illumina

// Run profiles (#35). Each profile is the whole model fitted, by the same
// pipeline (scripts/acceptance/illumina_calibrate.sh), to the first 200,000
// read pairs of one cited NovaSeq 6000 run: per-cycle bin curves, read
// classes and their mate coupling, stickiness, context factors, the
// substitution model and the run's insert sizes. The runs differ: the
// quality level, the share of Q11, how often the quality changes between
// cycles and the Q37 error rate are properties of the run, and the insert
// size of its library. Profiles are named for the instrument and the run's
// accession.
//
// The HiSeq X Ten profiles (#39: hiseqx-pooled, hiseqx-err1289419,
// hiseqx-err1407995, hiseqx-err1344066), fitted to HGDP runs (PRJEB6463)
// by the same pipeline with MODEL=latent, use the latent quality model
// (latent.go) instead of read classes: their runs' eight values (Q0, Q7,
// Q11, Q22, Q27, Q32, Q37, Q42) and the way their quality wanders along a
// read are beyond the binned model's classes. Their pairs were taken from
// windows over the autosomes of each run's submitted CRAM
// (illumina_sample_cram.sh), whose ENA FASTQ are in coordinate order. They
// have the substitution model and insert sizes of their runs and indel
// errors fitted to them where the mates overlap
// (results/indels-hiseqx, profile_indels_hiseqx.go; the NovaSeq profiles'
// closed-loop recovery factor was not measured for them), and none of the
// NovaSeq profiles' further effects (GC bias, read-through, read-2
// failures, channels, homopolymers, read names).
//
// The HiSeq 2000 profiles (#39, #43: hiseq2000-pooled,
// hiseq2000-err194147, hiseq2000-err194159, hiseq2000-err194160), fitted
// to Illumina Platinum Genomes runs (PRJEB3381) the same way, are of the
// latent model too, over their runs' 38 unbinned values (Q2, Q5 to Q41).
// Their pairs were taken from windows over each run's NCBI SRA spots
// (illumina_sample_sra.sh): the ENA FASTQ of these runs are in the order of
// the coordinate-sorted BAM they were submitted as, mitochondrial reads
// first. Their indel errors are fitted to their runs as the HiSeq X
// profiles' are (results/indels-hiseq2000, profile_indels_hiseq2000.go);
// they have no further effects either.
//
// A pooled profile (#36, novaseq6000-pooled) is fitted by the same
// pipeline to equal numbers of read pairs of several runs together
// (illumina_calibrate.sh with several runs in ACCESSION): it aims at the
// centre of the runs rather than at one of them. Its Runs list the runs;
// its insert sizes are those of the pooled pairs.
//
// # The default
//
// DefaultProfile, used when illumina.profile is not set, is
// novaseq6000-pooled (mean Q 35.36 / 34.99), fitted to three runs together:
// of the profiles it is the closest to NovaSeq 6000 runs that were never
// fitted (#36). Earlier defaults, novaseq6000-drr394916 (0.13.0–0.14.0) and
// novaseq6000-drr276626 (before 0.13.0), are still available by name.
//
// The insert size is resolved separately, because it belongs to the
// library, not to the qualities:
//
//   - illumina.insert_size set (any field): it wins, whatever the profile,
//     with types.IlluminaSpec.WithDefaults filling the fields left empty;
//   - else illumina.profile set (any profile, novaseq6000-pooled
//     included): that profile's measured inserts (Profile.InsertSize;
//     novaseq6000-pooled lognormal 465 ± 140);
//   - else (no profile, no insert size): lognormal 455 ± 100
//     (types.DefaultInsertSizeMean and DefaultInsertSizeSD), not the
//     default profile's 465 ± 140, so that default paired output keeps the
//     insert sizes of earlier releases.
//
// So an unset profile and an explicit novaseq6000-pooled give the same
// qualities, mate coupling, errors and context factors, and differ only in
// the inserts of paired reads.
//
// The library GC bias (Profile.GCBias, #36; gcbias.go) follows the same
// rule (illumina.gc_bias): a named profile brings its run's bias to
// paired-end fragments sampled from a reference, an unset one none.
// novaseq6000-pooled has none: its pooled fit made two of three
// never-fitted runs further. The adapter read-through of short pairs
// (Profile.ReadThrough, #36; readthrough.go) follows it too
// (illumina.read_through); novaseq6000-pooled has none, because its runs'
// libraries use different adapters. So do read-2 failures
// (Profile.Read2Failure, illumina.read2_failures), measured on the same
// pairs; novaseq6000-pooled has none either. The quality_model linear does not use a
// profile (its substitution model, with illumina.errors quality, is
// ApplyErrors, unchanged).

import (
	"fmt"
	"slices"
	"strings"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// RunInfo describes the run a profile was fitted to (ENA metadata).
type RunInfo struct {
	Accession, Study string
	Instrument       string
	Center           string
	// Library is the library construction protocol as submitted.
	Library    string
	ReadLength int
	// Pairs is the number of read pairs the profile was fitted to.
	Pairs int
}

// RunStats are headline statistics of the measured reads: per mate (read
// 1, read 2) the mean quality, the fraction of bases at Q30 or more and of
// the bases of each lower bin (FracLower[b], the bin
// QualityParams.Bins[1+b]), and the proper pairs' insert sizes.
type RunStats struct {
	MeanQ, FracQ30                     [2]float64
	FracLower                          [][2]float64
	InsertMedian, InsertMean, InsertSD float64
}

// Profile is the Illumina model fitted to one run.
type Profile struct {
	// Name selects the profile (illumina.profile), e.g.
	// "novaseq6000-drr276626".
	Name string
	// Run describes the run the profile was fitted to; for a profile
	// pooled from several runs (Runs), the pool: its accessions and studies
	// joined by commas, its longest read length and its total pairs.
	Run RunInfo
	// Runs are the runs a pooled profile was fitted to, equal numbers of
	// read pairs of each (#36); nil for a profile fitted to one run.
	Runs  []RunInfo
	Stats RunStats
	// Read1 and Read2 are the quality models of the two mates (Read1 also
	// of single-end reads); Pairs couples their classes.
	Read1, Read2 QualityParams
	Pairs        PairParams
	Errors       ErrorParams
	// Indels is the indel-error model (#30): its shape is fitted to the
	// pooled runs, its insertion and deletion rates to the profile's own
	// (profile_indels.go, generated by
	// scripts/acceptance/calibrate/illumina/fit_indels.py).
	Indels IndelParams
	// InsertSize is the run's measured insert-size distribution, used when
	// illumina.insert_size is not set.
	InsertSize types.InsertSizeSpec
	// GCBias is the library GC bias of the run's fragments (#36; gcbias.go,
	// profile_gc.go, generated by
	// scripts/acceptance/calibrate/illumina/fit_gc.py), used as the insert
	// sizes are (illumina.gc_bias).
	GCBias GCBias
	// ReadThrough is the adapter read-through of the run's short pairs
	// (#36; readthrough.go, profile_readthrough.go, generated by
	// scripts/acceptance/calibrate/illumina/fit_readthrough.py), used as the
	// insert sizes are (illumina.read_through).
	ReadThrough ReadThrough
	// Read2Failure is the run's share of pairs whose read 2 fails, mostly
	// G calls (#36; readthrough.go, profile_readthrough.go), used as the
	// insert sizes are (illumina.read2_failures).
	Read2Failure Read2Failure

	// freq is the 4-base context frequency of the measured reads, over
	// which the context factors average to 1.
	freq *[256]float64
}

// DefaultProfile is the profile used when illumina.profile is not set.
// Its qualities, mate coupling, errors and context factors are used; its
// insert sizes are not (see the package's profile documentation above:
// unset, the insert size is lognormal 455 ± 100).
const DefaultProfile = "novaseq6000-pooled"

// profiles lists the fitted profiles, the default first: the NovaSeq 6000
// profiles of the binned model, then the HiSeq X Ten and HiSeq 2000
// profiles of the latent model (#39, #43).
var profiles = []*Profile{
	&profilePOOLED, &profileDRR394916, &profileDRR276626, &profileERR15600747,
	&profileHISEQXPOOLED, &profileERR1289419, &profileERR1407995, &profileERR1344066,
	&profileHISEQ2000POOLED, &profileERR194147, &profileERR194159, &profileERR194160,
}

// ProfileNames returns the names of the fitted profiles, the default first.
func ProfileNames() []string {
	out := make([]string, len(profiles))
	for i, p := range profiles {
		out[i] = p.Name
	}
	return out
}

// Profiles returns the fitted profiles, the default first.
func Profiles() []*Profile { return slices.Clone(profiles) }

// LookupProfile returns the profile called name (case-insensitive), or the
// default for "".
func LookupProfile(name string) (*Profile, error) {
	if name == "" {
		name = DefaultProfile
	}
	for _, p := range profiles {
		if strings.EqualFold(p.Name, name) {
			return p, nil
		}
	}
	return nil, fmt.Errorf("unknown illumina profile %q: want one of %s", name, strings.Join(ProfileNames(), ", "))
}

// Bins returns the quality values the profile writes (QualityParams.Bins),
// measured from its run.
func (p *Profile) Bins() []byte { return p.Read1.Bins }

// Validate reports whether the parts of p agree: both mates' quality
// models are valid with the same bins, the error model and the indel
// qualities have those bins, the mate coupling has a weight per pair of
// classes and the headline statistics a fraction per lower bin.
func (p *Profile) Validate() error {
	for m, q := range []QualityParams{p.Read1, p.Read2} {
		if err := q.Validate(); err != nil {
			return fmt.Errorf("%s read %d: %w", p.Name, m+1, err)
		}
	}
	bins := p.Bins()
	if !slices.Equal(p.Read2.Bins, bins) || !slices.Equal(p.Errors.Bins, bins) {
		return fmt.Errorf("%s: quality values read 1 %v, read 2 %v, errors %v", p.Name, bins, p.Read2.Bins, p.Errors.Bins)
	}
	if len(p.Errors.Lower) != len(bins)-2 {
		return fmt.Errorf("%s: %d error curves for %d lower bins", p.Name, len(p.Errors.Lower), len(bins)-2)
	}
	if p.Indels.Enabled() && (len(p.Indels.InsQual) != len(bins) || len(p.Indels.DelQual) != len(bins)) {
		return fmt.Errorf("%s: indel qualities over %d and %d values, not the %d bins", p.Name, len(p.Indels.InsQual), len(p.Indels.DelQual), len(bins))
	}
	if err := p.GCBias.Validate(); err != nil {
		return fmt.Errorf("%s: %w", p.Name, err)
	}
	if err := p.ReadThrough.Validate(bins); err != nil {
		return fmt.Errorf("%s: %w", p.Name, err)
	}
	if err := p.Read2Failure.Validate(bins); err != nil {
		return fmt.Errorf("%s: %w", p.Name, err)
	}
	if lp := p.Pairs.Latent; lp != nil {
		if p.Read1.Latent == nil || p.Read2.Latent == nil || len(p.Pairs.Joint) > 0 {
			return fmt.Errorf("%s: a latent pair coupling, but latent mates %t, %t and %d joint class rows", p.Name, p.Read1.Latent != nil, p.Read2.Latent != nil, len(p.Pairs.Joint))
		}
		if err := lp.validate(); err != nil {
			return fmt.Errorf("%s: %w", p.Name, err)
		}
		if tails := p.Read1.Latent.TailRate > 0 || p.Read2.Latent.TailRate > 0; tails != lp.Tails {
			return fmt.Errorf("%s: mates with tails %t, a pair coupling of tails %t", p.Name, tails, lp.Tails)
		}
	}
	hj := p.Pairs.HomopolymerJoint
	for _, joint := range [][][]float64{p.Pairs.Joint, hj[0], hj[1], hj[2], hj[3]} {
		if len(joint) == 0 {
			continue
		}
		if len(joint) != len(p.Read1.Classes) {
			return fmt.Errorf("%s: %d joint rows for %d read-1 classes", p.Name, len(joint), len(p.Read1.Classes))
		}
		for _, row := range joint {
			if len(row) != len(p.Read2.Classes) {
				return fmt.Errorf("%s: a joint row of %d for %d read-2 classes", p.Name, len(row), len(p.Read2.Classes))
			}
		}
	}
	if (hj[0] != nil || hj[1] != nil || hj[2] != nil || hj[3] != nil) &&
		(hj[0] == nil || !p.Pairs.Coupled() || p.Read1.hpClasses([]byte{}) == nil || p.Read2.hpClasses([]byte{}) == nil) {
		return fmt.Errorf("%s: joint class weights for homopolymer classes, but not both mates have them (or none for mates without a run)", p.Name)
	}
	if (p.Read1.GCQuality == nil) != (p.Read2.GCQuality == nil) {
		return fmt.Errorf("%s: a GC quality effect for one mate only", p.Name)
	}
	if !(p.Pairs.ChannelCorr >= 0 && p.Pairs.ChannelCorr <= 1) {
		return fmt.Errorf("%s: mate channel correlation %g", p.Name, p.Pairs.ChannelCorr)
	}
	if len(p.Stats.FracLower) != len(bins)-2 {
		return fmt.Errorf("%s: %d lower-bin fractions for %d lower bins", p.Name, len(p.Stats.FracLower), len(bins)-2)
	}
	return nil
}

// Params returns the quality model of mate (1 or 2; 1 for single-end
// reads).
func (p *Profile) Params(mate int) QualityParams {
	if mate == 2 {
		return p.Read2
	}
	return p.Read1
}

// The default profile's (DefaultProfile's) models.
var (
	// Read1 is the default quality model of read 1 (of single-end reads
	// too).
	Read1 QualityParams
	// Read2 is the default quality model of read 2.
	Read2 QualityParams
	// NovaSeqPairs couples the default models' read classes.
	NovaSeqPairs PairParams
	// NovaSeqErrors is the default profile's substitution model.
	NovaSeqErrors ErrorParams
)

// init sets the default models once the generated files' init functions
// (profile_channel.go and the others, which sort before this file and so
// run first) have completed the profiles.
func init() {
	Read1, Read2 = profilePOOLED.Read1, profilePOOLED.Read2
	NovaSeqPairs, NovaSeqErrors = profilePOOLED.Pairs, profilePOOLED.Errors
}

// linearErrors is the substitution model of the linear quality model
// (ApplyErrors): novaseq6000-drr276626's, the default profile when the
// linear model gained quality-matched errors, kept so that linear output
// does not change with the default profile.
var linearErrors = profileDRR276626.Errors

// ParamsFor returns the default quality parameters of mate (1 or 2).
func ParamsFor(mate int) QualityParams {
	if mate == 2 {
		return Read2
	}
	return Read1
}
