// Package illumina models Illumina short-read output: per-cycle binned base
// qualities, quality-matched substitution errors, indel errors and
// paired-end insert (fragment) sizes. Every function draws only from the *rand.Rand it is
// given, so output is a pure function of the caller's seed.
//
// The parameters are fitted to real data, one Profile per run (#35): the
// first 200,000 read pairs of an ENA run, Illumina NovaSeq 6000, human
// whole-genome sequencing, aligned to GRCh38 with minimap2.
// scripts/acceptance/illumina_calibrate.sh downloads the reads, measures
// them and writes the run's profile_<accession>.go; the measured tables are
// committed in scripts/acceptance/calibrate/illumina/results (DRR276626)
// and results/profiles/<accession>, and the tests compare each profile
// with its run.
//
// # Run profiles
//
// NovaSeq 6000 runs differ in their qualities more than the model's
// sequence-level effects: the quality level, the share of Q11, how often
// the quality changes between cycles and the Q37 error rate are properties
// of the run (results/heldout/calibration_stats.tsv), and the insert size
// is the library's. So the whole model (per-cycle curves, read classes and
// their mate coupling, stickiness, context factors, substitution model and
// insert sizes) is fitted to each run by the same pipeline, and selected by
// name (illumina.profile):
//
//   - novaseq6000-drr394916 (the default in 0.13.0–0.14.0): DRR394916, NCCHD, TruSeq DNA
//     PCR-Free, 2×151; mean Q 35.29 / 34.60 (read 1 / read 2), 90.3 % /
//     86.9 % at Q30 or more, Q11 4.0 % / 6.0 %, insert median 559;
//   - novaseq6000-drr276626 (the default of earlier releases): DRR276626,
//     SAGA_U, library not recorded, 2×151; mean Q 36.22 / 36.08, 95.4 % /
//     94.7 %, Q11 1.6 % / 2.0 %, insert median 446;
//   - novaseq6000-err15600747: ERR15600747, EBI / Southampton, Agilent
//     SureSelect QXT, 2×150; mean Q 34.57 / 34.31, 86.5 % / 85.5 %, Q11
//     5.8 % / 6.8 %, insert median 361;
//   - novaseq6000-pooled (the default, #36): the three runs above pooled, the same
//     200,000 pairs of each fitted together as one run, so that the read
//     classes span the runs (2×151; the 2×150 run's reads keep their
//     length); mean Q 35.36 / 34.99, 90.7 % / 89.0 %, Q11 3.8 % / 4.9 %,
//     inserts the pooled pairs' (median 462, lognormal 465 ± 140). Against
//     the NovaSeq 6000 runs no profile was fitted to it is the closest
//     profile (scripts/acceptance/calibrate/illumina/results/heldout,
//     profile_spread.tsv); against each fitted run it is further than that
//     run's own profile.
//
// The insert size belongs to the profile because a profile reproduces one
// run, and the run's library is part of it; illumina.insert_size overrides
// it. With no profile set, though, the insert size is lognormal 455 ± 100
// (DRR276626's), not the default profile's 465 ± 140: see "The default" in
// profiles.go for the exact rule. The figures in the rest of this
// documentation are DRR276626's, the run the model was first fitted to.
//
// # Qualities
//
// NovaSeq 6000 (RTA3) writes four quality values: Q2, Q11, Q25 and Q37,
// '#', ',', ':' and 'F' in Phred+33. These are the values in DRR276626 and
// in current NovaSeq 6000 output. Illumina's technical note "NovaSeq 6000
// System Quality Scores and RTA3 Software" (770-2017-010, 2017) lists
// 12, 23 and 37 (plus Q2 for no-calls), the values of the first instrument
// software; Illumina told users that NovaSeq Control Software v1.1 changed
// the bins to 2, 11, 25 and 37 without updating that note (reported in
// github.com/benjjneb/dada2 issue #791, 2019). A Q2 base is a no-call,
// written as N.
//
// # Bin sets
//
// The model is written for any small set of binned quality values (#39):
// QualityParams.Bins lists the values a run writes, measured from its reads
// (fit_illumina.py takes them from the run's quality columns and rejects a
// run with more than MaxBins), in increasing order: the no-call value
// first, the top bin last and the K lower bins between them. Every
// parameter the description below gives for Q11 and Q25, NovaSeq's K = 2
// lower bins, exists once per lower bin: the per-cycle curves (Frac), the
// final-cycle factors, the stickiness, the class multipliers, the context
// factors, the substitution-rate curves (ErrorParams.Lower) and the
// qualities of indel errors; the top bin takes what the lower bins and
// no-calls leave, and has one substitution rate (ErrorParams.Top). The
// NovaSeq profiles are this model with Bins = NovaSeqBins, and their output
// is the four-valued model's to the bit (identity_test.go pins it).
//
// A read's quality string is generated as follows (described for NovaSeq,
// Q11 and Q25 standing for the lower bins).
//
//   - The read draws a quality class k (weight w_k). Reads differ a lot:
//     in DRR276626 read 1, 11 % of reads have no base below Q37, the median
//     read has 3, and 5 % have more than 30. The classes multiply the
//     per-cycle fractions of Q11 and Q25 by m_k,11 and m_k,25.
//   - The mean fractions of Q11 and Q25 at cycle c, l_11(c) and l_25(c),
//     are piecewise linear in c between knots (fitted by least squares to
//     cycles 1-150), extended linearly past the last knot, and multiplied
//     by Final at a read's final cycle (the last cycle of a NovaSeq read is
//     about 25 % worse than the one before). So the class
//     k read has P(Q11) = m_k,11·l_11(c) and P(Q25) = m_k,25·l_25(c) at
//     cycle c (their sum capped at 0.98), P(Q2) = NoCall and Q37 otherwise.
//     The weights and multipliers were fitted by EM to the per-read counts
//     of Q11 and Q25 bases; they average to 1, so the mixture reproduces
//     l(c).
//   - Given its class a read's cycles are nearly independent: in the real
//     reads P(low | low k cycles earlier) is the same for every k from 1 to
//     80, so the clustering of low-quality calls comes from the read, not
//     from neighbouring cycles. A small stickiness (a Q11 cycle repeats
//     with probability Stick[0], a Q25 cycle with Stick[1], with the other
//     draws adjusted so the cycle's distribution is unchanged) matches the
//     measured P(Q11 | Q11) and P(Q25 | Q25) of adjacent cycles.
//   - Qualities depend on the read's bases (QualitiesFor, #35). In
//     DRR276626 read 1 the mean Q of T is 36.09, of A 36.21, of G 36.28 and
//     of C 36.36, and the 4-base context (two bases before, the base, one
//     after) matters more: P(Q25) is 0.047 at T followed by T and 0.019 at
//     C followed by A; after GG, read 2 has P(Q11) 0.060 at G and 0.018 at
//     C. The effect differs between read classes: in good reads low calls
//     fall at A/T-rich contexts (TTT about twice the average), in the
//     poorest at G/C-rich ones. So each class k multiplies its P(Q11) and
//     P(Q25) at a cycle by factors F_k(x) of the cycle's context x
//     (ReadClass.Context, 256 contexts), measured within the reads of each
//     class against the calls expected from the read's own counts, and
//     normalised to average 1 over the sample's context frequencies (the
//     per-cycle fractions and class levels are unchanged for reads of that
//     composition). Contexts past the read's ends or with N average over
//     the bases they could be.
//   - A read's low calls lean to some of its bases (ReadClass.Channel,
//     #36). On the NovaSeq's two-colour chemistry A shows in both dye
//     channels, C in red only, T in green only and G in neither, and a
//     cluster that shows one channel weakly has its low calls on the bases
//     that need it. In the pooled runs a read's low calls are more uneven
//     over its bases than counting and context give (mean chi-square
//     4.9–6.2 for reads with 5–79 low calls; 2.2–3.3 in reads generated
//     without the effect), and the mates' lean to C correlates 0.146
//     (0.003). So each read draws two channel values, correlated between
//     the mates (PairParams.ChannelCorr), and its class's ChannelEffect
//     turns them, with the read's GC, into factors on its lower bins at C,
//     G and T; the stickiness is refitted with them (ChannelStick).
//     Generated reads have 4.7–6.7 and 0.133
//     (scripts/acceptance/illumina_channels.sh,
//     results/channels/channel_compare.tsv).
//   - Quality falls after a run of A or T (HomopolymerEffect, #36). In
//     the pooled runs P(Q11) is 0.41 (read 1) and 0.46 (read 2) higher
//     11–20 cycles after a run of 20 or more than at the same cycles of
//     reads without one, 0.08 and 0.11 after one of 12 or 13, and it
//     stays high to the read's end; the cycles just before a run and
//     inside it rise less. The rise is nearly the same in runs whose own
//     rates differ 4.5 times, so it is added to the cycle's probabilities.
//     Reads differ in how much they lose (Strength: gamma strengths of
//     variance 2–22 after runs of 8 or 9, 0.04–0.13 after 20 or more),
//     and the effect changes the lower bins' stickiness (Stick). The read
//     classes were fitted to all reads, whose spread already includes that
//     loss, so reads with the effect take classes refitted to the reads
//     without a run (Weight, Mult), and the mates' joint class weights are
//     fitted to the pairs without one (PairParams.HomopolymerJoint):
//     without the effect those pairs' mates correlate 0.57 in reads
//     generated with the pooled profile, against 0.64 in its runs. Reads
//     with a run are also poorer as a whole, far from it (RunWeight), and
//     that loss is the read's, not its mate's: a mate with a run takes,
//     with probability 0.16–0.32, its class apart from its mate's. All of
//     it is fitted to each profile's run(s) by indirect inference against
//     reads generated from GRCh38 without the effect, then refined three
//     times against reads generated with it
//     (scripts/acceptance/illumina_homopolymer.sh). Generated reads add
//     what the runs add after a run (0.41 and 0.46; 0.07 and 0.11) and
//     those of the three never-fitted runs are 0.007–0.011 from it on
//     average (0.08 without); mean Q stays within 0.03 of the runs', and
//     the mates correlate within 0.016 of the runs over pairs without a
//     run.
//   - GC-rich and GC-poor reads are poorer (GCQuality, #36). By their true
//     GC (the reference over the read's span of a proper pair's fragment),
//     reads without a run of GC 0.75 or more have 2.3 and 2.5 times as
//     many calls below the top value as those of GC 0.40 to 0.45 in read 1
//     of DRR394916 and DRR276626 (1.3 in ERR15600747), and those of 0.15
//     to 0.20 1.12 to 1.2 times; generated without the effect they have
//     0.86 to 0.99 times. So each GC bin tilts the run-free reads' class
//     weights toward the poorer classes, raked so that reads of human GC
//     keep the profile's weights, fitted to each profile's run(s) by
//     indirect inference against reads generated from GRCh38 without the
//     effect and refined three times against reads generated with it
//     (scripts/acceptance/illumina_gcquality.sh). The curve of generated
//     reads by GC is on average 0.004–0.031 from the runs' (0.05–0.29
//     without), and the pooled profile's 0.047–0.12 from the three
//     never-fitted runs' (0.08–0.18 without); mean Q and the mates'
//     coupling do not change.
//
// The context factors were measured on called bases; the engine applies
// them to the true bases of the fragment and then draws substitutions from
// the qualities, which moves some low calls to the substituted base (by up
// to 0.04 in a base's mean Q).
//
// Read 2 has its own parameters (it has more Q11 and Q25 than read 1, as on
// every Illumina instrument).
//
// The two reads of a pair come from one cluster, and their qualities go
// together: in DRR276626 the correlation of the mates' counts of bases
// below Q30 is 0.37 (below Q20, 0.28), and pairs with both mates poor (5 or
// more bases below Q20) are 3.95 times as common as if the mates were
// independent; five NovaSeq 6000 runs from other centres show 0.42-0.57
// below Q20 (results/heldout/calibration_stats.tsv). So a pair draws its
// two read classes together (PairParams): Joint[k1][k2] was fitted by EM to
// the pairs' Q11 and Q25 counts with each mate's class levels fixed, and
// raked so its margins are the per-mate class weights, so each mate's
// qualities are distributed as before. The generated pairs of
// illumina_heldout.sh have the measured coupling: 0.37 and 0.29, a
// both-poor ratio of 3.87, and a mean correlation of the mates' 10-cycle
// block mean qualities of 0.062 (measured 0.064).
// Within their classes the mates' cycles are drawn independently: a
// low-quality event at the same cluster position in both reads is not
// modelled beyond the shared class.
//
// # Errors
//
// Real Illumina bins are not exactly their Phred values. The substitution
// rate of each bin was measured as the mismatch rate against GRCh38
// (primary alignments, MAPQ ≥ 30, soft clips, indels and N excluded) less
// the rate of the sample's own variants (0.092 % per base). The variant
// rate is the Q37 mismatch rate less the Q37 error rate where mates overlap
// (a mismatch in one mate where the other mate has the reference base). Q37
// bases (the top bin) have one rate, 3.2·10⁻⁴ (Phred 35, not 37). Q25 and
// Q11 bases (each lower bin) get worse along the read:
// e(c) = late − (late − early)·exp(−(c−1)/τ), Q11
// from 2.9 % at cycle 1 to 8.3 % at cycle 150 (Phred Q11 is 7.9 %), Q25
// from 0.07 % to 0.25 % (Phred Q25 is 0.32 %); in DRR394916 and
// ERR15600747 Q25 rises ever faster (τ < 0), from 0.13 % and 0.07 % to
// 0.72 % and 0.85 %. The rate also depends on the base: C and T are
// miscalled more often than A and G (BaseFactor), and the
// substituted base follows the measured spectrum (Matrix: C→A, G→T, T→A,
// T→G and A→C dominate; C→T and T→C are rare), both measured from Q11
// mismatches, of which about 99 % are sequencing errors, and applied to
// every bin.
//
// Indel errors (#30) are modelled too (indels.go, IndelParams): 1.2·10⁻⁵
// per base in the pooled runs (insertions 4.6·10⁻⁶, deletions 7.5·10⁻⁶;
// 0.4 % of the sequencing errors where mates overlap, which are 3.4·10⁻³
// per base), mostly slips in long homopolymers and tandem repeats. An
// earlier estimate of 7·10⁻⁵ (25 events, DRR276626) counted mates that end
// inside a long homopolymer, misaligned repeats, indels the two mates'
// alignments place differently and mismatches aligned as gaps, which the
// measurement now leaves out (scripts/acceptance/illumina_indels.sh).
//
// # Limitations
//
// Each profile's reads come from the first tile of one lane of one run and
// one library; other instruments (NovaSeq X uses other bins) and read
// lengths are not measured, and a profile is a copy of its run, not a
// model of how runs vary. Beyond 151 cycles (150 for ERR15600747) the
// curves are extrapolated. In the lower-quality runs read 2's G calls are
// poorer than the classes and contexts make them (mean Q of G 0.20 lower in
// DRR394916, 0.33 in ERR15600747); the channel effects bring that to 0.04
// and 0.18, but put ERR15600747's read 1 G 0.10 above the run's (0.04
// without), and overshoot the run's unevenness in reads with 20–79 low
// calls and fall short in reads with 80 or more. The channel offsets of a
// class do not depend on GC, while the runs' GC-rich reads are poorer, so
// the offsets of a mate's classes are shifted together until its overall
// low-call rates per base are the run's (fit_channel.py). The context
// factors do not change with cycle (some do in the real reads: after GG on
// read 2 the excess of Q11 is largest in the first 30 cycles). A read's
// class depends on its sequence only through its runs of A or T and its
// GC, but real reads with artefacts such as read 2 poly-G are poorer too
// (results/class_reads.tsv), so P(Q11) by context follows the measured one
// less closely than P(Q25). The GC quality effect is one curve per
// profile, and runs' curves differ: the pooled profile's reads of GC 0.15
// to 0.20 are 1.17 times as poor as those of 0.40 to 0.45, as in its
// three runs, while two of the never-fitted runs' are barely poorer, if
// at all (0.93 to 1.05), and DRR260182, whose GC-rich reads are poorer by
// less, is 0.02 further from the generated curve with the effect than
// without it. Reads with a run of A or T take RunWeight whatever their GC.
// The homopolymer effect leaves out runs of C or G: real reads are poor
// before them already, as if poor reads made them (the G runs of failing
// reads 2, ReadThrough and Read2Failure). Runs of 30 or more are 3.7 times
// as common in DRR276626's reads 2 as in reads from GRCh38, and poorer;
// poor reads seem to lengthen runs, which the model's errors do not. The
// class weights of reads with a run are fitted to their cycles more than 20
// before it and give read 2's cycles 81 or more after a run of 8 or 9
// about twice the run's loss (0.025–0.034 against 0.009–0.016 in Q11). The
// effect follows the runs of the read's true bases, so reads of another
// composition than human (uniform bases have fewer runs) are better than
// the profile's. No-calls are placed independently at the measured rate
// (real no-calls come in whole-cycle events: the 11 N of DRR276626's
// sample are all at read 1 cycle 22).
//
// # Insert sizes
//
// InsertSampler draws fragment lengths from a normal or log-normal
// distribution, redrawing values outside [max(Min, read length), Max].
// Fragments shorter than the read (adapter read-through) are not modelled.
package illumina

import (
	"fmt"
	"math"
	"math/rand/v2"
	"slices"

	"github.com/scttfrdmn/phantom-science/internal/detmath"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// NovaSeq 6000 (RTA3) quality values (Phred scores).
const (
	QNoCall = 2  // '#': no-call, written as N
	QLow    = 11 // ','
	QMid    = 25 // ':'
	QHigh   = 37 // 'F'
)

// NovaSeqBins is the bin set of NovaSeq 6000 (RTA3) runs, the quality
// values in increasing order (see QualityParams.Bins).
var NovaSeqBins = []byte{QNoCall, QLow, QMid, QHigh}

// MaxBins bounds the number of quality values of a bin set.
const MaxBins = 64

// maxLow caps the summed probability of a class's lower bins at a cycle.
const maxLow = 0.98

// ones holds the context factors of no context effect.
var ones = func() (v [MaxBins]float64) {
	for i := range v {
		v[i] = 1
	}
	return v
}()

// ReadClass is a read quality class: a share of reads and the factors by
// which their fractions of each lower bin differ from the mean.
type ReadClass struct {
	Weight float64
	// Mult[b] multiplies the per-cycle fraction of lower bin b
	// (QualityParams.Frac[b]).
	Mult []float64
	// Context, when set, multiplies the class's lower-bin probabilities at
	// a cycle by factors of the cycle's sequence context (QualitiesFor);
	// nil means no context effect.
	Context *ContextFactors
	// Channel, when set, gives each read of the class its own strengths
	// of the two dye channels (QualitiesFor; see ChannelEffect); nil means
	// none.
	Channel *ChannelEffect
}

// ChannelGC is the read GC at which ChannelEffect.Offset is given.
const ChannelGC = 0.4

// ChannelEffect is how the reads of a class differ in the two channels of
// a two-colour instrument (#36). On NovaSeq 6000 an A is seen in both the
// red and the green channel, C in red only, T in green only and G in
// neither, and clusters differ in how well each channel shows: in a
// cluster whose green channel is weak, its C and G calls (no green) are
// less certain, and its A and T calls are not. A read draws log factors
// (g, r) of the missing green and the missing red channel from a
// bivariate normal: mean Slope·(GC − ChannelGC), GC the read's, covariance
// Chol·Cholᵀ. At its C calls the probability of lower bin b is multiplied
// by exp(o_C + s_b·g), at its G calls by exp(o_G + s_b·(g + r)), at its T
// calls by exp(o_T + s_b·r) and at its A calls by 1, with s_b the bin's
// QualityParams.ChannelScale and o = Offset[b], each divided by its mean
// over the read's cycles past the head weighted by the bin's context
// factors there, so the read keeps its expected share of each lower bin.
// The offsets are the class's mean preference of the bin's calls for C, G
// and T over A at ChannelGC beyond its context factors: the reads'
// channels vary about them.
type ChannelEffect struct {
	// Offset[b] holds lower bin b's log factors of C, G and T at ChannelGC
	// (o_C, o_G, o_T).
	Offset [][3]float64
	// Slope holds the change of the mean of (g, r) with the read's GC.
	Slope [2]float64
	// Chol is the lower Cholesky factor of the covariance of (g, r):
	// {L11, L21, L22}.
	Chol [3]float64
}

// channelFactors returns the factors of the lower bins at each base (A,
// C, G, T) for standard normal values z, in a read of GC content gc whose
// lower bin b has, without the effect, weight w[4·b + base] at the base:
// entry 4·b + base, each bin's divided by its w-weighted mean.
func (ch *ChannelEffect) channelFactors(w []float64, gc float64, z [2]float64, scale []float64) []float64 {
	f := make([]float64, 4*len(scale))
	g := float64(ch.Slope[0]*(gc-ChannelGC)) + float64(ch.Chol[0]*z[0])
	rd := float64(ch.Slope[1]*(gc-ChannelGC)) + float64(ch.Chol[1]*z[0]) + float64(ch.Chol[2]*z[1])
	for b, s := range scale {
		v, wb, o := f[4*b:4*b+4], w[4*b:4*b+4], ch.Offset[b]
		v[0], v[1], v[2], v[3] = 1, detmath.Exp(o[0]+float64(s*g)), detmath.Exp(o[1]+float64(s*(g+rd))), detmath.Exp(o[2]+float64(s*rd))
		mean, tot := 0.0, 0.0
		for i := range v {
			mean += float64(wb[i] * v[i])
			tot += wb[i]
		}
		if !(mean > 0) {
			v[0], v[1], v[2], v[3] = 1, 1, 1, 1
			continue
		}
		for i := range v {
			v[i] = float64(v[i] * (tot / mean))
		}
	}
	return f
}

// channelWeights returns the weights of channelFactors for the class k of
// a read seq of n cycles: the sum of each lower bin's context factors at
// the cycles past the head of each base; and the read's GC content.
func (p QualityParams) channelWeights(k *ReadClass, seq []byte, n int) (w []float64, gc float64) {
	nl := len(p.Bins) - 2
	w = make([]float64, 4*nl)
	var cnt [4]int
	for c := range n {
		i := baseIndex[seq[c]]
		if i < 0 {
			continue
		}
		cnt[i]++
		if c < len(p.Head) {
			continue
		}
		f := ones[:nl]
		if k.Context != nil {
			f = k.Context.at(contextAt(seq, c))
		}
		for b := range nl {
			w[4*b+int(i)] += f[b]
		}
	}
	if tot := cnt[0] + cnt[1] + cnt[2] + cnt[3]; tot > 0 {
		gc = float64(cnt[1]+cnt[2]) / float64(tot)
	}
	return w, gc
}

// ContextFactors are the factors by which a read class's lower-bin
// probabilities at a cycle depend on the cycle's 4-base context: the bases
// two before, one before, at and one after the cycle, in sequencing
// orientation. F[b][x] is the factor of lower bin b, x indexed by
// ContextIndex.
type ContextFactors struct {
	F [][256]float64
	// ext[e·K + b] holds the factor of lower bin b (K = len(F)) of a
	// context with unknown positions (past the read's ends, or not
	// A/C/G/T), averaged over the contexts that match its known bases,
	// weighted by the context frequencies of the measured reads
	// (NewContextFactors); e is 125·s(−2) + 25·s(−1) + 5·s(0) + s(+1) with
	// s = 4 for unknown. For fully known contexts it holds F.
	ext []float64
}

// NewContextFactors returns the factors f[b] of each lower bin b (indexed
// by ContextIndex) with the averages for contexts with unknown bases
// precomputed, weighted by the context frequencies freq of the reads they
// were measured on.
func NewContextFactors(freq *[256]float64, f ...[256]float64) *ContextFactors {
	k := len(f)
	cf := &ContextFactors{F: f, ext: make([]float64, 625*k)}
	var acc [MaxBins]float64
	for e := range 625 {
		s := [4]int{e / 125, e / 25 % 5, e / 5 % 5, e % 5}
		clear(acc[:k])
		var w float64
		for x := range 256 {
			d := [4]int{x >> 6, x >> 4 & 3, x >> 2 & 3, x & 3}
			if (s[0] != 4 && s[0] != d[0]) || (s[1] != 4 && s[1] != d[1]) ||
				(s[2] != 4 && s[2] != d[2]) || (s[3] != 4 && s[3] != d[3]) {
				continue
			}
			pi := freq[x]
			for b := range k {
				acc[b] += float64(pi * f[b][x])
			}
			w += pi
		}
		for b := range k {
			v := 1.0
			if w > 0 {
				v = acc[b] / w
			}
			cf.ext[e*k+b] = v
		}
	}
	return cf
}

// at returns the factors of the lower bins at extended context e.
func (f *ContextFactors) at(e int) []float64 {
	k := len(f.F)
	return f.ext[e*k : e*k+k]
}

// ContextIndex returns the index 64·b(−2) + 16·b(−1) + 4·b(0) + b(+1) of
// the context of A/C/G/T bases b (A, C, G, T = 0-3) in ContextFactors, or
// -1 if a byte is not A, C, G or T.
func ContextIndex(prev2, prev, base, next byte) int {
	x := 0
	for _, b := range [4]byte{prev2, prev, base, next} {
		i := baseIndex[b]
		if i < 0 {
			return -1
		}
		x = x<<2 | int(i)
	}
	return x
}

// contextSymbol maps A, C, G, T (either case) to 0-3 and every other byte
// to 4 (unknown).
var contextSymbol = func() (t [256]uint8) {
	for i := range t {
		t[i] = 4
	}
	for i := range len(acgt) {
		b := acgt[i]
		t[b], t[b+'a'-'A'] = uint8(i), uint8(i) // #nosec G115 -- i < 4
	}
	return t
}()

// contextAt returns the extended context index (see ContextFactors.ext) of
// 0-based cycle c of seq.
func contextAt(seq []byte, c int) int {
	e := 0
	for i := c - 2; i <= c+1; i++ {
		s := 4
		if i >= 0 && i < len(seq) {
			s = int(contextSymbol[seq[i]])
		}
		e = e*5 + s
	}
	return e
}

// QualityParams parameterises the binned quality model of one mate (see
// the package documentation).
type QualityParams struct {
	// Bins are the quality values (Phred scores) the run writes, measured
	// from its reads, in increasing order: Bins[0] is the no-call (written
	// as N), the last the top bin, and the K = len(Bins) − 2 values between
	// them the lower bins, whose shares the model fits; the top bin takes
	// the rest. NovaSeq 6000: 2, 11, 25, 37 (NovaSeqBins).
	Bins []byte
	// Head, when set, holds the measured distribution over Bins of each
	// of a read's first len(Head) cycles, at which the run never writes
	// its top bin (HiSeq X: no Q42 in cycles 1-5, and cycle 1 at most Q32
	// in all but about 1 read in 100,000).
	// Those cycles are drawn from it alone, whatever the read's class and
	// sequence; the curves, classes, stickiness and context factors are of
	// the cycles after it, the first of which is drawn afresh as a read's
	// first cycle is. NovaSeq 6000 has no head.
	Head [][]float64
	// Knots are 1-based cycles in increasing order; Frac[b] are the mean
	// fractions of lower bin b (Bins[1+b]) at those cycles.
	Knots []int
	Frac  [][]float64
	// Final[b] multiplies the fraction of lower bin b at a read's last
	// cycle.
	Final []float64
	// Classes are the read quality classes; their weights sum to 1 and
	// their weighted factors average to 1.
	Classes []ReadClass
	// Stick[b] is the probability that a cycle of lower bin b is repeated
	// at the next cycle beyond its share of that cycle.
	Stick []float64
	// NoCall is P(no-call) per base.
	NoCall float64
	// ChannelScale[b] scales the channel factors (ChannelEffect) at lower
	// bin b; set (one per lower bin) when a class has a channel effect.
	ChannelScale []float64
	// ChannelStick, when set, replaces Stick for a read with channel
	// factors (a class with a channel effect and a sequence): the
	// stickiness refitted with the channel effects, which move low calls
	// between a read's bases and so change how often a lower bin repeats at
	// the next cycle (#36). The homopolymer effect's Stick, when set,
	// replaces both.
	ChannelStick []float64
	// Homopolymer is the loss of quality after runs of A or T (#36;
	// HomopolymerEffect), nil for none.
	Homopolymer *HomopolymerEffect
	// GCQuality makes the class weights of a read without a run of A or T
	// depend on its GC (#36; GCQuality), nil for none. It needs
	// Homopolymer's classes (HomopolymerEffect.Weight).
	GCQuality *GCQuality
	// Latent, when set, is the latent quality model (#39, #43; latent.go),
	// which draws the read's values instead of the read classes: the
	// fields above but Bins are then unused and empty.
	Latent *LatentQuality
}

// lower returns the number of lower bins.
func (p QualityParams) lower() int { return len(p.Bins) - 2 }

// HeadCycles returns the number of a read's first cycles at which the run
// never writes its top value (Head; for a latent model, the cycles whose
// thresholds leave the top value out), whose qualities indel errors keep.
func (p QualityParams) HeadCycles() int {
	if p.Latent != nil {
		return p.Latent.headCycles()
	}
	return len(p.Head)
}

// Validate reports whether p's parts agree on its bins: at least one lower
// bin, increasing values below MaxBins of them, a curve, a final factor and
// a stickiness per lower bin, a distribution over the bins per head cycle,
// and a factor per lower bin in every class.
func (p QualityParams) Validate() error {
	n, k := len(p.Bins), p.lower()
	if n < 3 || n > MaxBins {
		return fmt.Errorf("%d quality values, want 3 to %d", n, MaxBins)
	}
	for i := 1; i < n; i++ {
		if p.Bins[i] <= p.Bins[i-1] {
			return fmt.Errorf("quality values %v not increasing", p.Bins)
		}
	}
	if p.Latent != nil {
		if len(p.Frac) != 0 || len(p.Classes) != 0 || len(p.Head) != 0 || p.Homopolymer != nil || p.GCQuality != nil {
			return fmt.Errorf("a latent quality model with read classes, curves, a head or their effects")
		}
		return p.Latent.validate(p.Bins)
	}
	if len(p.Frac) != k || len(p.Final) != k || len(p.Stick) != k {
		return fmt.Errorf("%d lower bins, %d curves, %d final factors, %d stickiness", k, len(p.Frac), len(p.Final), len(p.Stick))
	}
	if len(p.Knots) == 0 {
		return fmt.Errorf("no knots")
	}
	for b, v := range p.Frac {
		if len(v) != len(p.Knots) {
			return fmt.Errorf("lower bin Q%d: %d values for %d knots", p.Bins[1+b], len(v), len(p.Knots))
		}
	}
	for c, h := range p.Head {
		if len(h) != n {
			return fmt.Errorf("head cycle %d: %d values for %d bins", c+1, len(h), n)
		}
		s := 0.0
		for _, v := range h {
			if v < 0 {
				return fmt.Errorf("head cycle %d: negative probability %g", c+1, v)
			}
			s += v
		}
		if math.Abs(s-1) > 1e-4 {
			return fmt.Errorf("head cycle %d: probabilities sum to %g", c+1, s)
		}
	}
	if len(p.Classes) == 0 {
		return fmt.Errorf("no read classes")
	}
	for i, c := range p.Classes {
		if len(c.Mult) != k || (c.Context != nil && len(c.Context.F) != k) {
			return fmt.Errorf("class %d: factors for a different number of lower bins than %d", i, k)
		}
		if ch := c.Channel; ch != nil {
			if len(p.ChannelScale) != k || len(ch.Offset) != k {
				return fmt.Errorf("class %d has a channel effect, but %d channel scales and %d offsets for %d lower bins", i, len(p.ChannelScale), len(ch.Offset), k)
			}
			if !(ch.Chol[0] >= 0 && ch.Chol[2] >= 0) {
				return fmt.Errorf("class %d: channel Cholesky factor %v", i, ch.Chol)
			}
			vals := []float64{ch.Slope[0], ch.Slope[1], ch.Chol[0], ch.Chol[1], ch.Chol[2]}
			for _, o := range ch.Offset {
				vals = append(vals, o[:]...)
			}
			for _, v := range vals {
				if math.IsNaN(v) || math.IsInf(v, 0) {
					return fmt.Errorf("class %d: channel effect %+v", i, *ch)
				}
			}
		}
	}
	if p.ChannelStick != nil && len(p.ChannelStick) != k {
		return fmt.Errorf("%d channel stickiness values for %d lower bins", len(p.ChannelStick), k)
	}
	for _, v := range p.ChannelStick {
		if !(v >= 0 && v < 1) {
			return fmt.Errorf("channel stickiness %v", p.ChannelStick)
		}
	}
	for _, s := range p.ChannelScale {
		if !(s >= 0) || math.IsInf(s, 1) {
			return fmt.Errorf("channel scales %v", p.ChannelScale)
		}
	}
	if p.Homopolymer != nil {
		if err := p.Homopolymer.validate(k, len(p.Classes)); err != nil {
			return err
		}
	}
	if p.GCQuality != nil {
		if p.Homopolymer == nil || p.Homopolymer.Weight == nil {
			return fmt.Errorf("GC quality without the homopolymer effect's read classes")
		}
		if err := p.GCQuality.validate(len(p.Classes)); err != nil {
			return err
		}
	}
	return nil
}

// WithoutHomopolymer returns p without its homopolymer effect and the GC
// quality effect, which weights its classes (a copy; p is not changed).
func (p QualityParams) WithoutHomopolymer() QualityParams {
	p.Homopolymer, p.GCQuality = nil, nil
	return p
}

// HasChannels reports whether a class of p has a channel effect.
func (p QualityParams) HasChannels() bool {
	for i := range p.Classes {
		if p.Classes[i].Channel != nil {
			return true
		}
	}
	return false
}

// WithoutChannels returns p without its channel effects and the
// stickiness refitted with them (a copy; p is not changed).
func (p QualityParams) WithoutChannels() QualityParams {
	if !p.HasChannels() {
		return p
	}
	p.Classes = slices.Clone(p.Classes)
	for i := range p.Classes {
		p.Classes[i].Channel = nil
	}
	p.ChannelScale, p.ChannelStick = nil, nil
	return p
}

// curve evaluates the piecewise-linear curve vals over p.Knots at 1-based
// cycle x, starting the knot search at *j (cycles must not decrease between
// calls sharing j).
func (p QualityParams) curve(vals []float64, x int, j *int) float64 {
	k := p.Knots
	if x <= k[0] || len(k) == 1 {
		return vals[0]
	}
	for *j < len(k)-2 && x > k[*j+1] {
		*j++
	}
	t := float64(x-k[*j]) / float64(k[*j+1]-k[*j])
	return max(0, vals[*j]+float64(t*(vals[*j+1]-vals[*j])))
}

// means sets m[b] to the mean fraction of lower bin b at 0-based cycle c of
// a read of n cycles.
func (p QualityParams) means(m []float64, c, n int, j *int) {
	for b, v := range p.Frac {
		m[b] = p.curve(v, c+1, j)
		if c == n-1 {
			m[b] = float64(m[b] * p.Final[b])
		}
	}
}

// target sets t (one entry per Bins) to the distribution of a class of
// multipliers mult given the mean fractions m of the lower bins, their
// context factors f (ones for none) and the probabilities add added to
// them (HomopolymerEffect; nil for none).
func (p QualityParams) target(t []float64, mult, m, f, add []float64) {
	nl := len(m)
	s := 0.0
	for b := range nl {
		v := float64(float64(mult[b]*m[b]) * f[b])
		if add != nil {
			v += add[b]
		}
		t[1+b] = v
		s += v
	}
	if s > maxLow {
		for b := range nl {
			t[1+b] = t[1+b] * maxLow / s
		}
	}
	nc := p.NoCall
	t[0] = nc
	top := 1 - nc
	for b := range nl {
		top -= t[1+b]
	}
	t[nl+1] = max(0, top)
}

// average returns the distribution over Bins at 0-based cycle c of a read
// of n cycles, averaged over the read classes, with each class's factors of
// the cycle's context in seq (none for a nil seq).
func (p QualityParams) average(seq []byte, c, n int) []float64 {
	if c < len(p.Head) {
		// the measured fractions, normalised (they are rounded)
		t := slices.Clone(p.Head[c])
		s := 0.0
		for _, v := range t {
			s += v
		}
		for i := range t {
			t[i] /= s
		}
		return t
	}
	nb := len(p.Bins)
	var m, ct [MaxBins]float64
	j := 0
	p.means(m[:nb-2], c, n, &j)
	e := 0
	var add []float64
	hc := p.hpClasses(seq)
	var cw []float64 // the effect's class weights for seq
	if seq != nil {
		e = contextAt(seq, c)
		if h := p.Homopolymer; h != nil {
			lv, ok := h.levels(n, nb-2)
			if !ok {
				h.lower(m[:nb-2], c, nil)
			} else {
				h.lower(m[:nb-2], c, &lv)
			}
			if sl := h.slots(seq)[c]; sl >= 0 {
				add = h.add(sl)
			}
		}
		if hc != nil {
			cw = p.seqWeights(hc, seq)
		}
	}
	t := make([]float64, nb)
	w := 0.0
	for i := range p.Classes {
		k := &p.Classes[i]
		f := ones[:nb-2]
		if seq != nil && k.Context != nil {
			f = k.Context.at(e)
		}
		kw, mult := k.Weight, k.Mult
		if hc != nil {
			kw, mult = cw[i], hc.Mult[i]
		}
		p.target(ct[:nb], mult, m[:nb-2], f, add)
		for b := range t {
			t[b] += float64(kw * ct[b])
		}
		w += kw
	}
	for b := range t {
		t[b] /= w
	}
	return t
}

// Target returns the distribution over Bins at 0-based cycle c of a read of
// n cycles, averaged over the read classes. With a homopolymer effect it
// is the mean of reads of human composition: those with runs of A or T at
// the effect's rates.
func (p QualityParams) Target(c, n int) []float64 { return p.average(nil, c, n) }

// hpClasses returns p's homopolymer effect when a read with bases seq
// takes its read classes (HomopolymerEffect.Weight and Mult), else nil.
func (p QualityParams) hpClasses(seq []byte) *HomopolymerEffect {
	if seq != nil && p.Homopolymer != nil && p.Homopolymer.Weight != nil {
		return p.Homopolymer
	}
	return nil
}

// class returns the index of the class of a uniform u.
func (p QualityParams) class(u float64) int {
	acc := 0.0
	for i, k := range p.Classes {
		acc += k.Weight
		if u < acc {
			return i
		}
	}
	return len(p.Classes) - 1
}

// PairParams couples the read classes of the two reads of a pair (#35):
// Joint[k1][k2] is the share of pairs whose read 1 is in class k1 of its
// QualityParams and read 2 in class k2 of its own. The shares sum to 1 and
// the margins are the classes' weights, so each mate's reads keep their
// class mixture; a nil Joint leaves the mates independent.
type PairParams struct {
	Joint [][]float64
	// HomopolymerJoint, when set, is Joint for mates with homopolymer
	// effects that have their own read classes (HomopolymerEffect.Weight),
	// by whether each mate has a run (WithHomopolymer): [0] neither, [1]
	// read 1 only, [2] read 2 only, [3] both, a nil one taking [0]. [0] is
	// fitted to the pairs neither mate of which has a run; the others are
	// it raked to the mates' class weights (RunWeight for a mate with a
	// run).
	HomopolymerJoint [4][][]float64
	// ChannelCorr is the correlation of the mates' channel values
	// (ChannelEffect): one cluster's two reads see its channels alike.
	ChannelCorr float64
	// Latent, when set, couples the levels and slopes of mates with latent
	// quality models (QualityParams.Latent, #39) instead of Joint's
	// classes.
	Latent *LatentPair
}

// ReadDraw is what a pair draws for the qualities of each of its reads
// (PairParams.Draw): the read's class and, when the reads have channel
// effects, the read's two standard normal channel values.
type ReadDraw struct {
	// Class is an index into the read's QualityParams.Classes; outside
	// them the read draws its class.
	Class int
	// Channel holds the read's channel values when HasChannel is set;
	// otherwise a read whose class has a channel effect draws them.
	Channel    [2]float64
	HasChannel bool
	// Latent holds the read's level and slope (g, h) of a latent quality
	// model when HasLatent is set (PairParams.Latent); otherwise the read
	// draws them.
	Latent    [2]float64
	HasLatent bool
	// Tail is the uniform that decides whether the read fails
	// (LatentQuality.TailRate) when HasTail is set (LatentPair.Tails);
	// otherwise the read draws it.
	Tail    float64
	HasTail bool
}

// Draw draws both reads' quality draws of a pair from r: one r.Float64()
// for the classes (Classes) and, with channels, six detmath.NormFloat64
// values: two shared and two of each mate, mixed so that the mates'
// values have correlation ChannelCorr. With Latent it draws only the
// mates' latent levels and slopes (LatentPair, four detmath.NormFloat64
// values) and, with LatentPair.Tails, the mates' tail uniform (one
// r.Float64()).
func (p PairParams) Draw(r *rand.Rand, channels bool) [2]ReadDraw {
	if p.Latent != nil {
		// four detmath.NormFloat64 values, no class
		v := p.Latent.draw(r)
		d := [2]ReadDraw{{Class: -1, Latent: [2]float64{v[0], v[1]}, HasLatent: true}, {Class: -1, Latent: [2]float64{v[2], v[3]}, HasLatent: true}}
		if p.Latent.Tails {
			// and one r.Float64() for both mates' tails
			u := r.Float64()
			for m := range d {
				d[m].Tail, d[m].HasTail = u, true
			}
		}
		return d
	}
	k1, k2 := p.Classes(r.Float64())
	d := [2]ReadDraw{{Class: k1}, {Class: k2}}
	if !channels {
		return d
	}
	var s [2]float64
	s[0], s[1] = detmath.NormFloat64(r), detmath.NormFloat64(r)
	a, b := math.Sqrt(p.ChannelCorr), math.Sqrt(1-p.ChannelCorr)
	for m := range d {
		for i := range 2 {
			d[m].Channel[i] = float64(a*s[i]) + float64(b*detmath.NormFloat64(r))
		}
		d[m].HasChannel = true
	}
	return d
}

// WithHomopolymer returns p for mates with homopolymer effects, read 1
// with a run (HomopolymerEffect.HasRun) if run1 and read 2 if run2: with
// HomopolymerJoint's for them as Joint when it is set (a copy; p is not
// changed).
func (p PairParams) WithHomopolymer(run1, run2 bool) PairParams {
	i := 0
	if run1 {
		i++
	}
	if run2 {
		i += 2
	}
	if p.HomopolymerJoint[i] == nil {
		i = 0
	}
	if p.HomopolymerJoint[i] != nil {
		p.Joint = p.HomopolymerJoint[i]
	}
	return p
}

// Coupled reports whether p couples the mates' qualities: their classes
// (Joint) or their latent levels and slopes (Latent).
func (p PairParams) Coupled() bool { return len(p.Joint) > 0 || p.Latent != nil }

// Classes returns the read-1 and read-2 classes of a pair for a uniform u
// (cells in row-major order).
func (p PairParams) Classes(u float64) (k1, k2 int) {
	acc := 0.0
	for i, row := range p.Joint {
		for j, w := range row {
			acc += w
			if u < acc {
				return i, j
			}
		}
	}
	last := len(p.Joint) - 1
	return last, len(p.Joint[last]) - 1
}

// pick returns the index of a uniform u under weights w (which sum to 1):
// the last index takes what the others leave.
func pick(w []float64, u float64) int {
	acc := 0.0
	for i, x := range w[:len(w)-1] {
		acc += x
		if u < acc {
			return i
		}
	}
	return len(w) - 1
}

// headPick returns the index in Bins of a uniform u under the distribution
// of head cycle c. The last value of nonzero probability takes the rounding
// of the measured fractions, so a value the run never writes at the cycle
// (the top bin) is never drawn.
func (p QualityParams) headPick(c int, u float64) int {
	h := p.Head[c]
	last := len(h) - 1
	for last > 0 && h[last] == 0 {
		last--
	}
	return pick(h[:last+1], u)
}

// TargetFor returns the distribution over Bins at 0-based cycle c of the
// read seq (sequencing orientation), averaged over the read classes, with
// each class's factors of the cycle's context in seq and the homopolymer
// effect's addition at the read's mean strength, but without the classes'
// channel effects (ReadClass.Channel) and the effect's strengths, which
// vary from read to read; the stickiness follows a jump in it with a lag.
func (p QualityParams) TargetFor(seq []byte, c int) []float64 { return p.average(seq, c, len(seq)) }

// Qualities returns n binned Phred scores (not ASCII) for one read without
// a sequence (no context factors), drawing one value from r for the read's
// class and one per cycle.
func (p QualityParams) Qualities(r *rand.Rand, n int) []byte {
	return p.qualities(r, nil, n, ReadDraw{Class: -1})
}

// QualitiesFor returns binned Phred scores (not ASCII) for the bases seq of
// one read in sequencing orientation (seq[i] is read at cycle i): the
// probabilities of the lower bins at each cycle are those of the read's
// class times the class's factors of the cycle's context
// (ReadClass.Context) and the read's channel factors (ReadClass.Channel).
// It draws from r one value for the read's class, two
// detmath.NormFloat64 values for its channel factors if its class has a
// channel effect, one value for its homopolymer strength if it has a run
// of the homopolymer effect (HomopolymerEffect.Strength), and one value
// per cycle.
func (p QualityParams) QualitiesFor(r *rand.Rand, seq []byte) []byte {
	return p.qualities(r, seq, len(seq), ReadDraw{Class: -1})
}

// QualitiesForClass is QualitiesFor for a read of class k (an index into
// Classes, e.g. from PairParams.Classes): it draws only the per-cycle
// values from r. A k outside Classes draws the class from r, as
// QualitiesFor does.
func (p QualityParams) QualitiesForClass(r *rand.Rand, seq []byte, k int) []byte {
	return p.qualities(r, seq, len(seq), ReadDraw{Class: k})
}

// QualitiesForDraw is QualitiesFor for a read with the pair's draw d
// (PairParams.Draw): it draws the class, and the channel values, only
// where d does not hold them.
func (p QualityParams) QualitiesForDraw(r *rand.Rand, seq []byte, d ReadDraw) []byte {
	return p.qualities(r, seq, len(seq), d)
}

// qualities draws n qualities of the class and channel values of d (drawn
// from r where d does not hold them), with the context and channel
// factors of seq unless seq is nil.
func (p QualityParams) qualities(r *rand.Rand, seq []byte, n int, d ReadDraw) []byte {
	if p.Latent != nil {
		return p.Latent.qualities(r, p.Bins, seq, n, d)
	}
	q := make([]byte, n)
	if n == 0 {
		return q
	}
	hc := p.hpClasses(seq)
	ki := d.Class
	if ki < 0 || ki >= len(p.Classes) {
		if hc != nil {
			ki = pick(p.seqWeights(hc, seq[:n]), r.Float64())
		} else {
			ki = p.class(r.Float64())
		}
	}
	k := &p.Classes[ki]
	mult := k.Mult
	if hc != nil {
		mult = hc.Mult[ki]
	}
	var chf []float64 // the channel factors, 4·b + base
	if seq != nil && k.Channel != nil {
		z := d.Channel
		if !d.HasChannel {
			z[0], z[1] = detmath.NormFloat64(r), detmath.NormFloat64(r)
		}
		w, gc := p.channelWeights(k, seq, n)
		chf = k.Channel.channelFactors(w, gc, z, p.ChannelScale)
	}
	nb := len(p.Bins)
	nl := nb - 2
	stick := p.Stick
	if chf != nil && p.ChannelStick != nil {
		stick = p.ChannelStick
	}
	var m, t, fc, ua [MaxBins]float64
	var hs []int // the cycles' homopolymer slots
	hi := -1     // the read's index of homopolymer strengths
	var lv *[MaxBins]float64
	if seq != nil && p.Homopolymer != nil {
		if l, ok := p.Homopolymer.levels(n, nl); ok {
			lv = &l
		}
		hs = p.Homopolymer.slots(seq[:n])
		hi = p.Homopolymer.strengthIndex(r, hs)
		if p.Homopolymer.Stick != nil {
			stick = p.Homopolymer.Stick
		}
	}
	j := 0
	prev := 0 // the index in Bins of the previous cycle's value
	h := len(p.Head)
	for c := range q {
		if c < h {
			// a head cycle: its measured distribution alone (one value
			// from r, as every cycle)
			prev = p.headPick(c, float64(r.Float64()))
			q[c] = p.Bins[prev]
			continue
		}
		p.means(m[:nl], c, n, &j)
		f := ones[:nl]
		if seq != nil && k.Context != nil {
			f = k.Context.at(contextAt(seq, c))
		}
		if chf != nil {
			if i := baseIndex[seq[c]]; i >= 0 {
				for b := range nl {
					fc[b] = float64(f[b] * chf[4*b+int(i)])
				}
				f = fc[:nl]
			}
		}
		var add []float64
		if hs != nil {
			p.Homopolymer.lower(m[:nl], c, lv)
			if hs[c] >= 0 {
				add = p.Homopolymer.add(hs[c])
				if hi >= 0 {
					hu := p.Homopolymer.strength(hi, hs[c])
					for b, v := range add {
						ua[b] = float64(v * hu)
					}
					add = ua[:nl]
				}
			}
		}
		p.target(t[:nb], mult, m[:nl], f, add)
		// r.Float64 is inlined as an exact product by 2^-53; the conversion
		// keeps it from being fused into u - rho below (internal/fmacheck).
		u := float64(r.Float64())
		if c == h {
			prev = pick(t[:nb], u)
			q[c] = p.Bins[prev]
			continue
		}
		// Keep a sticky previous lower bin with probability rho; otherwise
		// draw from nu(b) = t(b)(1 − rho_b) / (1 − Σ rho t), which leaves
		// the cycle's distribution at t.
		rho := 0.0
		if prev >= 1 && prev <= nl {
			rho = stick[prev-1]
		}
		if u < rho {
			q[c] = q[c-1]
			continue
		}
		u = (u - rho) / (1 - rho)
		z := 1.0
		for b := range nl {
			z -= float64(stick[b] * t[1+b])
		}
		for b := range nl {
			t[1+b] = float64(t[1+b] * ((1 - stick[b]) / z))
		}
		t[0] /= z
		t[nl+1] /= z
		prev = pick(t[:nb], u)
		q[c] = p.Bins[prev]
	}
	return q
}

// RateCurve is a substitution rate along the read: at 0-based cycle c,
// Late − (Late − Early)·exp(−c/Tau), at least 0. A negative Tau is a rate
// that grows ever faster along the read (convex); Late is then not a
// late-cycle rate but the asymptote towards early cycles.
type RateCurve struct {
	Early, Late, Tau float64
}

// At returns the rate at 0-based cycle c.
func (r RateCurve) At(c int) float64 {
	x := float64(c)
	return max(0, r.Late-float64((r.Late-r.Early)*detmath.Exp(-x/r.Tau)))
}

// ErrorParams is a substitution model for binned qualities (see the package
// documentation).
type ErrorParams struct {
	// Bins are the quality values of the model (QualityParams.Bins): a
	// base of quality Bins[0] or lower is a no-call.
	Bins []byte
	// Top is the rate of top-bin bases.
	Top float64
	// Lower[b] is the rate of lower bin b (Bins[1+b]) along the read.
	Lower []RateCurve
	// BaseFactor multiplies the rate of a base (A, C, G, T); it averages to
	// 1 over the human genome's base composition.
	BaseFactor [4]float64
	// Matrix[x][y] is P(read base y | true base x, substitution), bases in
	// the order A, C, G, T.
	Matrix [4][4]float64
}

// Rate returns the substitution rate of a base with quality q at 0-based
// cycle c, averaged over bases. Qualities other than the called bins get
// their Phred rate 10^(−q/10).
func (e ErrorParams) Rate(q byte, c int) float64 {
	n := len(e.Bins)
	if n > 0 && q == e.Bins[n-1] {
		return e.Top
	}
	for b := range e.Lower {
		if q == e.Bins[1+b] {
			return e.Lower[b].At(c)
		}
	}
	return ErrorProb(q)
}

// noCall returns the no-call quality of e (Q2 without bins).
func (e ErrorParams) noCall() byte {
	if len(e.Bins) == 0 {
		return QNoCall
	}
	return e.Bins[0]
}

// errorProb[q] is the Phred error probability 10^(−q/10).
var errorProb = func() (t [94]float64) {
	for q := range t {
		t[q] = detmath.Pow(10, -float64(q)/10)
	}
	return t
}()

// ErrorProb returns the Phred error probability 10^(−q/10) of q. The model
// does not use it for the binned qualities, whose measured rates differ
// (see SubstitutionRate).
func ErrorProb(q byte) float64 { return errorProb[min(int(q), len(errorProb)-1)] }

// SubstitutionRate returns the substitution rate that ApplyErrors (the
// linear quality model's errors) applies, on average over bases, to a base
// of quality q at 0-based cycle c. The binned model's rates are its
// profile's, Profile.Errors.Rate.
func SubstitutionRate(q byte, c int) float64 { return linearErrors.Rate(q, c) }

// baseIndex maps A, C, G, T to 0-3 and every other byte to -1.
var baseIndex = func() (t [256]int8) {
	for i := range t {
		t[i] = -1
	}
	t['A'], t['C'], t['G'], t['T'] = 0, 1, 2, 3
	return t
}()

const acgt = "ACGT"

// Apply applies substitution errors to seq in place and returns seq and
// qual: a base with the no-call quality (Bins[0]) or lower becomes N, and
// any other A/C/G/T base at index (cycle) i is replaced, with probability
// Rate(qual[i], i)·BaseFactor[base], by a base drawn from Matrix. Other
// bytes (N) are kept. Each non-no-call A/C/G/T base draws one value from r,
// a substitution one more.
func (e ErrorParams) Apply(r *rand.Rand, seq, qual []byte) ([]byte, []byte) {
	nc := e.noCall()
	for i, b := range seq {
		if qual[i] <= nc {
			seq[i] = 'N'
			continue
		}
		x := baseIndex[b]
		if x < 0 {
			continue
		}
		if r.Float64() >= e.Rate(qual[i], i)*e.BaseFactor[x] {
			continue
		}
		u, acc := r.Float64(), 0.0
		to := byte(0)
		for y, w := range e.Matrix[x] {
			if w == 0 {
				continue
			}
			to = acgt[y]
			acc += w
			if u < acc {
				break
			}
		}
		seq[i] = to
	}
	return seq, qual
}

// ApplyErrors applies the substitution model of the linear quality model
// (illumina.errors quality with quality_model linear) to seq in place,
// treating index i as sequencing cycle i (the engine passes reads in
// sequencing orientation). It is novaseq6000-drr276626's model
// (Profile.Errors.Apply), whatever the default profile, so linear output
// does not change with it; the binned model applies its profile's.
func ApplyErrors(r *rand.Rand, seq, qual []byte) ([]byte, []byte) {
	return linearErrors.Apply(r, seq, qual)
}

// maxRedraws bounds the redraws of an out-of-range insert size.
const maxRedraws = 64

// InsertSampler draws paired-end insert (fragment) sizes.
type InsertSampler struct {
	spec      types.InsertSizeSpec
	mu, sigma float64 // lognormal parameters
}

// NewInsertSampler returns the sampler for spec (defaults applied: normal,
// mean 350, SD 50).
func NewInsertSampler(spec types.InsertSizeSpec) (*InsertSampler, error) {
	full := types.IlluminaSpec{InsertSize: spec}.WithDefaults()
	if err := full.Validate(); err != nil {
		return nil, err
	}
	s := &InsertSampler{spec: full.InsertSize}
	if s.spec.Dist == types.InsertSizeLognormal {
		m, sd := s.spec.Mean, s.spec.SD
		s.sigma = math.Sqrt(detmath.Log(1 + sd*sd/(m*m)))
		s.mu = detmath.Log(m) - float64(s.sigma*s.sigma/2)
	}
	return s, nil
}

// Spec returns the sampler's distribution with defaults applied.
func (s *InsertSampler) Spec() types.InsertSizeSpec { return s.spec }

// Sample returns an insert size of at least max(Min, readLen) and at most Max
// (when set). Out-of-range draws are redrawn; after maxRedraws draws the
// nearest bound of the mean is returned.
func (s *InsertSampler) Sample(r *rand.Rand, readLen int) int {
	lo := max(s.spec.Min, readLen, 1)
	hi := math.MaxInt32
	if s.spec.Max > 0 {
		hi = max(s.spec.Max, lo)
	}
	for range maxRedraws {
		var v float64
		if s.spec.Dist == types.InsertSizeLognormal {
			v = detmath.Exp(s.mu + float64(s.sigma*detmath.NormFloat64(r)))
		} else {
			v = s.spec.Mean + float64(s.spec.SD*detmath.NormFloat64(r))
		}
		if n := math.Round(v); n >= float64(lo) && n <= float64(hi) {
			return int(n)
		}
	}
	return min(max(int(math.Round(s.spec.Mean)), lo), hi)
}

// String describes the sampler, e.g. "normal(350, 50)".
func (s *InsertSampler) String() string {
	return fmt.Sprintf("%s(%g, %g)", s.spec.Dist, s.spec.Mean, s.spec.SD)
}
