package illumina

// The latent quality model (#39, #43).
//
// The binned model above is NovaSeq 6000's: a few lower bins whose shares a
// read class multiplies. HiSeq X Ten writes eight values and HiSeq 2000
// unbinned qualities (38 values, Q2 and Q5-Q41), and reads of those runs
// differ in ways read classes do not reproduce: in HGDP's HiSeq X runs
// 40-82 % of a poor read 2's calls are below the top value, and the
// quality wanders along a read, in runs, rather than switching at random
// between levels (#39). A LatentQuality instead gives
// each read a latent quality at each cycle, z(c), and writes the value
// whose interval of the cycle's thresholds holds it:
//
//	z(c) = a·U(g) + b·h·c/100 + x(c) + e(c) + δ(context(c)) + γ(GC)
//
//   - g and h are the read's standard normal level and slope: U is the
//     level's quantile function (Level, on a grid of g), a its scale, b the
//     slope's per 100 cycles; g and h are correlated within a read
//     (SlopeCorr) and between the mates of a pair (PairParams.Latent);
//   - x is an AR(1) process along the read (AR, of variance ARVar) and e
//     white noise (variance Noise);
//   - δ shifts z by the cycle's 4-base context (two bases before, the base,
//     one after; Context, indexed as contextAt), and γ the whole read by
//     its GC (GCShift: GC-rich and GC-poor reads are poorer, as #36
//     measured on NovaSeq 6000).
//
// Measured on the normal scores of real reads (each value replaced by the
// standard normal quantile of the middle of its share at the cycle), this
// is what the runs show: in the Illumina Platinum HiSeq 2000 run ERR194147
// (read 1) the scores of cycles 1 to 40 apart correlate 0.76 to 0.47; a
// read's mean score varies with SD 0.64, skewed to poor reads, its slope
// with SD 0.85 per 100 cycles; after both, the residual correlates 0.45,
// 0.27 and 0.17 at lags 1 to 3 (an AR(1) and white noise); and the mates'
// mean scores correlate 0.73. HGDP's HiSeq X runs have the same structure
// with a more skewed level (82 % of read 1's calls are Q42), a weaker
// slope (SD 0.33) and a weaker AR (ERR1289419: lags 0.60 to 0.37,
// residual 0.33, 0.16 and 0.08).
//
// Each cycle draws one uniform u, which decides, in this order, between a
// no-call (Bins[0], with the cycle's rate NoCall: real no-calls are
// isolated, not the poorest calls of poor reads), the previous cycle's
// value again (Copy, by that value: real qualities can repeat a value more
// often than a continuous z makes them) and z cut at the cycle's
// thresholds (Thresholds, over Bins[1:]). A value is copied only to a
// cycle that writes it (its interval of z is not empty) and writes the
// same top value as the cycle before: HiSeq 2000 runs write at most Q34 in
// cycles 1 to 3, Q37 to cycle 8 and Q39 to cycle 13, and a read at the cap
// moves up with it (Q37 is 76 % of cycle 8's calls and 3 % of cycle 9's),
// so nothing is copied to cycles 4, 9 and 14. The thresholds are fitted with
// the rest, cycle by cycle, among the reads that take z, so that each
// cycle's distribution over the values is the run's
// (scripts/acceptance/calibrate/illumina/fit_latent.py).
//
// Two read-level effects complete it. The poorest reads never write the
// top value (TopCap: the reads of the lowest levels; 17 % of HiSeq 2000
// reads 1 never reach Q41), and a failed read ends in no-calls (TailRate,
// TailStart; up to 0.9 % of HiSeq 2000 reads 2), the mates of a pair
// failing together (LatentPair.Tails).

import (
	"fmt"
	"math"
	"math/rand/v2"
	"slices"

	"github.com/scttfrdmn/phantom-science/internal/detmath"
)

// The grid of LatentQuality.Level: Level[i] is U(LatentGridMin +
// i·LatentGridStep).
const (
	LatentGridMin  = -4.0
	LatentGridStep = 0.25
)

// latentContexts is the number of extended contexts (contextAt).
const latentContexts = 625

// LatentGCBins is the number of GC bins of LatentQuality.GCShift: a read
// whose bases have gc G or C among acgt A, C, G or T is in bin
// ⌊LatentGCBins·gc/acgt⌋, the last bin also taking GC 1.
const LatentGCBins = 20

// inf is +∞, for the thresholds of values a cycle never writes.
var inf = math.Inf(1)

// LatentQuality is the latent quality model of one mate (see above).
type LatentQuality struct {
	// Level is the read level's quantile function U at the grid
	// LatentGridMin + i·LatentGridStep, increasing, linear between the grid
	// points and extended linearly beyond them; LevelScale (a) scales it.
	Level      []float64
	LevelScale float64
	// Slope (b) scales the read's slope h: b·h·c/100 at 0-based cycle c.
	Slope float64
	// SlopeCorr is the correlation of a read's g and h when they are not
	// drawn with its mate's (single-end reads).
	SlopeCorr float64
	// AR is the AR(1) coefficient of x along the read and ARVar its
	// variance; Noise is the variance of the white noise e.
	AR, ARVar, Noise float64
	// Context, when set, holds the shift δ of z by the cycle's extended
	// context (contextAt, 625 entries: the 4-base contexts and those with
	// unknown bases); nil for none.
	Context []float64
	// GCShift, when set, holds the shift γ of z by the read's GC bin
	// (LatentGCBins entries, see latentGCBin); nil for none. A read
	// without A, C, G or T is not shifted.
	GCShift []float64
	// NoCall[c] is the no-call rate of 0-based cycle c; cycles past the
	// last take the last.
	NoCall []float64
	// Copy[v] is the probability that a cycle repeats the previous cycle's
	// value Bins[v] (Copy[0], after a no-call, is 0).
	Copy []float64
	// Thresholds[c] are the cut points of z at 0-based cycle c over the
	// values Bins[1:], nondecreasing: z below Thresholds[c][0] gives
	// Bins[1], z at or above Thresholds[c][j-1] and below Thresholds[c][j]
	// gives Bins[1+j]. ±inf for a value the cycle never writes. Cycles past
	// the last take the last.
	Thresholds [][]float64
	// TailRate is the probability that the read fails: from a cycle on to
	// its end it has only no-calls (the Platinum HiSeq 2000 run ERR194159
	// has such a tail in 0.4 % of reads 1 and 0.9 % of reads 2, most of
	// them no-calls throughout; HiSeq X ERR1289419 3 of 200,000 pairs).
	// TailStart[c] is the
	// probability that a tail starts at or before 0-based cycle c,
	// nondecreasing to 1 at its last entry. Both are empty for none.
	TailRate  float64
	TailStart []float64
	// TopCap is the share of reads, those of the lowest levels (g below
	// Φ⁻¹(TopCap)), that never write the top value Bins[n-1]: where z
	// gives it they have the highest value below it that the cycle writes.
	// 0 for none. A poor HiSeq 2000 read never reaches Q41 (18 % of
	// ERR194147's reads 1, 97 % of the tenth with the poorest first 13
	// cycles), where the latent process alone takes it there now and then.
	TopCap float64
}

// validate reports whether l is a valid model for the values bins.
func (l *LatentQuality) validate(bins []byte) error {
	n := len(bins)
	if len(l.Level) < 2 {
		return fmt.Errorf("latent: %d level grid values, want 2 or more", len(l.Level))
	}
	for i := 1; i < len(l.Level); i++ {
		if !(l.Level[i] >= l.Level[i-1]) {
			return fmt.Errorf("latent: level not increasing at grid point %d", i)
		}
	}
	for _, v := range []float64{l.LevelScale, l.Slope, l.ARVar, l.Noise} {
		if !(v >= 0) || math.IsInf(v, 1) {
			return fmt.Errorf("latent: scales and variances %v, %v, %v, %v", l.LevelScale, l.Slope, l.ARVar, l.Noise)
		}
	}
	if !(l.AR >= 0 && l.AR < 1) || !(l.SlopeCorr >= -1 && l.SlopeCorr <= 1) {
		return fmt.Errorf("latent: AR coefficient %v, slope correlation %v", l.AR, l.SlopeCorr)
	}
	if l.Context != nil && len(l.Context) != latentContexts {
		return fmt.Errorf("latent: %d context shifts, want %d", len(l.Context), latentContexts)
	}
	if l.GCShift != nil && len(l.GCShift) != LatentGCBins {
		return fmt.Errorf("latent: %d GC shifts, want %d", len(l.GCShift), LatentGCBins)
	}
	for _, v := range append(slices.Clip(l.Context), l.GCShift...) {
		if math.IsNaN(v) || math.IsInf(v, 0) {
			return fmt.Errorf("latent: context or GC shift %v", v)
		}
	}
	if len(l.NoCall) == 0 || len(l.Thresholds) == 0 {
		return fmt.Errorf("latent: %d no-call rates and %d cycles of thresholds", len(l.NoCall), len(l.Thresholds))
	}
	for _, v := range l.NoCall {
		if !(v >= 0 && v < 1) {
			return fmt.Errorf("latent: no-call rate %v", v)
		}
	}
	if len(l.Copy) != n {
		return fmt.Errorf("latent: %d copy probabilities for %d values", len(l.Copy), n)
	}
	if l.Copy[0] != 0 {
		return fmt.Errorf("latent: no-calls are copied (%v)", l.Copy[0])
	}
	for v := range n {
		if !(l.Copy[v] >= 0 && l.Copy[v] < 1) {
			return fmt.Errorf("latent: copy probability %v of Q%d", l.Copy[v], bins[v])
		}
	}
	if !(l.TopCap >= 0 && l.TopCap < 1) {
		return fmt.Errorf("latent: top cap %v", l.TopCap)
	}
	if !(l.TailRate >= 0 && l.TailRate < 1) || (l.TailRate > 0) != (len(l.TailStart) > 0) {
		return fmt.Errorf("latent: tail rate %v with %d tail starts", l.TailRate, len(l.TailStart))
	}
	for c, v := range l.TailStart {
		if !(v >= 0 && v <= 1) || c > 0 && v < l.TailStart[c-1] || c == len(l.TailStart)-1 && v != 1 {
			return fmt.Errorf("latent: tail starts %v not a distribution", l.TailStart)
		}
	}
	for c, t := range l.Thresholds {
		if len(t) != n-2 {
			return fmt.Errorf("latent: cycle %d: %d thresholds for %d values", c+1, len(t), n-1)
		}
		for j := range t {
			if math.IsNaN(t[j]) || j > 0 && t[j] < t[j-1] {
				return fmt.Errorf("latent: cycle %d: thresholds %v not nondecreasing", c+1, t)
			}
		}
	}
	return nil
}

// level returns U(g): Level interpolated linearly on its grid, and
// extended linearly beyond it.
func (l *LatentQuality) level(g float64) float64 {
	n := len(l.Level)
	// the quotient by a power of two is a product (internal/fmacheck)
	x := float64((g - LatentGridMin) / LatentGridStep)
	i := int(math.Floor(x))
	i = min(max(i, 0), n-2)
	t := x - float64(i)
	return l.Level[i] + float64(t*(l.Level[i+1]-l.Level[i]))
}

// headCycles returns the number of leading cycles at which the top value
// is never written (its threshold +inf), as a binned model's Head.
func (l *LatentQuality) headCycles() int {
	h := 0
	for _, t := range l.Thresholds {
		if len(t) == 0 || !math.IsInf(t[len(t)-1], 1) {
			break
		}
		h++
	}
	return h
}

// latentGCBin returns the GC bin of the bases seq (either case):
// ⌊LatentGCBins·gc/acgt⌋ in integers, at most LatentGCBins − 1, or -1 for
// bases without A, C, G or T.
func latentGCBin(seq []byte) int {
	gc, acgt := 0, 0
	for _, b := range seq {
		switch b | 0x20 {
		case 'g', 'c':
			gc++
			acgt++
		case 'a', 't':
			acgt++
		}
	}
	if acgt == 0 {
		return -1
	}
	return min(LatentGCBins*gc/acgt, LatentGCBins-1)
}

// qualities draws n values of bins for the bases seq (nil: no context or
// GC shifts) with the read's level and slope of d (drawn from r when d does
// not hold them: two detmath.NormFloat64 values). With a TailRate the read
// fails below the tail uniform of d (drawn from r when d does not hold it),
// and a failed read draws its tail's start (one r.Float64()). Each cycle
// draws two detmath.NormFloat64 values (x and e) and one r.Float64().
func (l *LatentQuality) qualities(r *rand.Rand, bins []byte, seq []byte, n int, d ReadDraw) []byte {
	q := make([]byte, n)
	g, h := d.Latent[0], d.Latent[1]
	if !d.HasLatent {
		g = detmath.NormFloat64(r)
		h = float64(l.SlopeCorr*g) + float64(math.Sqrt(1-float64(l.SlopeCorr*l.SlopeCorr))*detmath.NormFloat64(r))
	}
	// g < Φ⁻¹(TopCap) as Φ(g) = Erfc(−g/√2)/2 < TopCap: detmath.Erfc gives
	// the same bits on every CPU, math.Erfinv does not (internal/fmacheck)
	capped := l.TopCap > 0 && float64(detmath.Erfc(-g/math.Sqrt2)/2) < l.TopCap
	tail := n
	if l.TailRate > 0 {
		u := d.Tail
		if !d.HasTail {
			u = r.Float64()
		}
		if u < l.TailRate {
			v := r.Float64()
			tail = 0
			for tail < len(l.TailStart)-1 && !(v < l.TailStart[tail]) {
				tail++
			}
		}
	}
	base := float64(l.LevelScale * l.level(g))
	if seq != nil && l.GCShift != nil {
		if b := latentGCBin(seq); b >= 0 {
			base += l.GCShift[b]
		}
	}
	slope := float64(l.Slope*h) / 100
	sx := math.Sqrt(l.ARVar)
	sa := math.Sqrt(float64(l.ARVar * (1 - float64(l.AR*l.AR))))
	se := math.Sqrt(l.Noise)
	var x float64
	prev := 0
	for c := range q {
		if c == 0 {
			x = float64(sx * detmath.NormFloat64(r))
		} else {
			x = float64(l.AR*x) + float64(sa*detmath.NormFloat64(r))
		}
		z := base + float64(slope*float64(c)) + x + float64(se*detmath.NormFloat64(r))
		if seq != nil && l.Context != nil {
			z += l.Context[contextAt(seq, c)]
		}
		// r.Float64 is inlined as an exact product by 2^-53; the conversion
		// keeps it from being fused into the subtractions below
		// (internal/fmacheck).
		u := float64(r.Float64())
		v := 0
		nc := l.NoCall[min(c, len(l.NoCall)-1)]
		if u >= nc {
			u = (u - nc) / (1 - nc)
			t := l.Thresholds[min(c, len(l.Thresholds)-1)]
			if c > 0 && u < l.Copy[prev] && writes(t, prev) && top(t) == top(l.Thresholds[min(c-1, len(l.Thresholds)-1)]) {
				v = prev
			} else {
				v = cut(t, z)
			}
			if capped && v == len(bins)-1 {
				for w := v - 1; w >= 1; w-- {
					if writes(t, w) {
						v = w
						break
					}
				}
			}
		}
		q[c] = bins[v]
		prev = v
	}
	for c := tail; c < n; c++ {
		q[c] = bins[0]
	}
	return q
}

// LatentPair couples the level and slope of the two reads of a pair
// (#39): (g1, h1, g2, h2) are standard normal with correlations C·Cᵀ, C
// the lower Cholesky factor Chol in row-major order (C00; C10, C11; C20,
// C21, C22; C30, C31, C32, C33).
type LatentPair struct {
	Chol [10]float64
	// Tails, when set, makes the mates' tails (LatentQuality.TailRate)
	// share one uniform, drawn after the levels and slopes: a mate fails
	// when it is below its rate, so the mate of the lower rate fails only
	// with the other, as in the runs (ERR194159: every pair with a failed
	// read 1 has a failed read 2).
	Tails bool
}

// draw draws (g1, h1, g2, h2) from r: four detmath.NormFloat64 values.
func (p *LatentPair) draw(r *rand.Rand) [4]float64 {
	var z, v [4]float64
	for i := range z {
		z[i] = detmath.NormFloat64(r)
	}
	k := 0
	for i := range v {
		for j := 0; j <= i; j++ {
			v[i] += float64(p.Chol[k] * z[j])
			k++
		}
	}
	return v
}

// validate reports whether the rows of C have unit length (correlations).
func (p *LatentPair) validate() error {
	k := 0
	for i := range 4 {
		s := 0.0
		for j := 0; j <= i; j++ {
			s += float64(p.Chol[k] * p.Chol[k])
			k++
		}
		if math.Abs(s-1) > 1e-6 || !(p.Chol[k-1] > 0) {
			return fmt.Errorf("latent pair: Cholesky row %d %v is not a correlation's", i, p.Chol)
		}
	}
	return nil
}

// writes reports whether cut can return v ≥ 1 at thresholds t: whether
// the interval [t[v-2], t[v-1]) of v (below t[0] for v = 1, from the last
// threshold for the last value) is not empty.
func writes(t []float64, v int) bool {
	lo, hi := math.Inf(-1), math.Inf(1)
	if v >= 2 {
		lo = t[v-2]
	}
	if v-1 < len(t) {
		hi = t[v-1]
	}
	return lo < hi
}

// top returns the highest value cut can return at thresholds t.
func top(t []float64) int {
	v := len(t) + 1
	for v > 1 && !writes(t, v) {
		v--
	}
	return v
}

// cut returns 1 + the number of thresholds t at or below z: the index in
// Bins of the value of z (t nondecreasing).
func cut(t []float64, z float64) int {
	lo, hi := 0, len(t)
	for lo < hi {
		m := int(uint(lo+hi) >> 1)
		if t[m] <= z {
			lo = m + 1
		} else {
			hi = m
		}
	}
	return 1 + lo
}
