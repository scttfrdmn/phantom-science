package illumina

import (
	"fmt"
	"math"
	"math/rand/v2"
	"slices"
	"sync"

	"github.com/scttfrdmn/phantom-science/internal/detmath"
)

// HomopolymerEffect is the loss of quality around a run of A or T (#36).
// After a run of A or T of 8 or more, the real reads' low calls
// rise and stay high to the read's end: in the six NovaSeq 6000 runs
// measured (scripts/acceptance/illumina_homopolymer.sh), 11 to 20 cycles
// after a run of 12 or 13 bases P(Q11) is 0.066–0.089 higher than at the
// same cycles of reads without such a run (read 1), and after one of 20 or
// more 0.40–0.42 higher. The increase is nearly the same in every run,
// though the runs' own rates differ 4.5 times, so it is added to a cycle's
// probabilities, not multiplied: the cluster's strands fall out of phase on
// the run, whatever the cluster's quality. The cycles just before a run
// (strands ahead of the others reach it early) and inside it rise less.
//
// A cycle is governed by the longest run that ended before it (the latest
// of equal ones) and is at offset 1 + (cycle − the run's end) from it;
// otherwise, inside a run, offset 0 of that run; otherwise before the
// read's first run, at offset cycle − its start (−1: the cycle before it).
// Runs are those of the read's true bases (in sequencing orientation) of
// Lengths[0] or more.
type HomopolymerEffect struct {
	// Lengths are the lower edges of the run-length bins.
	Lengths []int
	// Offsets are the lower edges of the offset bins; a cycle before
	// Offsets[0] (further before the first run) has no effect, and the
	// last bin runs to the read's end.
	Offsets []int
	// Add[l][o][b] is the probability added to lower bin b at a cycle in
	// offset bin o of a run in length bin l.
	Add [][][]float64
	// Rate[i] is the number of runs of length Lengths[0] + i (the last: or
	// more) per read position in the run's reads. With it the effect's
	// expected addition at each cycle is taken from the cycle's mean
	// fractions, so that reads of human composition keep the profile's
	// per-cycle fractions (expected).
	Rate []float64
	// Strength[l] holds equally likely strengths of the effect of length
	// bin l in a read, in increasing order (mean 1), all bins as many: a
	// read with a run draws one index i, and the additions of a run in
	// bin l are multiplied by Strength[l][i] (so a read that loses much
	// after one run loses much after any). Real reads differ a lot in how
	// much they lose: in the 30 cycles from 10 after a run of 16 or more,
	// the low calls of reads with none before the run vary 6 to 7 times as
	// much as one addition for all would give, spread almost evenly from 0
	// to 28; after shorter runs, relative to the mean, they vary more.
	// Nil: every read 1.
	Strength [][]float64
	// Stick, when set, is the stickiness of the lower bins of a read with
	// the effect, in place of QualityParams.ChannelStick and Stick: the
	// effect changes how often a lower bin repeats at the next cycle.
	Stick []float64
	// Weight and Mult, when set, are the read classes of a read with the
	// effect, one per QualityParams.Classes and in its order: the weights
	// and the multipliers of each lower bin of classes fitted to the run's
	// reads without a run of A or T of Lengths[0] or more. The profile's
	// classes were fitted to all the run's reads, whose spread includes the
	// loss of the reads with runs, which the effect adds again. The mates'
	// joint class weights for them are PairParams.HomopolymerJoint.
	Weight []float64
	Mult   [][]float64
	// RunWeight, when set (with Weight), are the class weights of a read
	// with a run of A or T of Lengths[0] or more anywhere in it, with the
	// same multipliers; Weight are those of a read without one. Real reads
	// with a run are poorer as a whole, not only near it: in the cycles
	// more than 20 before a read's run, P(10 or more lower-bin calls in 40
	// cycles) is 0.027 in DRR276626 read 2 against 0.014 in reads without a
	// run of the same GC (more where poor reads lengthen runs). The fit
	// takes the classes' likelihoods of those cycles. The cycles' base
	// fractions are scaled so that reads of human composition (the share
	// with a run from Rate) keep the per-cycle fractions.
	RunWeight []float64

	once sync.Once
	exp  [][]float64 // the expected addition by cycle (up to expCycles) and lower bin
}

// expCycles is the number of cycles of HomopolymerEffect's expected
// addition (later cycles take the last).
const expCycles = 1024

// lengthBin returns the bin of run length L (L >= Lengths[0]).
func (h *HomopolymerEffect) lengthBin(L int) int {
	i := 0
	for i+1 < len(h.Lengths) && L >= h.Lengths[i+1] {
		i++
	}
	return i
}

// offsetBin returns the bin of offset o, or -1 before Offsets[0].
func (h *HomopolymerEffect) offsetBin(o int) int {
	if o < h.Offsets[0] {
		return -1
	}
	i := 0
	for i+1 < len(h.Offsets) && o >= h.Offsets[i+1] {
		i++
	}
	return i
}

// validate checks h for a model of nl lower bins and nk read classes.
func (h *HomopolymerEffect) validate(nl, nk int) error {
	if len(h.Lengths) == 0 || h.Lengths[0] < 2 || len(h.Offsets) == 0 {
		return fmt.Errorf("homopolymer effect: lengths %v, offsets %v", h.Lengths, h.Offsets)
	}
	for i := 1; i < len(h.Lengths); i++ {
		if h.Lengths[i] <= h.Lengths[i-1] {
			return fmt.Errorf("homopolymer effect: lengths %v not increasing", h.Lengths)
		}
	}
	for i := 1; i < len(h.Offsets); i++ {
		if h.Offsets[i] <= h.Offsets[i-1] {
			return fmt.Errorf("homopolymer effect: offsets %v not increasing", h.Offsets)
		}
	}
	if len(h.Add) != len(h.Lengths) {
		return fmt.Errorf("homopolymer effect: %d length bins of additions for %d lengths", len(h.Add), len(h.Lengths))
	}
	for l, row := range h.Add {
		if len(row) != len(h.Offsets) {
			return fmt.Errorf("homopolymer effect: length bin %d has %d offset bins, want %d", l, len(row), len(h.Offsets))
		}
		for o, v := range row {
			if len(v) != nl {
				return fmt.Errorf("homopolymer effect: %d additions for %d lower bins", len(v), nl)
			}
			s := 0.0
			for _, x := range v {
				if !(x >= 0) || math.IsInf(x, 0) {
					return fmt.Errorf("homopolymer effect: addition %v at length bin %d, offset bin %d", x, l, o)
				}
				s += x
			}
			if s > maxLow {
				return fmt.Errorf("homopolymer effect: additions %v sum to more than %v", v, maxLow)
			}
		}
	}
	if len(h.Rate) == 0 {
		return fmt.Errorf("homopolymer effect: no run rates")
	}
	for _, v := range h.Rate {
		if !(v >= 0) || math.IsInf(v, 0) {
			return fmt.Errorf("homopolymer effect: run rate %v", v)
		}
	}
	if h.Strength != nil {
		if len(h.Strength) != len(h.Lengths) || len(h.Strength[0]) == 0 {
			return fmt.Errorf("homopolymer effect: strengths of %d length bins for %d lengths", len(h.Strength), len(h.Lengths))
		}
		for l, row := range h.Strength {
			if len(row) != len(h.Strength[0]) {
				return fmt.Errorf("homopolymer effect: %d strengths of length bin %d, %d of bin 0", len(row), l, len(h.Strength[0]))
			}
			s := 0.0
			for i, v := range row {
				if !(v >= 0) || math.IsInf(v, 0) || i > 0 && v < row[i-1] {
					return fmt.Errorf("homopolymer effect: strengths %v of length bin %d not increasing and at least 0", row, l)
				}
				s += v
			}
			if mean := s / float64(len(row)); math.Abs(mean-1) > 1e-6 {
				return fmt.Errorf("homopolymer effect: strengths of length bin %d average %v, not 1", l, mean)
			}
		}
	}
	if h.Weight != nil || h.Mult != nil {
		if len(h.Weight) != nk || len(h.Mult) != nk {
			return fmt.Errorf("homopolymer effect: %d class weights and %d multipliers for %d classes", len(h.Weight), len(h.Mult), nk)
		}
		s := 0.0
		for k, w := range h.Weight {
			if !(w >= 0) || len(h.Mult[k]) != nl {
				return fmt.Errorf("homopolymer effect: class %d weight %v, %d multipliers", k, w, len(h.Mult[k]))
			}
			for _, v := range h.Mult[k] {
				if !(v >= 0) || math.IsInf(v, 0) {
					return fmt.Errorf("homopolymer effect: class %d multiplier %v", k, v)
				}
			}
			s += w
		}
		if math.Abs(s-1) > 1e-4 {
			return fmt.Errorf("homopolymer effect: class weights sum to %v", s)
		}
	}
	if h.RunWeight != nil {
		if h.Weight == nil || len(h.RunWeight) != nk {
			return fmt.Errorf("homopolymer effect: %d run class weights for %d classes (with %d class weights)", len(h.RunWeight), nk, len(h.Weight))
		}
		s := 0.0
		for k, w := range h.RunWeight {
			if !(w >= 0) {
				return fmt.Errorf("homopolymer effect: run class %d weight %v", k, w)
			}
			s += w
		}
		if math.Abs(s-1) > 1e-4 {
			return fmt.Errorf("homopolymer effect: run class weights sum to %v", s)
		}
	}
	if h.Stick != nil {
		if len(h.Stick) != nl {
			return fmt.Errorf("homopolymer effect: %d stickiness values for %d lower bins", len(h.Stick), nl)
		}
		for _, v := range h.Stick {
			if !(v >= 0 && v < 1) {
				return fmt.Errorf("homopolymer effect: stickiness %v outside [0, 1)", v)
			}
		}
	}
	return nil
}

// strengthIndex draws a read's index into Strength from r, for a read
// whose slots ss have one with the effect; -1, drawing nothing, for a read
// without one or an effect without strengths.
func (h *HomopolymerEffect) strengthIndex(r *rand.Rand, ss []int) int {
	if h.Strength == nil || slices.Max(ss) < 0 {
		return -1
	}
	k := len(h.Strength[0])
	return min(int(float64(r.Float64())*float64(k)), k-1)
}

// strength returns the strength of index i (strengthIndex) at slot s: 1
// for i < 0.
func (h *HomopolymerEffect) strength(i, s int) float64 {
	if i < 0 {
		return 1
	}
	return h.Strength[s/len(h.Offsets)][i]
}

// HasRun reports whether seq has a run of A or T of Lengths[0] or more.
func (h *HomopolymerEffect) HasRun(seq []byte) bool {
	for i := 0; i < len(seq); {
		j := i + 1
		for j < len(seq) && seq[j]|0x20 == seq[i]|0x20 {
			j++
		}
		if atRun(seq[i]) && j-i >= h.Lengths[0] {
			return true
		}
		i = j
	}
	return false
}

// weights returns the class weights of a read with bases seq (Weight or,
// with a run, RunWeight).
func (h *HomopolymerEffect) weights(seq []byte) []float64 {
	if h.RunWeight != nil && h.HasRun(seq) {
		return h.RunWeight
	}
	return h.Weight
}

// levels returns, per lower bin, the mean class level of reads of n cycles
// of human composition, (1 − P)·Σ Weight·Mult + P·Σ RunWeight·Mult with P
// the share of them with a run (each position starting one at the summed
// Rate); ok is false without RunWeight (the level is then 1).
func (h *HomopolymerEffect) levels(n, nl int) (s [MaxBins]float64, ok bool) {
	if h.RunWeight == nil {
		return s, false
	}
	tot := 0.0
	for _, v := range h.Rate {
		tot += v
	}
	pr := 1 - detmath.Pow(1-tot, float64(n))
	for b := range nl {
		var lf, lr float64
		for k, w := range h.Weight {
			lf += float64(w * h.Mult[k][b])
			lr += float64(h.RunWeight[k] * h.Mult[k][b])
		}
		s[b] = float64((1-pr)*lf) + float64(pr*lr)
	}
	return s, true
}

// atRun reports whether b is A or T (either case).
func atRun(b byte) bool { return b == 'A' || b == 'T' || b == 'a' || b == 't' }

// slots returns, for each cycle of seq, the index l·len(Offsets) + o of its
// length and offset bins, or -1 for a cycle without the effect.
func (h *HomopolymerEffect) slots(seq []byte) []int {
	type run struct{ start, end int }
	var runs []run
	for i := 0; i < len(seq); {
		j := i + 1
		for j < len(seq) && seq[j]|0x20 == seq[i]|0x20 {
			j++
		}
		if atRun(seq[i]) && j-i >= h.Lengths[0] {
			runs = append(runs, run{i, j})
		}
		i = j
	}
	out := make([]int, len(seq))
	no := len(h.Offsets)
	for c := range out {
		out[c] = -1
		if len(runs) == 0 {
			continue
		}
		gov, in := -1, -1
		for i, r := range runs {
			if r.end <= c && (gov < 0 || r.end-r.start >= runs[gov].end-runs[gov].start) {
				gov = i
			}
			if r.start <= c && c < r.end {
				in = i
			}
		}
		var r run
		var o int
		switch {
		case gov >= 0:
			r, o = runs[gov], c-runs[gov].end+1
		case in >= 0:
			r, o = runs[in], 0
		default:
			r, o = runs[0], c-runs[0].start
		}
		if ob := h.offsetBin(o); ob >= 0 {
			out[c] = h.lengthBin(r.end-r.start)*no + ob
		}
	}
	return out
}

// lower takes the expected addition at 0-based cycle c from the mean
// fractions m of the lower bins (at least 0) and divides them by the class
// levels lv when set (levels).
func (h *HomopolymerEffect) lower(m []float64, c int, lv *[MaxBins]float64) {
	e := h.expected(c)
	for b := range m {
		m[b] = max(0, m[b]-e[b])
		if lv != nil {
			m[b] = float64(m[b] / lv[b])
		}
	}
}

// add returns the probabilities added at slot s (from slots).
func (h *HomopolymerEffect) add(s int) []float64 {
	no := len(h.Offsets)
	return h.Add[s/no][s%no]
}

// expected returns the effect's expected addition to each lower bin at
// 0-based cycle c over reads with the run rates Rate: each run length L
// starts at each position at rate Rate, so a cycle x is at each offset o
// before a run once, inside one min(L, x + 1) times, and at each offset o
// from 1 to x + 1 − L after one once (runs placed independently, the read
// long enough for the offsets before them).
func (h *HomopolymerEffect) expected(c int) []float64 {
	h.once.Do(func() {
		nl := len(h.Add[0][0])
		nlen := len(h.Lengths)
		// before[l] and in[l]: the summed additions of the offsets before a
		// run and inside it; after[l][o]: those of offsets 1 to o after it.
		before := make([][]float64, nlen)
		inside := make([][]float64, nlen)
		after := make([][][]float64, nlen)
		for l, row := range h.Add {
			before[l], inside[l] = make([]float64, nl), make([]float64, nl)
			for o := h.Offsets[0]; o < 0; o++ {
				for b := range nl {
					before[l][b] += row[h.offsetBin(o)][b]
				}
			}
			if ob := h.offsetBin(0); ob >= 0 {
				copy(inside[l], row[ob])
			}
			after[l] = make([][]float64, expCycles+1)
			after[l][0] = make([]float64, nl)
			for o := 1; o <= expCycles; o++ {
				v := slices.Clone(after[l][o-1])
				if ob := h.offsetBin(o); ob >= 0 {
					for b := range nl {
						v[b] += row[ob][b]
					}
				}
				after[l][o] = v
			}
		}
		h.exp = make([][]float64, expCycles)
		for x := range h.exp {
			e := make([]float64, nl)
			for i, rate := range h.Rate {
				L := h.Lengths[0] + i
				l := h.lengthBin(L)
				a := after[l][max(0, x+1-L)]
				w := float64(min(L, x+1))
				for b := range nl {
					e[b] += float64(rate * (before[l][b] + float64(w*inside[l][b]) + a[b]))
				}
			}
			h.exp[x] = e
		}
	})
	return h.exp[min(c, expCycles-1)]
}
