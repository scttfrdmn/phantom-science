package illumina

// Library GC bias (#36).
//
// Library preparation does not keep every fragment of the genome equally:
// PCR amplifies fragments of some GC content better than others. The bias
// is measured on aligned read pairs (scripts/acceptance/illumina_gcbias.sh;
// illumina_stats.py gc): the GC content of each proper pair's fragment, the
// reference bases between its two outer ends, against the same measurement
// of reads generated without the bias from the same reference with the
// run's insert sizes, aligned and filtered the same way, so that
// mappability and the filter cancel. Their ratio, by GC rounded to a whole
// percent and smoothed (fit_gc.py), is the relative frequency of a
// fragment of that GC in the library.
//
// GCBias.Keep is that ratio scaled to a largest value of 1: the
// probability that a fragment drawn uniformly from the reference is kept.
// A fragment that is not kept is replaced by another of the same length,
// so the insert sizes stay those of the run, which were measured on the
// same biased fragments. Reads then cover the reference by GC as the run's
// reads do. Only paired-end fragments sampled from a reference are
// biased: a single-end read's fragment is not modelled, and generated
// bases (no reference) have no genome to be biased against.

import (
	"bytes"
	"fmt"
	"math/rand/v2"
)

// GCPercents is the number of GC values of GCBias.Keep: 0 to 100 percent.
const GCPercents = 101

// MaxGCAttempts bounds the fragments drawn for one kept fragment; Validate
// keeps the expected number below 1/MinGCKeep.
const MaxGCAttempts = 10000

// MinGCKeep is the smallest keep probability Validate accepts.
const MinGCKeep = 0.01

// GCBias is a library's fragment GC bias: Keep[k] is the probability that
// a fragment of k percent GC is kept. The zero value keeps every fragment.
type GCBias struct {
	Keep []float64
}

// Enabled reports whether b biases fragments.
func (b *GCBias) Enabled() bool { return len(b.Keep) > 0 }

// Validate reports whether b is empty or has a probability in
// [MinGCKeep, 1] for each of the GCPercents values, the largest 1.
func (b *GCBias) Validate() error {
	if !b.Enabled() {
		return nil
	}
	if len(b.Keep) != GCPercents {
		return fmt.Errorf("GC bias has %d values, not %d (0-100 %% GC)", len(b.Keep), GCPercents)
	}
	top := 0.0
	for k, p := range b.Keep {
		if !(p >= MinGCKeep && p <= 1) {
			return fmt.Errorf("GC bias at %d %% GC is %g, not in [%g, 1]", k, p, MinGCKeep)
		}
		top = max(top, p)
	}
	if top != 1 {
		return fmt.Errorf("GC bias peaks at %g, not 1", top)
	}
	return nil
}

// GCPercent returns the share of G and C among the A, C, G and T bases of
// seq in whole percent, rounded half up, and false when seq has none.
func GCPercent(seq []byte) (int, bool) {
	gc := bytes.Count(seq, []byte{'G'}) + bytes.Count(seq, []byte{'C'})
	at := bytes.Count(seq, []byte{'A'}) + bytes.Count(seq, []byte{'T'})
	if gc+at < len(seq) { // lower case or other codes: rare, count them too
		gc += bytes.Count(seq, []byte{'g'}) + bytes.Count(seq, []byte{'c'})
		at += bytes.Count(seq, []byte{'a'}) + bytes.Count(seq, []byte{'t'})
	}
	acgt := gc + at
	if acgt == 0 {
		return 0, false
	}
	return (200*gc + acgt) / (2 * acgt), true
}

// Kept draws whether the fragment seq is kept: one r.Float64(), against
// Keep at its GC. A fragment without A/C/G/T bases is kept.
func (b *GCBias) Kept(r *rand.Rand, seq []byte) bool {
	k, ok := GCPercent(seq)
	u := r.Float64()
	return !ok || u < b.Keep[k]
}
