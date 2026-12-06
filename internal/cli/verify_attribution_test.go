//go:build !release

package cli

import (
	"math"
	"math/rand/v2"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/fingerprinting"
)

func TestHalfBinomialTail(t *testing.T) {
	for _, c := range []struct {
		n, k int
		want float64
	}{
		{10, 0, 1}, {10, 11, 0}, {10, 10, 1.0 / 1024}, {10, 8, 56.0 / 1024}, {10, 5, 638.0 / 1024},
		{1, 1, 0.5}, {100, 100, math.Pow(2, -100)}, {2000, 2000, math.Exp(-2000 * math.Ln2)},
	} {
		if got := halfBinomialTail(c.n, c.k); math.Abs(got-c.want) > 1e-9*c.want+1e-300 {
			t.Errorf("halfBinomialTail(%d, %d) = %g, want %g", c.n, c.k, got, c.want)
		}
	}
	// Against the normal approximation where it holds: P(X >= 5150) of
	// 10,000 is z = (5149.5 - 5000) / 50 = 2.99, 0.001395.
	if got := halfBinomialTail(10000, 5150); math.Abs(got-0.001395)/0.001395 > 0.01 {
		t.Errorf("halfBinomialTail(10000, 5150) = %g, want about 0.001395", got)
	}
}

// fileMatch returns the matches of n suspect reads against a run that
// reproduces each exactly with probability p, and the read of each index in
// own exactly as well (the run that made them).
func fileMatch(r *rand.Rand, n int, p float64, own []bool) fingerprinting.FileMatch {
	f := fingerprinting.FileMatch{Checked: n, Outcomes: make([]fingerprinting.ReadOutcome, n)}
	for i := range n {
		if own != nil && own[i] || r.Float64() < p {
			f.Outcomes[i] = fingerprinting.OutcomeExact | fingerprinting.OutcomeWhole
			f.Exact++
		}
	}
	return f
}

// At depth, runs of a configuration over a small region reproduce many of
// each other's reads by chance (a scenario at 30x over 50 kb: 18 % exact
// in a decoy run; 300x: 76 %), so the count tests cannot attribute a file
// even to the run that made every read of it (#47). The paired test does,
// and does not attribute the file to an unrelated run: at every chance
// share, 200 unrelated runs pass none of the tests. Without per-read
// outcomes (files of other reads) the count tests alone decide.
func TestAttributed_HighDepth(t *testing.T) {
	r := rand.New(rand.NewPCG(47, 1))
	const n = 4000
	own := make([]bool, n)
	for i := range own {
		own[i] = true
	}
	for _, chance := range []float64{0.05, 0.18, 0.46, 0.76, 0.95} {
		file := fileMatch(r, n, 0, own)
		decoy := fileMatch(r, n, chance, nil)
		if !attributed(file, &decoy) {
			t.Errorf("chance share %.2f: a file every read of which the candidate reproduces is not attributed (decoy %d exact)", chance, decoy.Exact)
		}
		counts := file
		counts.Outcomes = nil
		if chance > 0.1 && attributed(counts, &decoy) {
			t.Errorf("chance share %.2f: attributed by the count tests alone", chance)
		}
		for i := range 200 {
			wrong, d := fileMatch(r, n, chance, nil), fileMatch(r, n, chance, nil)
			if attributed(wrong, &d) {
				t.Errorf("chance share %.2f: unrelated run %d attributed (%d exact, decoy %d)", chance, i, wrong.Exact, d.Exact)
			}
		}
	}
	// A small file without chance matches: the count tests (11 exact, a
	// decoy with none), which the paired test alone would not pass (2^-11).
	small := fileMatch(r, 11, 0, []bool{true, true, true, true, true, true, true, true, true, true, true})
	none := fileMatch(r, 11, 0, nil)
	if !attributed(small, &none) || pairedAttributed(small, none, fingerprinting.OutcomeExact) {
		t.Error("an 11-read file with no chance matches: want the count tests to attribute it, not the paired one")
	}
}
