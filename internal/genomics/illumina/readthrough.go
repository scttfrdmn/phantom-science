package illumina

// Adapter read-through (#36).
//
// A library holds some fragments shorter than the read length. Each mate
// of such a pair reads its F insert bases, then the adapter, the sample's
// index and the flow-cell primer, and then nothing: on two-colour
// instruments (NovaSeq) a cycle without signal is called G, so the read
// ends in a run of G. scripts/acceptance/illumina_readthrough.sh measures
// it on a run's read pairs (illumina_stats.py readthrough): a pair is short
// when both mates continue, after the same F bases, the way the run's
// read-through starts, and read 1's first F bases are read 2's last F
// reverse complemented. In the profile runs 0.17 % (DRR276626) to 2.1 %
// (ERR15600747, Agilent SureSelect QXT adapters) of pairs are short.
//
// ReadThrough holds the measured share of short pairs, their insert sizes
// and, for each mate, the read-through sequence (the consensus of the run's
// short pairs) with the joint distribution of each read-through cycle's
// quality and agreement with the consensus, measured at each offset after
// the insert. The calls of read-through cycles are drawn from it, not from
// the quality and error models: real read-through cycles are poorer than
// genomic ones (Q11 is 20-50 % of the adapter's calls in DRR276626) and
// their poly-G calls mostly Q37. A short pair's insert bases get the
// qualities and substitution errors of the mate's quality model as any
// other read's, but no indel errors.

import (
	"fmt"
	"math/rand/v2"
)

// MinThroughInsert is the shortest insert ReadThrough draws: adapter dimers
// (no insert) have no fragment to place and are not generated.
const MinThroughInsert = 1

// ReadThrough is a library's adapter read-through. The zero value has none.
type ReadThrough struct {
	// Short is the share of pairs whose insert is shorter than ReadLength,
	// the read length of the run it was measured on.
	Short      float64
	ReadLength int
	// Inserts[f] is the share of short pairs with an insert of f bases,
	// for f below ReadLength (Inserts[0], adapter dimers, is not drawn).
	Inserts []float64
	// Mates[m] is the read-through of mate m+1.
	Mates [2]ThroughMate
}

// ThroughMate is one mate's read-through.
type ThroughMate struct {
	// Bases is the sequence read after the insert: adapter, index,
	// flow-cell primer, then G. Past its end a mate reads G.
	Bases string
	// Calls[j] are the probabilities of the call at offset j after the
	// insert: Calls[j][2b] that it agrees with Bases[j] and has the quality
	// Bins[b], Calls[j][2b+1] that it differs with that quality; a call at
	// Bins[0], the no-call, is written N either way. Past the last row the
	// last row applies.
	Calls [][]float64
	// Noise are read classes of the read-through: a read draws class k
	// with probability Noise[k].Weight, and its calls differ from Bases
	// Noise[k].Scale times as often as Calls says, at the same qualities.
	// Real read-throughs are mostly clean, with a few noisy reads, so that
	// 91 % of ERR15600747's short reads with room for it end in 20 or more
	// G. The weighted scales average to 1. None: every read as Calls says.
	Noise []NoiseClass
}

// NoiseClass is one read class of a read-through (ThroughMate.Noise).
type NoiseClass struct {
	Weight, Scale float64
}

// Enabled reports whether t makes short pairs.
func (t *ReadThrough) Enabled() bool { return t.Short > 0 }

// Validate reports whether t is empty or consistent with the quality
// values bins: a share in (0, 1), insert weights summing to 1 over
// MinThroughInsert to ReadLength-1, and for each mate bases of A, C, G and T
// and call probabilities over 2·len(bins) values summing to 1.
func (t *ReadThrough) Validate(bins []byte) error {
	if !t.Enabled() {
		if t.Short != 0 || len(t.Inserts) > 0 {
			return fmt.Errorf("read-through: share %g with %d insert weights", t.Short, len(t.Inserts))
		}
		return nil
	}
	if !(t.Short < 1) || t.ReadLength < 2 || len(t.Inserts) != t.ReadLength {
		return fmt.Errorf("read-through: share %g, read length %d, %d insert weights", t.Short, t.ReadLength, len(t.Inserts))
	}
	sum := 0.0
	for f, w := range t.Inserts {
		if w < 0 || (f < MinThroughInsert && w != 0) {
			return fmt.Errorf("read-through: insert weight %g at %d", w, f)
		}
		sum += w
	}
	if !near1(sum) {
		return fmt.Errorf("read-through: insert weights sum to %g", sum)
	}
	for m, tm := range t.Mates {
		if len(tm.Bases) == 0 || len(tm.Calls) == 0 {
			return fmt.Errorf("read-through read %d: %d bases, %d call rows", m+1, len(tm.Bases), len(tm.Calls))
		}
		for j := 0; j < len(tm.Bases); j++ {
			if baseIndex[tm.Bases[j]] < 0 {
				return fmt.Errorf("read-through read %d: base %q at %d", m+1, tm.Bases[j], j)
			}
		}
		for j, row := range tm.Calls {
			if len(row) != 2*len(bins) {
				return fmt.Errorf("read-through read %d offset %d: %d call probabilities for %d quality values", m+1, j, len(row), len(bins))
			}
			s := 0.0
			for _, p := range row {
				if p < 0 {
					return fmt.Errorf("read-through read %d offset %d: probability %g", m+1, j, p)
				}
				s += p
			}
			if !near1(s) {
				return fmt.Errorf("read-through read %d offset %d: call probabilities sum to %g", m+1, j, s)
			}
		}
		if err := validNoise(tm.Noise); err != nil {
			return fmt.Errorf("read-through read %d: %w", m+1, err)
		}
	}
	return nil
}

// validNoise reports whether noise is empty or has positive weights
// summing to 1 and non-negative scales averaging 1 over them.
func validNoise(noise []NoiseClass) error {
	if len(noise) == 0 {
		return nil
	}
	w, mean := 0.0, 0.0
	for _, c := range noise {
		if !(c.Weight > 0) || c.Scale < 0 {
			return fmt.Errorf("noise class weight %g, scale %g", c.Weight, c.Scale)
		}
		w += c.Weight
		mean += float64(c.Weight * c.Scale)
	}
	if !near1(w) || !near1(mean) {
		return fmt.Errorf("noise class weights sum to %g, scales average %g", w, mean)
	}
	return nil
}

// near1 reports whether a sum of probabilities is 1, to the rounding of
// fit_readthrough.py's six significant digits.
func near1(s float64) bool { return s > 1-1e-4 && s < 1+1e-4 }

// ShortInsert draws whether a pair of reads of readLen bases is short, and
// its insert if so: one r.Float64(), and one more for a short pair. A pair
// is short with probability Short times the weight of inserts below
// readLen (all of it at the measured read length); the insert is drawn
// from Inserts below readLen.
func (t *ReadThrough) ShortInsert(r *rand.Rand, readLen int) (int, bool) {
	n := min(readLen, len(t.Inserts))
	below := 0.0
	for f := MinThroughInsert; f < n; f++ {
		below += t.Inserts[f]
	}
	if r.Float64() >= t.Short*below || below == 0 {
		return 0, false
	}
	u, acc := r.Float64()*below, 0.0
	for f := MinThroughInsert; f < n; f++ {
		acc += t.Inserts[f]
		if u < acc {
			return f, true
		}
	}
	return n - 1, true
}

// Base returns the read-through base at offset j of mate (1 or 2).
func (t *ReadThrough) Base(mate, j int) byte {
	b := t.Mates[mate-1].Bases
	if j < len(b) {
		return b[j]
	}
	return 'G'
}

// Read writes the read-through calls of mate (1 or 2) into seq and qual
// from cycle f on, the insert's bases before it: with noise classes one
// r.Float64() for the read's class, then one r.Float64() per cycle, and
// one r.IntN(3) for a call that differs from the read-through base. bins
// are the profile's quality values (Bins[0] the no-call).
func (t *ReadThrough) Read(r *rand.Rand, mate, f int, seq, qual, bins []byte) {
	tm := &t.Mates[mate-1]
	scale := noiseScale(r, tm.Noise)
	for c := f; c < len(seq); c++ {
		j := c - f
		row := tm.Calls[min(j, len(tm.Calls)-1)]
		k := drawCall(r.Float64(), row, scale)
		b, q := t.Base(mate, j), bins[k/2]
		switch {
		case k/2 == 0:
			b = 'N'
		case k%2 == 1:
			b = otherBase(b, r.IntN(3))
		}
		seq[c], qual[c] = b, q
	}
}

// drawCall returns the call (index into row: 2b agrees with quality bin b,
// 2b+1 differs) that u in [0, 1) selects, with each quality's chance of
// differing scaled by scale (at most all of that quality's calls), so the
// qualities keep their probabilities.
func drawCall(u float64, row []float64, scale float64) int {
	acc := 0.0
	for b := 0; b+1 < len(row); b += 2 {
		tot := row[b] + row[b+1]
		d := min(tot, row[b+1]*scale)
		if acc += tot - d; u < acc {
			return b
		}
		if acc += d; u < acc {
			return b + 1
		}
	}
	return len(row) - 2 // rounding: the top quality, agreeing
}

// otherBase returns the i-th (0-2) of the three bases other than b.
func otherBase(b byte, i int) byte {
	for k := range len(acgt) {
		if acgt[k] == b {
			continue
		}
		if i == 0 {
			return acgt[k]
		}
		i--
	}
	return b
}

// Read2Failure is a run's read-2 failures (#36): pairs whose read 2 gives
// no signal of its own, so that it is mostly G calls, with a read 1 as any
// other. They are 0.13 % (DRR276626) to 0.28 % (ERR15600747) of the profile
// runs' pairs, and most of their reads 2 end in 20 or more G. Measured on
// pairs whose read 2 is not short (ReadThrough) and is 80 % or more G
// (illumina_stats.py readthrough). The zero value has none.
type Read2Failure struct {
	// Share is the share of pairs whose read 2 fails.
	Share float64
	// Calls[c] are the probabilities of a failed read 2's call at cycle c:
	// Calls[c][len(bins)·x + b] that it is base "ACGTN"[x] with quality
	// Bins[b]. Past the last row the last row applies.
	Calls [][]float64
	// Noise are read classes of failed reads, as ThroughMate.Noise: a
	// read of class k calls bases other than G Noise[k].Scale times as
	// often as Calls says, at the same qualities. Most failed reads end in
	// a long run of G, a few are noisy throughout.
	Noise []NoiseClass
}

// Enabled reports whether f fails any read 2.
func (f *Read2Failure) Enabled() bool { return f.Share > 0 }

// Validate reports whether f is empty or has a share in (0, 1) and call
// probabilities over 5·len(bins) values summing to 1, an N only at the
// no-call bins[0] and the no-call only as an N.
func (f *Read2Failure) Validate(bins []byte) error {
	if !f.Enabled() {
		if f.Share != 0 || len(f.Calls) > 0 {
			return fmt.Errorf("read-2 failures: share %g with %d call rows", f.Share, len(f.Calls))
		}
		return nil
	}
	if !(f.Share < 1) || len(f.Calls) == 0 {
		return fmt.Errorf("read-2 failures: share %g, %d call rows", f.Share, len(f.Calls))
	}
	nb := len(bins)
	for c, row := range f.Calls {
		if len(row) != 5*nb {
			return fmt.Errorf("read-2 failures cycle %d: %d call probabilities for 5 bases and %d quality values", c, len(row), nb)
		}
		s := 0.0
		for i, p := range row {
			x, b := i/nb, i%nb
			if p < 0 || (p > 0 && (x == 4) != (b == 0)) {
				return fmt.Errorf("read-2 failures cycle %d: probability %g of %c at quality %d", c, p, "ACGTN"[x], bins[b])
			}
			s += p
		}
		if !near1(s) {
			return fmt.Errorf("read-2 failures cycle %d: call probabilities sum to %g", c, s)
		}
	}
	if err := validNoise(f.Noise); err != nil {
		return fmt.Errorf("read-2 failures: %w", err)
	}
	return nil
}

// Fails draws whether a pair's read 2 fails: one r.Float64().
func (f *Read2Failure) Fails(r *rand.Rand) bool { return r.Float64() < f.Share }

// Read returns a failed read 2 of n cycles: with noise classes one
// r.Float64() for the read's class, then one r.Float64() per cycle.
func (f *Read2Failure) Read(r *rand.Rand, n int, bins []byte) ([]byte, []byte) {
	seq, qual := make([]byte, n), make([]byte, n)
	nb := len(bins)
	scale := noiseScale(r, f.Noise)
	for c := range n {
		row := f.Calls[min(c, len(f.Calls)-1)]
		k := drawFailureCall(r.Float64(), row, nb, scale)
		seq[c], qual[c] = "ACGTN"[k/nb], bins[k%nb]
	}
	return seq, qual
}

// noiseScale draws a read's noise class from noise (one r.Float64()) and
// returns its scale; 1, drawing nothing, without classes.
func noiseScale(r *rand.Rand, noise []NoiseClass) float64 {
	if len(noise) == 0 {
		return 1
	}
	u, acc := r.Float64(), 0.0
	for _, c := range noise {
		if acc += c.Weight; u < acc {
			return c.Scale
		}
	}
	return noise[len(noise)-1].Scale
}

// drawFailureCall returns the call (index into row, base-major over nb
// quality values) that u in [0, 1) selects, with each quality's chance of
// a base other than G (or N) scaled by scale (at most all of that
// quality's A, C, G and T calls), so the qualities keep their
// probabilities.
func drawFailureCall(u float64, row []float64, nb int, scale float64) int {
	const g = 2 // "ACGTN"[2]
	acc := 0.0
	for b := range nb {
		other := row[0*nb+b] + row[1*nb+b] + row[3*nb+b]
		tot := other + row[g*nb+b]
		f := 1.0
		if other > 0 {
			f = min(tot, other*scale) / other
		}
		for _, x := range []int{0, 1, 3} {
			if acc += float64(row[x*nb+b] * f); u < acc {
				return x*nb + b
			}
		}
		if acc += tot - min(tot, other*scale); u < acc {
			return g*nb + b
		}
		if acc += row[4*nb+b]; u < acc {
			return 4*nb + b
		}
	}
	return g*nb + nb - 1 // rounding: G at the top quality
}
