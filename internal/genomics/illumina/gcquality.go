package illumina

import (
	"fmt"
	"math"
)

// GCQuality makes the read class of a read without a run of A or T depend
// on its GC (#36). Real reads that are GC-rich or GC-poor are poorer, more
// of them in the poorer classes: by each read's true GC (the reference
// over its span of the fragment of a proper pair, so that the G calls of
// failing reads and the adapter of short inserts do not count), reads
// without a run of GC 0.75 or more have 2.3 and 2.5 times as many calls
// below the top value as those of GC 0.40 to 0.45 in read 1 of DRR394916
// and DRR276626 (read 2: 1.6 and 2.0), those of 0.70 to 0.75 1.5 to 1.65
// times, and those of 0.15 to 0.20 1.12 to 1.2 times; ERR15600747's
// GC-rich reads are barely poorer (1.3 and 1.1), and those of the three
// never-fitted runs 1.4 to 1.9 times in read 1
// (scripts/acceptance/illumina_gcquality.sh,
// results/gcquality/gcquality_compare.tsv). The classes' context factors
// alone give GC-rich reads slightly fewer (0.86 to 0.99 times).
//
// It weights the classes of the homopolymer effect's reads without a run
// (HomopolymerEffect.Weight and Mult), so it needs them; a read with a run
// keeps RunWeight (the runs' GC dependence is the effect's). Each bin's
// weights are those classes' tilted toward the poorer ones,
// Weight[k]·exp(β·L[k]) with L[k] class k's mean low calls and β fitted
// per bin, then raked so that, over the GC distribution of the profile's
// reads without a run, they average to Weight: reads of human composition
// keep the profile's per-cycle fractions. The mates' joint class weights
// are tilted by each mate's factors (GCPairs).
type GCQuality struct {
	// Edges are the lower edges of the GC bins, increasing from 0; the
	// last bin runs to 1. A read's GC is the share of G and C among its
	// A, C, G and T.
	Edges []float64
	// Weight[g] are the class weights of a read without a run in GC bin
	// g, one per QualityParams.Classes.
	Weight [][]float64
}

// validate checks g for nk read classes.
func (g *GCQuality) validate(nk int) error {
	if len(g.Edges) == 0 || g.Edges[0] != 0 || len(g.Weight) != len(g.Edges) {
		return fmt.Errorf("GC quality: edges %v, %d weight rows", g.Edges, len(g.Weight))
	}
	for i := 1; i < len(g.Edges); i++ {
		if !(g.Edges[i] > g.Edges[i-1] && g.Edges[i] < 1) {
			return fmt.Errorf("GC quality: edges %v not increasing in [0, 1)", g.Edges)
		}
	}
	for b, row := range g.Weight {
		if len(row) != nk {
			return fmt.Errorf("GC quality: %d class weights in GC bin %d for %d classes", len(row), b, nk)
		}
		s := 0.0
		for _, w := range row {
			if !(w >= 0) || math.IsInf(w, 0) {
				return fmt.Errorf("GC quality: class weights %v in GC bin %d", row, b)
			}
			s += w
		}
		if math.Abs(s-1) > 1e-4 {
			return fmt.Errorf("GC quality: class weights of GC bin %d sum to %v", b, s)
		}
	}
	return nil
}

// Bin returns the GC bin of the bases seq (either case), or -1 for bases
// without A, C, G or T.
func (g *GCQuality) Bin(seq []byte) int {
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
	f := float64(gc) / float64(acgt)
	i := 0
	for i+1 < len(g.Edges) && f >= g.Edges[i+1] {
		i++
	}
	return i
}

// factors returns, per class, Weight[bin] over base (1 where base is 0).
func (g *GCQuality) factors(bin int, base []float64) []float64 {
	f := make([]float64, len(base))
	for k, w := range base {
		f[k] = 1
		if w > 0 {
			f[k] = g.Weight[bin][k] / w
		}
	}
	return f
}

// WithoutGCQuality returns p without its GC quality effect (a copy; p is
// not changed).
func (p QualityParams) WithoutGCQuality() QualityParams {
	p.GCQuality = nil
	return p
}

// seqWeights returns the class weights of a read with bases seq that takes
// the homopolymer effect's classes hc: RunWeight with a run, else its GC
// bin's (GCQuality), else Weight.
func (p QualityParams) seqWeights(hc *HomopolymerEffect, seq []byte) []float64 {
	g := p.GCQuality
	if g == nil || hc.HasRun(seq) {
		return hc.weights(seq)
	}
	if b := g.Bin(seq); b >= 0 {
		return g.Weight[b]
	}
	return hc.Weight
}

// GCPairs holds the pair parameters of mates with GC quality effects:
// for each run status of the mates (PairParams.WithHomopolymer) and GC bin
// of each mate without a run, the joint class weights
// Joint[k1][k2]·f1[k1]·f2[k2], normalised, where a mate's factors f are its
// bin's class weights over its HomopolymerEffect.Weight (1 for a mate with
// a run).
type GCPairs struct {
	h1, h2 *HomopolymerEffect
	g1, g2 *GCQuality
	pairs  [4][][]PairParams // [run status][1 + read 1's bin][1 + read 2's bin]
}

// WithGCQuality returns the GC pairs of p for mates q1 and q2, or nil
// unless both have a GC quality effect (which needs their homopolymer
// effects' classes).
func (p PairParams) WithGCQuality(q1, q2 QualityParams) *GCPairs {
	g1, g2 := q1.GCQuality, q2.GCQuality
	h1, h2 := q1.Homopolymer, q2.Homopolymer
	if g1 == nil || g2 == nil || h1 == nil || h2 == nil || h1.Weight == nil || h2.Weight == nil || !p.Coupled() {
		return nil
	}
	gp := &GCPairs{h1: h1, h2: h2, g1: g1, g2: g2}
	f1 := make([][]float64, 1+len(g1.Edges))
	for b := range g1.Edges {
		f1[1+b] = g1.factors(b, h1.Weight)
	}
	f2 := make([][]float64, 1+len(g2.Edges))
	for b := range g2.Edges {
		f2[1+b] = g2.factors(b, h2.Weight)
	}
	for s := range gp.pairs {
		base := p.WithHomopolymer(s&1 != 0, s&2 != 0)
		gp.pairs[s] = make([][]PairParams, len(f1))
		for i := range f1 {
			gp.pairs[s][i] = make([]PairParams, len(f2))
			for j := range f2 {
				q := base
				q.Joint = tiltJoint(base.Joint, f1[i], f2[j])
				gp.pairs[s][i][j] = q
			}
		}
	}
	return gp
}

// For returns the pair parameters of a pair whose read 1 has the bases
// seq1 and read 2 seq2 (each the read's true bases; neither the runs of A
// or T nor the GC depend on the orientation).
func (g *GCPairs) For(seq1, seq2 []byte) PairParams {
	s, i, j := 0, 0, 0
	if g.h1.HasRun(seq1) {
		s |= 1
	} else {
		i = 1 + g.g1.Bin(seq1)
	}
	if g.h2.HasRun(seq2) {
		s |= 2
	} else {
		j = 1 + g.g2.Bin(seq2)
	}
	return g.pairs[s][i][j]
}

// tiltJoint returns joint with cell [a][b] multiplied by f1[a] and f2[b]
// (nil: 1), normalised to sum 1.
func tiltJoint(joint [][]float64, f1, f2 []float64) [][]float64 {
	out := make([][]float64, len(joint))
	s := 0.0
	for a, row := range joint {
		out[a] = make([]float64, len(row))
		for b, w := range row {
			x := w
			if f1 != nil {
				x = float64(x * f1[a])
			}
			if f2 != nil {
				x = float64(x * f2[b])
			}
			out[a][b] = x
			s += x
		}
	}
	for a := range out {
		for b := range out[a] {
			out[a][b] /= s
		}
	}
	return out
}
