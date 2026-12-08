//go:build !release

package illumina

import (
	"fmt"
	"math"
	"math/rand/v2"
	"strconv"
	"strings"
	"testing"
)

// Read cells of class_reads.tsv: GC bin floor(20·GC) (GC among the
// read's A, C, G and T bases) and longest homopolymer, clamped to 3-20.
const (
	gcBins          = 20
	minHomopolymer  = 3
	maxHomopolymer  = 20
	homopolymerBins = maxHomopolymer - minHomopolymer + 1
)

// readBins returns the cell of seq (GC bin, homopolymer bin), or ok false
// for a read without A, C, G or T bases.
func readBins(seq []byte) (g, h int, ok bool) {
	var gc, n, run, longest int
	last := uint8(4)
	for _, b := range seq {
		s := contextSymbol[b]
		switch {
		case s == 4:
			run = 0
		case s == last:
			run++
		default:
			run = 1
		}
		last = s
		longest = max(longest, run)
		if s == 1 || s == 2 {
			gc++
		}
		if s < 4 {
			n++
		}
	}
	if n == 0 {
		return 0, 0, false
	}
	return gc * gcBins / n, min(max(longest, minHomopolymer), maxHomopolymer) - minHomopolymer, true
}

// readCells is the measured distribution of reads over the
// ReadClassWeights cells (GC bin, homopolymer bin) of each mate, from
// class_reads.tsv, indexed g·homopolymerBins + h.
var readCells [2][(gcBins + 1) * homopolymerBins]float64

func loadReadCells(t *testing.T) {
	t.Helper()
	readCells = [2][(gcBins + 1) * homopolymerBins]float64{}
	for _, r := range readTSV(t, "class_reads.tsv") {
		g := int(num(t, r["gc_bin"]))
		h := min(max(int(num(t, r["homopolymer"])), minHomopolymer), maxHomopolymer) - minHomopolymer
		readCells[int(num(t, r["mate"]))-1][g*homopolymerBins+h] += num(t, r["reads"])
	}
}

// humanBasesMate returns n bases with the 4-base context frequencies
// (cur.freq) of the measured reads and the measured spread of read GC
// and longest homopolymer of mate (0 or 1): a cell (GC bin, homopolymer
// bin) is drawn from the measured distribution, and the read is drawn from
// a third-order Markov chain with the context frequencies, its G and C
// steps weighted to that GC, with a homopolymer of the cell's length (A or
// T with probability 0.93, as measured for runs of 10 or more) placed at a
// random position, until its cell is the drawn one (at most 30 tries).
func humanBasesMate(r *rand.Rand, n, mate int) []byte {
	cell := pickIndex(r, readCells[mate][:])
	g, h := cell/homopolymerBins, cell%homopolymerBins
	gc := min(max((float64(g)+0.5)/gcBins, 0.01), 0.99)
	const g0 = 0.41
	tilt := gc / (1 - gc) * (1 - g0) / g0
	var seq []byte
	for range 30 {
		seq = markovBases(r, n, tilt)
		if run := h + minHomopolymer; h > 0 && run < n {
			b := "AT"[r.IntN(2)]
			if r.Float64() >= 0.93 {
				b = "CG"[r.IntN(2)]
			}
			pos := r.IntN(n - run + 1)
			for i := pos; i < pos+run; i++ {
				seq[i] = b
			}
		}
		if gb, hb, _ := readBins(seq); gb == g && hb == h {
			break
		}
	}
	return seq
}

// markovBases returns n bases of the third-order Markov chain of
// cur.freq with the weights of G and C steps multiplied by tilt.
func markovBases(r *rand.Rand, n int, tilt float64) []byte {
	return markovBasesOf(r, n, tilt, cur.freq)
}

// markovBasesOf returns n bases of the third-order Markov chain of the
// 4-base context frequencies freq with the weights of G and C steps
// multiplied by tilt.
func markovBasesOf(r *rand.Rand, n int, tilt float64, freq *[256]float64) []byte {
	seq := make([]byte, n)
	w := func(v [4]float64) []float64 {
		v[1] *= tilt
		v[2] *= tilt
		return v[:]
	}
	// The first three bases from the 3-mer marginal.
	var tri [64]float64
	for x, p := range freq {
		tri[x>>2] += p
	}
	x := pickIndex(r, tri[:])
	for i := 0; i < min(3, n); i++ {
		seq[i] = acgt[x>>(2*(2-i))&3]
	}
	for i := 3; i < n; i++ {
		prev := x & 63
		x = prev<<2 | pickIndex(r, w([4]float64(freq[prev<<2:prev<<2+4])))
		seq[i] = acgt[x&3]
	}
	return seq
}

// pickIndex draws an index of w with probability proportional to w.
func pickIndex(r *rand.Rand, w []float64) int {
	s := 0.0
	for _, v := range w {
		s += v
	}
	u := r.Float64() * s
	for i, v := range w {
		if u < v {
			return i
		}
		u -= v
	}
	return len(w) - 1
}

// contextCounts are quality-bin counts by context: per mate, by 4-base
// context index (interior cycles) and by called base, bins indexed as in
// the profile's Bins.
type contextCounts struct {
	bins []byte
	ctx  [2][256][]float64
	base [2][4][]float64
}

func newContextCounts(bins []byte) *contextCounts {
	cc := &contextCounts{bins: bins}
	for m := range 2 {
		for x := range 256 {
			cc.ctx[m][x] = make([]float64, len(bins))
		}
		for b := range 4 {
			cc.base[m][b] = make([]float64, len(bins))
		}
	}
	return cc
}

// realContext loads the measured counts of context_quals.tsv.
func realContext(t *testing.T, bins []byte) *contextCounts {
	t.Helper()
	cc := newContextCounts(bins)
	v := make([]float64, len(bins))
	for _, r := range readTSV(t, "context_quals.tsv") {
		m := int(num(t, r["mate"])) - 1
		for b, q := range bins {
			v[b] = count(t, r["Q"+strconv.Itoa(int(q))])
		}
		if x := ContextIndex(r["prev2"][0], r["prev"][0], r["base"][0], r["next"][0]); x >= 0 {
			addBins(cc.ctx[m][x], v)
		}
		if i := baseIndex[r["base"][0]]; i >= 0 {
			addBins(cc.base[m][i], v)
		}
	}
	return cc
}

func addBins(a, v []float64) {
	for i := range a {
		a[i] += v[i]
	}
}

// genContext tallies the qualities QualitiesFor gives humanBasesMate reads.
func genContext(p QualityParams, m int, seed uint64, reads, n int, cc *contextCounts) {
	r, sr := newRand(seed), newRand(seed+1)
	for range reads {
		seq := humanBasesMate(sr, n, m)
		q := p.QualitiesFor(r, seq)
		for c, v := range q {
			i := binIn(cc.bins, v)
			if c >= 2 && c+1 < n {
				cc.ctx[m][ContextIndex(seq[c-2], seq[c-1], seq[c], seq[c+1])][i]++
			}
			cc.base[m][baseIndex[seq[c]]][i]++
		}
	}
}

func (cc *contextCounts) meanQ(v []float64) float64 {
	s, n := 0.0, 0.0
	for i, x := range v {
		s += float64(cc.bins[i]) * x
		n += x
	}
	return s / n
}

func binFrac(v []float64, i int) float64 {
	n := 0.0
	for _, x := range v {
		n += x
	}
	return v[i] / n
}

// Generated qualities depend on the base and its context as measured in
// the profile's run (#35; the tolerances below are DRR276626's, see
// contextTol for the other runs). Per base: mean Q within 0.05 (read 1) and
// 0.09 (read 2) of the measured value, P(Q11) within 10 % and 12 %, P(Q25)
// within 4 %, and the spread of mean Q over the four bases within 25 % of
// the measured spread (0.27 and 0.35; the model without contexts has
// none). Over the 256 4-base contexts the generated P(Q25) follows the
// measured one (r > 0.95 and 0.88, mean relative difference < 8 %). P(Q11)
// follows it less closely (r > 0.6 and 0.25, mean relative difference
// < 16 % and 26 %): most Q11 calls are in poor reads, and in the measured
// reads poor reads are commoner where the sequence is GC-rich or has a long
// homopolymer (and, on read 2, poly-G), which the model, whose read classes
// do not depend on the sequence, does not reproduce (class_reads.tsv). The
// test reads (humanBasesMate) have the measured 4-mer composition and
// spread of read GC and longest homopolymer, and no sequencing errors, so
// their called bases are the true bases.
func TestCalibration_ContextMatchesRun(t *testing.T) {
	forProfiles(t, testContextMatches)
}

func testContextMatches(t *testing.T, pr *Profile) {
	bins := pr.Bins()
	nl := len(bins) - 2
	real := realContext(t, bins)
	gen := newContextCounts(bins)
	const reads = 100000
	// Without the homopolymer effect, as in testQualitiesMatch.
	for m, p := range []QualityParams{pr.Read1.WithoutHomopolymer(), pr.Read2.WithoutHomopolymer()} {
		genContext(p, m, uint64(20+m), reads, pr.Run.ReadLength, gen)
	}
	tol := contextTol(pr)
	for m := range 2 {
		lo, hi := [2]float64{99, 99}, [2]float64{}
		for b := range 4 {
			rv, gv := real.base[m][b], gen.base[m][b]
			var line strings.Builder
			for i := 1; i <= nl; i++ {
				fmt.Fprintf(&line, ", P(Q%d) %.5f (%.5f)", bins[i], binFrac(gv, i), binFrac(rv, i))
			}
			t.Logf("read %d %c: mean Q %.3f (measured %.3f)%s", m+1, acgt[b], gen.meanQ(gv), real.meanQ(rv), line.String())
			if math.Abs(gen.meanQ(gv)-real.meanQ(rv)) > tol[m].meanQ {
				t.Errorf("read %d %c: mean Q %.3f, measured %.3f", m+1, acgt[b], gen.meanQ(gv), real.meanQ(rv))
			}
			for i := 1; i <= nl; i++ {
				if g, w := binFrac(gv, i), binFrac(rv, i); math.Abs(g-w) > tol[m].rel[i-1]*w {
					t.Errorf("read %d %c: P(Q%d) %.5f, measured %.5f", m+1, acgt[b], bins[i], g, w)
				}
			}
			for i, v := range [2]float64{real.meanQ(rv), gen.meanQ(gv)} {
				lo[i], hi[i] = min(lo[i], v), max(hi[i], v)
			}
		}
		spreadReal, spreadGen := hi[0]-lo[0], hi[1]-lo[1]
		t.Logf("read %d: spread of mean Q over bases %.3f (measured %.3f)", m+1, spreadGen, spreadReal)
		if math.Abs(spreadGen-spreadReal) > tol[m].spread*spreadReal {
			t.Errorf("read %d: spread of mean Q over bases %.3f, measured %.3f", m+1, spreadGen, spreadReal)
		}
		for i := 1; i <= nl; i++ {
			var sx, sy, sxx, syy, sxy, sw, dev float64
			for x := range 256 {
				rv, gv := real.ctx[m][x], gen.ctx[m][x]
				w := 0.0
				for _, v := range rv {
					w += v
				}
				a, b := binFrac(rv, i), binFrac(gv, i)
				sx += w * a
				sy += w * b
				sxx += w * a * a
				syy += w * b * b
				sxy += w * a * b
				sw += w
				dev += w * math.Abs(b-a) / a
			}
			mx, my := sx/sw, sy/sw
			corr := (sxy/sw - mx*my) / math.Sqrt((sxx/sw-mx*mx)*(syy/sw-my*my))
			dev /= sw
			t.Logf("read %d Q%d by 4-base context: r = %.3f, mean |relative difference| %.3f", m+1, bins[i], corr, dev)
			if corr < tol[m].r[i-1] || dev > tol[m].dev[i-1] {
				t.Errorf("read %d Q%d by context: r = %.3f, mean relative difference %.3f", m+1, bins[i], corr, dev)
			}
		}
	}
}

// ctxTol are the tolerances of TestCalibration_ContextMatchesRun for
// one mate: of mean Q per base, of the spread of mean Q over the bases
// (relative), and per lower bin of its probability per base (relative) and
// over contexts (least r, largest mean relative difference).
type ctxTol struct {
	meanQ, spread float64
	rel, r, dev   []float64
}

// contextTol returns the tolerances of profile p, per mate. The other
// NovaSeq runs' read 2 has poorer G calls than the classes and contexts
// give it (mean Q of G 0.20 lower in DRR394916, 0.33 in ERR15600747,
// P(Q11) 11 % and 15 % higher). The channel effects (#36) bring it to 0.04
// and 0.18 (P(Q11) 3 % and 8 %), but move read 1's G of ERR15600747 0.10
// from the run's (0.04 without them), and read 2's P(Q25) by context
// follows the run's a little less closely (r 0.77–0.91; ERR15600747 0.771
// from 0.808, DRR276626 0.886 from 0.907 and its mean relative difference
// 0.085 from 0.068): the channel factors move each base's level, and with
// it every context of that base.
func contextTol(p *Profile) [2]ctxTol {
	if p == &profileDRR276626 {
		return [2]ctxTol{
			{0.05, 0.25, []float64{0.10, 0.04}, []float64{0.6, 0.95}, []float64{0.16, 0.08}},
			{0.09, 0.25, []float64{0.12, 0.04}, []float64{0.25, 0.88}, []float64{0.26, 0.09}},
		}
	}
	return [2]ctxTol{
		{0.11, 0.25, []float64{0.10, 0.04}, []float64{0.6, 0.95}, []float64{0.16, 0.08}},
		{0.25, 0.25, []float64{0.12, 0.05}, []float64{0.25, 0.75}, []float64{0.26, 0.08}},
	}
}

// QualitiesFor draws each cycle's bin with the probability TargetFor gives
// for the read's bases (within 4σ of the binomial error plus 0.002 for the
// sticky chain's lag behind a target that now changes with the context),
// for reads of every composition: the measured mix, poly-A, GC-rich and
// with N.
func TestQualitiesFor_FrequenciesMatchTarget(t *testing.T) {
	loadReadCells(t)
	const reads = 40000
	sr := newRand(5)
	gc := []byte("GCGGCCGCGGGCCCGCGCGGCGCCGGGCGCGCCCGG")
	r1, r2 := Read1.WithoutChannels().WithoutHomopolymer(), Read2.WithoutChannels().WithoutHomopolymer()
	for _, tc := range []struct {
		name string
		p    QualityParams
		seq  []byte
	}{
		// TargetFor leaves out the channel effects (channel_test.go) and
		// the homopolymer effect's per-read strengths, and the chain
		// follows the effect's jumps with a lag (homopolymer_test.go).
		{"read 1 sample", r1, humanBasesMate(sr, 151, 0)},
		{"read 2 sample", r2, humanBasesMate(sr, 151, 1)},
		{"read 1 poly-A", r1, []byte(strings.Repeat("A", 60) + string(humanBasesMate(sr, 91, 0)))},
		{"read 2 GC-rich", r2, []byte(strings.Repeat(string(gc), 5)[:151])},
		{"read 1 with N, 40 bases", r1, []byte("ACGTNACGTTTGGGNNCCAATTGGCCAAGGTTCCAGTCGA")},
	} {
		n := len(tc.seq)
		nb := len(tc.p.Bins)
		counts := make([][]float64, n)
		for c := range counts {
			counts[c] = make([]float64, nb)
		}
		r := newRand(6)
		for range reads {
			for c, v := range tc.p.QualitiesFor(r, tc.seq) {
				counts[c][binIn(tc.p.Bins, v)]++
			}
		}
		bad := 0
		for c := range n {
			want := tc.p.TargetFor(tc.seq, c)
			sum := 0.0
			for _, v := range want {
				sum += v
			}
			if math.Abs(sum-1) > 1e-12 {
				t.Errorf("%s cycle %d: target sums to %v", tc.name, c+1, sum)
			}
			for i := 1; i < nb; i++ {
				got := counts[c][i] / reads
				if math.Abs(got-want[i]) > 4*math.Sqrt(want[i]*(1-want[i])/reads)+0.002 {
					bad++
					t.Errorf("%s cycle %d (%q): P(Q%d) = %.4f, target %.4f", tc.name, c+1, tc.seq[max(c-2, 0):min(c+2, n)], tc.p.Bins[i], got, want[i])
				}
			}
			if bad > 5 {
				t.FailNow()
			}
		}
	}
}

// The context factors average to 1 over the measured context frequencies
// (so a read of the sample's composition keeps the per-cycle fractions);
// a context with unknown bases gets the frequency-weighted mean of the
// contexts it matches, and a fully unknown one the overall mean, 1.
func TestContextFactors_Normalised(t *testing.T) {
	for _, pr := range binnedProfiles() {
		t.Run(pr.Name, func(t *testing.T) { testContextNormalised(t, pr) })
	}
	if ContextIndex('A', 'C', 'G', 'T') != 0<<6|1<<4|2<<2|3 || ContextIndex('A', 'C', 'N', 'T') != -1 {
		t.Error("ContextIndex")
	}
}

func testContextNormalised(t *testing.T, pr *Profile) {
	contextFreq := pr.freq
	sum := 0.0
	for _, v := range contextFreq {
		sum += v
	}
	if math.Abs(sum-1) > 1e-3 {
		t.Errorf("context frequencies sum to %v", sum)
	}
	for mate, p := range []QualityParams{pr.Read1, pr.Read2} {
		for k, c := range p.Classes {
			f := c.Context
			if f == nil {
				t.Fatalf("read %d class %d has no context factors", mate+1, k)
			}
			nl := len(p.Bins) - 2
			if len(f.F) != nl {
				t.Fatalf("read %d class %d: factors of %d lower bins, want %d", mate+1, k, len(f.F), nl)
			}
			avg := make([]float64, nl)
			for b := range nl {
				for x := range 256 {
					avg[b] += contextFreq[x] * f.F[b][x]
					if f.F[b][x] <= 0 {
						t.Errorf("read %d class %d context %d: Q%d factor %v", mate+1, k, x, p.Bins[1+b], f.F[b][x])
					}
				}
				avg[b] /= sum
				if math.Abs(avg[b]-1) > 5e-3 {
					t.Errorf("read %d class %d: Q%d factors average %.5f; want 1", mate+1, k, p.Bins[1+b], avg[b])
				}
			}
			// A known context maps to the table; unknown positions average.
			x := ContextIndex('G', 'G', 'T', 'A')
			known, unknown := f.at(contextAt([]byte("GGTA"), 2)), f.at(contextAt([]byte("N"), 0))
			for b := range nl {
				if math.Abs(known[b]-f.F[b][x]) > 1e-12*f.F[b][x] {
					t.Errorf("read %d class %d: GGTA Q%d factor %v, table %v", mate+1, k, p.Bins[1+b], known[b], f.F[b][x])
				}
				if math.Abs(unknown[b]-avg[b]) > 1e-9 {
					t.Errorf("read %d class %d: unknown context Q%d factor %v, want %v", mate+1, k, p.Bins[1+b], unknown[b], avg[b])
				}
			}
			var w, acc float64
			for b := range 4 {
				y := ContextIndex('G', 'G', 'T', acgt[b])
				w += contextFreq[y]
				acc += contextFreq[y] * f.F[0][y]
			}
			if got := f.at(contextAt([]byte("GGT"), 2))[0]; math.Abs(got-acc/w) > 1e-12 {
				t.Errorf("read %d class %d: GGT- factor %v, want %v", mate+1, k, got, acc/w)
			}
		}
	}
}
