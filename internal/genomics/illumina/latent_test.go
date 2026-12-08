//go:build !release

package illumina

import (
	"math"
	"math/rand/v2"
	"slices"
	"strings"
	"testing"
)

// latentProfiles returns the profiles of the latent model.
func latentProfiles() []*Profile {
	var out []*Profile
	for _, p := range profiles {
		if p.Read1.Latent != nil {
			out = append(out, p)
		}
	}
	return out
}

// latentFixture returns a latent model over bins whose z is white noise
// of variance 1 (no level, slope, AR or context) with thresholds giving
// each cycle the distribution p over Bins[1:], for n cycles.
func latentFixture(bins []byte, p []float64, n int) *LatentQuality {
	t := make([]float64, len(p)-1)
	acc := 0.0
	for j := range t {
		acc += p[j]
		t[j] = normalQuantile(acc)
	}
	th := make([][]float64, n)
	for c := range th {
		th[c] = slices.Clone(t)
	}
	return &LatentQuality{
		Level: []float64{-4, -3.75}, Noise: 1, // U(g) = g
		NoCall: []float64{0}, Copy: make([]float64, len(bins)),
		Thresholds: th,
	}
}

// normalQuantile returns Φ⁻¹(p) by bisection (test use only).
func normalQuantile(p float64) float64 {
	lo, hi := -10.0, 10.0
	for range 200 {
		m := (lo + hi) / 2
		if 0.5*math.Erfc(-m/math.Sqrt2) < p {
			lo = m
		} else {
			hi = m
		}
	}
	return (lo + hi) / 2
}

var latentBins = []byte{0, 7, 22, 37, 42}

// The thresholds give each cycle its distribution: values of white-noise z
// cut at Φ⁻¹ of the cumulative shares are drawn with those shares (within
// 4 SD), no-calls at the cycle's rate, and never a value whose share is 0.
func TestLatentThresholdsGiveShares(t *testing.T) {
	share := []float64{0.05, 0.15, 0.3, 0.5}
	l := latentFixture(latentBins, share, 20)
	l.NoCall = []float64{0.01, 0.2}
	// cycle 0 never writes the top value: its threshold +inf
	l.Thresholds[0] = []float64{normalQuantile(0.2), normalQuantile(0.5), inf}
	r := rand.New(rand.NewPCG(39, 1))
	const reads = 40000
	cnt := make([][]int, 20)
	for c := range cnt {
		cnt[c] = make([]int, len(latentBins))
	}
	for range reads {
		q := l.qualities(r, latentBins, nil, 20, ReadDraw{})
		for c, v := range q {
			cnt[c][slices.Index(latentBins, v)]++
		}
	}
	check := func(c, v int, p float64) {
		t.Helper()
		sd := math.Sqrt(p * (1 - p) / reads)
		if got := float64(cnt[c][v]) / reads; math.Abs(got-p) > 4*sd+1e-9 {
			t.Errorf("cycle %d Q%d: share %.4f, want %.4f", c, latentBins[v], got, p)
		}
	}
	check(0, 0, 0.01)
	for v, p := range []float64{0.2, 0.3, 0.5, 0} {
		check(0, v+1, p*0.99)
	}
	for c := 1; c < 20; c++ {
		check(c, 0, 0.2)
		for v, p := range share {
			check(c, v+1, p*0.8)
		}
	}
	if l.headCycles() != 1 {
		t.Errorf("head cycles %d, want 1", l.headCycles())
	}
}

// A value repeats the previous one with its copy probability κ on top of
// chance: with independent cycles P(same | v) = κ + (1 − κ)·P(v), P(v) the
// value's share past the first cycle, which the copies raise:
// P(v) = κ_v P(v) + (1 − Σ κ_w P(w))·p_v.
func TestLatentCopy(t *testing.T) {
	share := []float64{0.1, 0.2, 0.3, 0.4}
	l := latentFixture(latentBins, share, 50)
	l.Copy = []float64{0, 0, 0.3, 0, 0.1}
	r := rand.New(rand.NewPCG(39, 2))
	same, from := make([]int, len(latentBins)), make([]int, len(latentBins))
	cnt := make([]int, len(latentBins))
	total := 0
	for range 20000 {
		q := l.qualities(r, latentBins, nil, 50, ReadDraw{})
		for c := 1; c < len(q); c++ {
			a := slices.Index(latentBins, q[c-1])
			from[a]++
			if q[c] == q[c-1] {
				same[a]++
			}
		}
		for _, v := range q[20:] {
			cnt[slices.Index(latentBins, v)]++
			total++
		}
	}
	p := []float64{0, 0.1, 0.2, 0.3, 0.4}
	for v := 1; v < len(latentBins); v++ {
		want := l.Copy[v] + (1-l.Copy[v])*p[v]
		got := float64(same[v]) / float64(from[v])
		if sd := math.Sqrt(want * (1 - want) / float64(from[v])); math.Abs(got-want) > 4*sd {
			t.Errorf("P(Q%d | Q%d) %.4f, want %.4f", latentBins[v], latentBins[v], got, want)
		}
	}
	pv := slices.Clone(p)
	for range 200 {
		kt := 0.0
		for v := range pv {
			kt += l.Copy[v] * pv[v]
		}
		for v := range pv {
			pv[v] = l.Copy[v]*pv[v] + (1-kt)*p[v]
		}
	}
	for v := 1; v < len(latentBins); v++ {
		// the cycles of a read are dependent: 4 SD of 1/5 of the calls
		got := float64(cnt[v]) / float64(total)
		if sd := math.Sqrt(pv[v] * (1 - pv[v]) / float64(total/5)); math.Abs(got-pv[v]) > 4*sd {
			t.Errorf("Q%d share %.4f, want %.4f", latentBins[v], got, pv[v])
		}
	}
}

// A value is copied only to a cycle that writes it and the same top value
// as the cycle before: with copy probabilities near 1, cycles 0 to 9
// writing only the lower two values and the later ones only the upper two,
// no read has a lower value after cycle 9, and cycle 10 has the upper
// values at the shares of its cut (1/2 each), as if nothing were copied
// into it. With cycles 10 on writing the lower three values instead, cycle
// 10's top value is new and nothing is copied to it: its Q22 is the cut's
// 1/2 (0.74 with Q22 copied from cycle 9's 1/2), and cycle 11, whose top
// is cycle 10's, copies again (repeats cycle 10 in 0.975 of reads). writes
// and top match cut.
func TestLatentCopyOnlyWritten(t *testing.T) {
	l := latentFixture(latentBins, []float64{0.25, 0.25, 0.25, 0.25}, 20)
	l.Copy = []float64{0, 0.95, 0.95, 0.95, 0.95}
	for c := range 20 {
		if c < 10 {
			l.Thresholds[c] = []float64{0, inf, inf}
		} else {
			l.Thresholds[c] = []float64{-inf, -inf, 0}
		}
	}
	r := rand.New(rand.NewPCG(39, 6))
	const reads = 20000
	upper := 0
	for range reads {
		q := l.qualities(r, latentBins, nil, 20, ReadDraw{})
		for c, v := range q {
			if i := slices.Index(latentBins, v); (c < 10) != (i <= 2) {
				t.Fatalf("cycle %d: Q%d, which it does not write", c, v)
			}
		}
		if q[10] == latentBins[4] {
			upper++
		}
	}
	if got, sd := float64(upper)/reads, math.Sqrt(0.25/reads); math.Abs(got-0.5) > 4*sd {
		t.Errorf("cycle 10: upper value %.4f, want 0.5", got)
	}
	for c := 10; c < 20; c++ {
		l.Thresholds[c] = []float64{-inf, 0, inf}
	}
	var at10, same11 int
	for range reads {
		q := l.qualities(r, latentBins, nil, 20, ReadDraw{})
		if q[10] == latentBins[2] {
			at10++
		}
		if q[11] == q[10] {
			same11++
		}
	}
	if got, sd := float64(at10)/reads, math.Sqrt(0.25/reads); math.Abs(got-0.5) > 4*sd {
		t.Errorf("cycle 10 with a new top value: Q22 %.4f, want 0.5", got)
	}
	if got := float64(same11) / reads; got < 0.96 {
		t.Errorf("cycle 11: repeats cycle 10 in %.4f of reads, want 0.975", got)
	}
	for _, th := range [][]float64{{0, inf, inf}, {-inf, -inf, 0}, {-1, 0, 1}, {0, 0, 1}, {-inf, 0, inf}} {
		hit := make([]bool, len(latentBins))
		for z := -5.0; z <= 5; z += 0.001 {
			hit[cut(th, z)] = true
		}
		for _, z := range th {
			if !math.IsInf(z, 0) {
				hit[cut(th, z)] = true
			}
		}
		hi := 0
		for v := 1; v < len(latentBins); v++ {
			if writes(th, v) != hit[v] {
				t.Errorf("thresholds %v: writes(%d) = %v, cut gives it %v", th, v, writes(th, v), hit[v])
			}
			if hit[v] {
				hi = v
			}
		}
		if top(th) != hi {
			t.Errorf("thresholds %v: top %d, cut's highest %d", th, top(th), hi)
		}
	}
}

// A read's GC bin is ⌊20·gc/acgt⌋ of its A, C, G and T in either case,
// exact at the bin edges (3 of 20 bases G or C is bin 3), GC 1 in the last
// bin, and none for a read without A, C, G or T.
func TestLatentGCBin(t *testing.T) {
	for seq, want := range map[string]int{
		"AAAAAAAAAAAAAAAAAAAA":    0,
		"GCGAAAAAAAAAAAAAAAAA":    3,
		"GCAAAAAAAAAAAAAAAAAA":    2,
		"gcgNNNaaaaaaaaaaaaaaaaa": 3,
		"GGGG":                    19,
		"GCAT":                    10,
		"NNNN":                    -1,
		"":                        -1,
	} {
		if got := latentGCBin([]byte(seq)); got != want {
			t.Errorf("GC bin of %q: %d, want %d", seq, got, want)
		}
	}
}

// The GC shift moves the whole read: white-noise z cut at 0 over two
// values gives the upper one with probability Φ(γ) for a read of GC bin
// shift γ, 1/2 for an unshifted read and for reads without sequence.
func TestLatentGCShift(t *testing.T) {
	bins := []byte{2, 20, 40}
	l := latentFixture(bins, []float64{0.5, 0.5}, 30)
	l.GCShift = make([]float64, LatentGCBins)
	l.GCShift[LatentGCBins-1] = 1
	if err := (&QualityParams{Bins: bins, Latent: l}).Validate(); err != nil {
		t.Fatal(err)
	}
	r := rand.New(rand.NewPCG(39, 5))
	high := func(seq []byte) float64 {
		n, k := 0, 0
		for range 4000 {
			for _, v := range l.qualities(r, bins, seq, 30, ReadDraw{}) {
				if v == 40 {
					k++
				}
				n++
			}
		}
		return float64(k) / float64(n)
	}
	gc := []byte(strings.Repeat("GC", 15))
	at := []byte(strings.Repeat("AT", 15))
	for name, c := range map[string]struct {
		seq  []byte
		want float64
	}{
		"GC-rich": {gc, 0.5 * math.Erfc(-1/math.Sqrt2)},
		"AT-rich": {at, 0.5},
		"no seq":  {nil, 0.5},
	} {
		got := high(c.seq)
		if sd := math.Sqrt(c.want * (1 - c.want) / 120000); math.Abs(got-c.want) > 4*sd {
			t.Errorf("%s: upper value %.4f, want %.4f", name, got, c.want)
		}
	}
}

// meanScore returns a read's mean value index.
func meanScore(q []byte, bins []byte) float64 {
	s := 0.0
	for _, v := range q {
		s += float64(slices.Index(bins, v))
	}
	return s / float64(len(q))
}

// corr returns the correlation of x and y.
func corr(x, y []float64) float64 {
	n := float64(len(x))
	var mx, my float64
	for i := range x {
		mx += x[i] / n
		my += y[i] / n
	}
	var sxy, sxx, syy float64
	for i := range x {
		sxy += (x[i] - mx) * (y[i] - my)
		sxx += (x[i] - mx) * (x[i] - mx)
		syy += (y[i] - my) * (y[i] - my)
	}
	return sxy / math.Sqrt(sxx*syy)
}

// fineBins are 40 values, so that cut z is nearly continuous.
var fineBins = func() []byte {
	b := make([]byte, 40)
	for i := range b {
		b[i] = byte(i + 2)
	}
	return b
}()

// The AR(1) part makes neighbouring cycles correlate as φ^k (fine values
// cut z nearly continuously); the read level makes every pair of cycles
// correlate by its share of the variance; the slope makes later cycles
// vary more.
func TestLatentCorrelations(t *testing.T) {
	share := make([]float64, len(fineBins)-1)
	for i := range share {
		share[i] = 1 / float64(len(share))
	}
	const n, reads = 60, 20000
	l := latentFixture(fineBins, share, n)
	l.Noise, l.ARVar, l.AR = 0, 1, 0.6
	r := rand.New(rand.NewPCG(39, 3))
	col := func(l *LatentQuality, c int, qs [][]byte) []float64 {
		v := make([]float64, len(qs))
		for i, q := range qs {
			v[i] = float64(slices.Index(fineBins, q[c]))
		}
		return v
	}
	draw := func(l *LatentQuality) [][]byte {
		qs := make([][]byte, reads)
		for i := range qs {
			qs[i] = l.qualities(r, fineBins, nil, n, ReadDraw{})
		}
		return qs
	}
	qs := draw(l)
	for _, k := range []int{1, 2, 4} {
		got := corr(col(l, 20, qs), col(l, 20+k, qs))
		if want := math.Pow(0.6, float64(k)); math.Abs(got-want) > 0.04 {
			t.Errorf("AR lag %d: correlation %.3f, want %.3f", k, got, want)
		}
	}
	// a level of variance 0.5 against white noise 0.5: every lag 0.5
	l2 := latentFixture(fineBins, share, n)
	l2.LevelScale, l2.Noise = math.Sqrt(0.5), 0.5
	qs = draw(l2)
	for _, k := range []int{1, 30} {
		if got := corr(col(l2, 10, qs), col(l2, 10+k, qs)); math.Abs(got-0.5) > 0.04 {
			t.Errorf("level: lag %d correlation %.3f, want 0.5", k, got)
		}
	}
}

// A pair's levels go together by the LatentPair correlation: mates with
// level only, correlated 0.7, have mean values that correlate about as
// much; uncoupled, not at all.
func TestLatentPairCoupling(t *testing.T) {
	share := make([]float64, len(fineBins)-1)
	for i := range share {
		share[i] = 1 / float64(len(share))
	}
	l := latentFixture(fineBins, share, 50)
	l.LevelScale, l.Noise = math.Sqrt(0.9), 0.1
	rho := 0.7
	lp := &LatentPair{Chol: [10]float64{1, 0, 1, rho, 0, math.Sqrt(1 - rho*rho), 0, 0, 0, 1}}
	if err := lp.validate(); err != nil {
		t.Fatal(err)
	}
	pp := PairParams{Latent: lp}
	if !pp.Coupled() {
		t.Fatal("a latent pair coupling is not Coupled")
	}
	r := rand.New(rand.NewPCG(39, 4))
	var m1, m2 []float64
	for range 5000 {
		d := pp.Draw(r, false)
		if !d[0].HasLatent || !d[1].HasLatent {
			t.Fatal("draw without latent values")
		}
		m1 = append(m1, meanScore(l.qualities(r, fineBins, nil, 50, d[0]), fineBins))
		m2 = append(m2, meanScore(l.qualities(r, fineBins, nil, 50, d[1]), fineBins))
	}
	if got := corr(m1, m2); math.Abs(got-rho) > 0.05 {
		t.Errorf("mates' mean values correlate %.3f, want about %.2f", got, rho)
	}
	bad := LatentPair{Chol: [10]float64{1, 0.5, 1}}
	if bad.validate() == nil {
		t.Error("a Cholesky factor with rows not of unit length validated")
	}
}

// A failed read has no-calls from its tail's start to its end, at the
// mate's TailRate and with TailStart's starts (here cycle 0 or 10, 1/2
// each), and the other reads none (no no-calls otherwise). The mates of a
// pair share the tail uniform: with rates 0.1 and 0.3, 0.1 of pairs fail
// in both, 0.2 in read 2 only and none in read 1 only. A single read draws
// its own.
func TestLatentTails(t *testing.T) {
	const n = 30
	mate := func(rate float64) *LatentQuality {
		l := latentFixture(latentBins, []float64{0.25, 0.25, 0.25, 0.25}, n)
		l.TailRate = rate
		l.TailStart = make([]float64, 11)
		for c := range l.TailStart {
			l.TailStart[c] = 0.5
		}
		l.TailStart[10] = 1
		return l
	}
	tailOf := func(q []byte) int {
		s := len(q)
		for s > 0 && q[s-1] == latentBins[0] {
			s--
		}
		if slices.Contains(q[:s], latentBins[0]) {
			t.Fatalf("a no-call outside the tail: %v", q)
		}
		return s
	}
	r := rand.New(rand.NewPCG(39, 7))
	const reads = 40000
	l := mate(0.2)
	if err := (&QualityParams{Bins: latentBins, Latent: l}).Validate(); err != nil {
		t.Fatal(err)
	}
	starts := map[int]int{}
	for range reads {
		starts[tailOf(l.qualities(r, latentBins, nil, n, ReadDraw{}))]++
	}
	check := func(what string, got int, p float64) {
		t.Helper()
		if f, sd := float64(got)/reads, math.Sqrt(p*(1-p)/reads); math.Abs(f-p) > 4*sd {
			t.Errorf("%s: %.4f, want %.4f", what, f, p)
		}
	}
	check("tails from cycle 0", starts[0], 0.1)
	check("tails from cycle 10", starts[10], 0.1)
	check("no tail", starts[n], 0.8)
	if len(starts) != 3 {
		t.Errorf("tail starts %v, want 0, 10 and none", starts)
	}

	lp := &LatentPair{Chol: [10]float64{1, 0, 1, 0, 0, 1, 0, 0, 0, 1}, Tails: true}
	pp := PairParams{Latent: lp}
	l1, l2 := mate(0.1), mate(0.3)
	var both, only1, only2 int
	for range reads {
		d := pp.Draw(r, false)
		f1 := tailOf(l1.qualities(r, latentBins, nil, n, d[0])) < n
		f2 := tailOf(l2.qualities(r, latentBins, nil, n, d[1])) < n
		switch {
		case f1 && f2:
			both++
		case f1:
			only1++
		case f2:
			only2++
		}
	}
	check("pairs failed in both", both, 0.1)
	check("pairs failed in read 2 only", only2, 0.2)
	if only1 != 0 {
		t.Errorf("%d pairs failed in read 1 only, want none", only1)
	}
	// a profile's pair shares the tail uniform exactly when a mate fails
	for _, p := range latentProfiles() {
		c := *p
		lp := *c.Pairs.Latent
		lp.Tails = !lp.Tails
		c.Pairs.Latent = &lp
		if err := c.Validate(); err == nil || !strings.Contains(err.Error(), "tails") {
			t.Errorf("%s with the pair's Tails %t: %v", p.Name, lp.Tails, err)
		}
	}
}

// A read of level g below Φ⁻¹(TopCap) never writes the top value: with z
// white noise independent of g and a quarter of z at each value, a read
// at g = -0.6 (below Φ⁻¹(0.3) = -0.524) has Q37 where z gives Q42 (1/2
// of its calls) and no Q42, one at g = -0.4 its quarters; at a cycle that
// does not write Q37 a capped read's Q42 is Q22, the highest value below
// it that the cycle writes.
func TestLatentTopCap(t *testing.T) {
	l := latentFixture(latentBins, []float64{0.25, 0.25, 0.25, 0.25}, 20)
	l.TopCap = 0.3
	q1, q4 := normalQuantile(0.25), normalQuantile(0.75)
	l.Thresholds[19] = []float64{q1, q4, q4} // Q37 never: Q22 to 0.75
	if err := (&QualityParams{Bins: latentBins, Latent: l}).Validate(); err != nil {
		t.Fatal(err)
	}
	r := rand.New(rand.NewPCG(39, 8))
	const reads = 20000
	for _, c := range []struct {
		g          float64
		q37, q42   float64
		q22At19    float64
		q42At19Any bool
	}{
		{-0.6, 0.5, 0, 0.75, false},
		{-0.4, 0.25, 0.25, 0.5, true},
	} {
		var n37, n42, n, at19 int
		any19 := false
		for range reads {
			q := l.qualities(r, latentBins, nil, 20, ReadDraw{Latent: [2]float64{c.g, 0}, HasLatent: true})
			for _, v := range q[:19] {
				n++
				switch v {
				case 37:
					n37++
				case 42:
					n42++
				}
			}
			if q[19] == 22 {
				at19++
			}
			if q[19] == 42 {
				any19 = true
			}
		}
		for _, x := range []struct {
			what      string
			got, want float64
			total     int
		}{
			{"Q37", float64(n37) / float64(n), c.q37, n},
			{"Q42", float64(n42) / float64(n), c.q42, n},
			{"cycle 20 Q22", float64(at19) / reads, c.q22At19, reads},
		} {
			// the cycles of a read are independent here (no level, AR or slope)
			if sd := math.Sqrt(x.want*(1-x.want)/float64(x.total)) + 1e-9; math.Abs(x.got-x.want) > 4*sd {
				t.Errorf("g %v: %s %.4f, want %.4f", c.g, x.what, x.got, x.want)
			}
		}
		if any19 != c.q42At19Any {
			t.Errorf("g %v: Q42 at cycle 20 %t, want %t", c.g, any19, c.q42At19Any)
		}
	}
}

// Validate rejects latent models that do not fit their bins.
func TestLatentValidate(t *testing.T) {
	good := func() QualityParams {
		return QualityParams{Bins: latentBins, Latent: latentFixture(latentBins, []float64{0.1, 0.2, 0.3, 0.4}, 3)}
	}
	if err := good().Validate(); err != nil {
		t.Fatalf("valid model: %v", err)
	}
	for name, edit := range map[string]func(p *QualityParams){
		"thresholds":   func(p *QualityParams) { p.Latent.Thresholds[1] = []float64{0, 1} },
		"decreasing":   func(p *QualityParams) { p.Latent.Thresholds[1] = []float64{1, 0, 2} },
		"copy no-call": func(p *QualityParams) { p.Latent.Copy[0] = 0.1 },
		"copy 1":       func(p *QualityParams) { p.Latent.Copy[2] = 1 },
		"GC shifts":    func(p *QualityParams) { p.Latent.GCShift = make([]float64, 10) },
		"GC shift NaN": func(p *QualityParams) {
			p.Latent.GCShift = make([]float64, LatentGCBins)
			p.Latent.GCShift[3] = math.NaN()
		},
		"top cap":        func(p *QualityParams) { p.Latent.TopCap = 1 },
		"tail rate":      func(p *QualityParams) { p.Latent.TailRate = 0.1 },
		"tail starts":    func(p *QualityParams) { p.Latent.TailStart = []float64{1} },
		"tail start sum": func(p *QualityParams) { p.Latent.TailRate, p.Latent.TailStart = 0.1, []float64{0.5, 0.9} },
		"tail start order": func(p *QualityParams) {
			p.Latent.TailRate, p.Latent.TailStart = 0.1, []float64{0.6, 0.5, 1}
		},
		"AR":             func(p *QualityParams) { p.Latent.AR = 1 },
		"level":          func(p *QualityParams) { p.Latent.Level = []float64{1, 0} },
		"context":        func(p *QualityParams) { p.Latent.Context = make([]float64, 256) },
		"classes too":    func(p *QualityParams) { p.Classes = []ReadClass{{Weight: 1}} },
		"no-call":        func(p *QualityParams) { p.Latent.NoCall = nil },
		"no-call rate 1": func(p *QualityParams) { p.Latent.NoCall = []float64{1} },
	} {
		p := good()
		edit(&p)
		if err := p.Validate(); err == nil || !strings.Contains(err.Error(), "latent") {
			t.Errorf("%s: %v", name, err)
		}
	}
}

// The level is U interpolated on its grid and extended linearly.
func TestLatentLevel(t *testing.T) {
	l := &LatentQuality{Level: []float64{-2, 0, 1}}
	for g, want := range map[float64]float64{-4: -2, -3.875: -1, -3.75: 0, -3.625: 0.5, -3.5: 1, -3.25: 2, -5: -10} {
		if got := l.level(g); math.Abs(got-want) > 1e-12 {
			t.Errorf("U(%g) = %g, want %g", g, got, want)
		}
	}
}
