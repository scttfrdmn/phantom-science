//go:build !release

package illumina

import (
	"fmt"
	"math"
	"math/rand/v2"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"
)

// A cycle is governed by the longest A/T run that ended before it (the
// latest of equals), else by the run it is inside, else by the read's
// first run, before it; C/G runs, runs shorter than Lengths[0] and N do
// not count, and a cycle further before the first run than Offsets[0] has
// no effect.
func TestHomopolymerEffect_Slots(t *testing.T) {
	h := &HomopolymerEffect{Lengths: []int{8, 12}, Offsets: []int{-3, 0, 1, 4}}
	// 0-4 ACGCA, 5-14 TTTTTTTTTT (10), 15-17 GCG, 18-31 A×14, 32-35 CGCG,
	// 36-45 tttttttttt (10, lowercase), 46-55 GGGGGGGGGG (C/G), 56-60 ANAAA.
	seq := []byte("ACGCA" + strings.Repeat("T", 10) + "GCG" + strings.Repeat("A", 14) + "CGCG" + strings.Repeat("t", 10) + strings.Repeat("G", 10) + "ANAAA")
	got := h.slots(seq)
	const no = 4
	want := make([]int, len(seq))
	for c := range want {
		switch {
		case c < 2:
			want[c] = -1 // 5 and 4 before the first run
		case c < 5:
			want[c] = 0*no + 0 // before the first run (length bin 0), offsets -3..-1
		case c < 15:
			want[c] = 0*no + 1 // inside the first run
		case c < 18:
			// after the first run (offsets 1..3): bin 2
			want[c] = 0*no + 2
		case c < 32:
			// inside the second run: still after the first (governed by
			// the longest that ended), offsets 4..17
			want[c] = 0*no + 3
		default:
			// after the second, longer run (length bin 1): offsets 1-3,
			// then 4+; the later run of 10 does not take over
			if c-32+1 <= 3 {
				want[c] = 1*no + 2
			} else {
				want[c] = 1*no + 3
			}
		}
	}
	for c := range seq {
		if got[c] != want[c] {
			t.Errorf("cycle %d (%c): slot %d, want %d", c, seq[c], got[c], want[c])
		}
	}
	if s := h.slots([]byte("ACGT" + strings.Repeat("C", 20) + "ACGT")); slices.Max(s) != -1 {
		t.Errorf("a C run has slots %v", s)
	}
	// Equal runs: the latest governs.
	eq := h.slots([]byte(strings.Repeat("A", 8) + "CG" + strings.Repeat("T", 8) + "CGC"))
	if eq[18] != 0*no+2 || eq[20] != 0*no+2 {
		t.Errorf("after two equal runs: slots %v", eq[16:])
	}
}

// The expected addition at a cycle counts each run start once per offset
// before it, min(L, cycle + 1) times inside it and once per offset after
// it that the read reaches.
func TestHomopolymerEffect_Expected(t *testing.T) {
	const a, b, c, r1, r2 = 0.01, 0.02, 0.05, 1e-4, 3e-5
	h := &HomopolymerEffect{Lengths: []int{8, 9}, Offsets: []int{-2, 0, 1},
		Add:  [][][]float64{{{a}, {b}, {c}}, {{2 * a}, {2 * b}, {2 * c}}},
		Rate: []float64{r1, r2}}
	for _, x := range []int{0, 5, 7, 8, 9, 100, 5000} {
		xc := min(x, expCycles-1)
		want := r1*(2*a+float64(min(8, xc+1))*b+float64(max(0, xc+1-8))*c) +
			r2*(2*2*a+float64(min(9, xc+1))*2*b+float64(max(0, xc+1-9))*2*c)
		if got := h.expected(x)[0]; math.Abs(got-want) > 1e-12 {
			t.Errorf("cycle %d: expected addition %g, want %g", x, got, want)
		}
	}
}

// hpParams is DRR394916's read 1 without stickiness or channels, with a
// homopolymer effect adding add to both lower bins after a run of 10 or
// more, and nothing before or inside it.
func hpParams(add float64) QualityParams {
	p := profileDRR394916.Read1.WithoutChannels().WithoutGCQuality()
	p.Stick = make([]float64, len(p.Stick))
	none := []float64{0, 0}
	p.Homopolymer = &HomopolymerEffect{Lengths: []int{10}, Offsets: []int{-5, 0, 1},
		Add: [][][]float64{{none, none, {add, add / 2}}}, Rate: []float64{2e-4}}
	return p
}

// withClasses returns p with the classes of p's classes for reads with its
// homopolymer effect: weights w, each class's multipliers times scale.
func withClasses(p QualityParams, w []float64, scale float64) QualityParams {
	o := p.Homopolymer
	h := &HomopolymerEffect{Lengths: o.Lengths, Offsets: o.Offsets, Add: o.Add, Rate: o.Rate,
		Strength: o.Strength, Stick: o.Stick, Weight: w}
	for _, k := range p.Classes {
		h.Mult = append(h.Mult, []float64{k.Mult[0] * scale, k.Mult[1] * scale})
	}
	p.Homopolymer = h
	return p
}

// A cycle after a run gets the addition on top of each class's
// probabilities, the same for every class; every cycle, with a run or not,
// loses the expected addition times the class's multiplier and context
// factor (so reads of human composition keep their per-cycle fractions).
func TestQualities_HomopolymerAdds(t *testing.T) {
	loadReadCells(t)
	const add = 0.2
	p := hpParams(add)
	if err := p.Validate(); err != nil {
		t.Fatal(err)
	}
	base := p.WithoutHomopolymer()
	r := rand.New(rand.NewPCG(4, 4))
	var withRun, noRun []byte
	for { // human bases without a run of their own
		pre, post := humanBasesMate(r, 40, 0), humanBasesMate(r, 91, 0)
		withRun = slices.Concat(pre, []byte(strings.Repeat("T", 20)), post)
		noRun = slices.Concat(pre, []byte("CTACTTGATTCAGTTTACGC"), post)
		if slices.Max(p.Homopolymer.slots(noRun)) == -1 {
			break
		}
	}
	tested := 0
	for c := 64; c < len(withRun); c++ { // after the run (it ends at cycle 60), same contexts
		g, n, b := p.TargetFor(withRun, c), p.TargetFor(noRun, c), base.TargetFor(noRun, c)
		e := p.Homopolymer.expected(c)
		if clipped(p, withRun, c) {
			continue // a class's low calls at maxLow, scaled down
		}
		tested++
		for i, a := range []float64{add, add / 2} {
			if d := g[1+i] - n[1+i]; math.Abs(d-a) > 1e-12 {
				t.Errorf("cycle %d: Q%d %.6f above the read without a run, want %.6f", c, p.Bins[1+i], d, a)
			}
			// the expected addition times the classes' mean multiplier and
			// context factor
			want := 0.0
			w := 0.0
			for _, k := range p.Classes {
				f := 1.0
				if k.Context != nil {
					f = k.Context.at(contextAt(noRun, c))[i]
				}
				want += k.Weight * k.Mult[i] * f * e[i]
				w += k.Weight
			}
			if d := b[1+i] - n[1+i]; math.Abs(d-want/w) > 1e-12 {
				t.Errorf("cycle %d: Q%d %.6g lower than without the effect, want %.6g", c, p.Bins[1+i], d, want/w)
			}
		}
	}
	if tested < 40 {
		t.Errorf("%d cycles tested", tested)
	}
	// Before the run's offsets (5 cycles), only the expected addition.
	for c := 10; c < 35; c++ {
		if g, n := p.TargetFor(withRun, c), p.TargetFor(noRun, c); !slices.Equal(g, n) {
			t.Errorf("cycle %d, before the run: %v, without it %v", c, g, n)
		}
	}
}

// clipped reports whether a class's lower-bin probabilities at cycle c of
// seq reach maxLow (and are scaled down to it).
func clipped(p QualityParams, seq []byte, c int) bool {
	nl := len(p.Bins) - 2
	m := make([]float64, nl)
	j := 0
	p.means(m, c, len(seq), &j)
	p.Homopolymer.lower(m, c, nil)
	var add []float64
	if sl := p.Homopolymer.slots(seq)[c]; sl >= 0 {
		add = p.Homopolymer.add(sl)
	}
	for _, k := range p.Classes {
		s := 0.0
		for b := range nl {
			f := 1.0
			if k.Context != nil {
				f = k.Context.at(contextAt(seq, c))[b]
			}
			s += k.Mult[b] * m[b] * f
			if add != nil {
				s += add[b]
			}
		}
		if s >= maxLow {
			return true
		}
	}
	return false
}

func TestQualityParams_ValidateHomopolymer(t *testing.T) {
	for name, mut := range map[string]func(h *HomopolymerEffect){
		"no lengths":        func(h *HomopolymerEffect) { h.Lengths = nil },
		"lengths unordered": func(h *HomopolymerEffect) { h.Lengths = []int{10, 10} },
		"offsets unordered": func(h *HomopolymerEffect) { h.Offsets = []int{-5, 1, 0} },
		"length bins":       func(h *HomopolymerEffect) { h.Add = append(h.Add, h.Add[0]) },
		"offset bins":       func(h *HomopolymerEffect) { h.Add[0] = h.Add[0][:2] },
		"lower bins":        func(h *HomopolymerEffect) { h.Add[0][2] = []float64{0.1} },
		"negative":          func(h *HomopolymerEffect) { h.Add[0][2] = []float64{-0.1, 0} },
		"NaN":               func(h *HomopolymerEffect) { h.Add[0][2] = []float64{math.NaN(), 0} },
		"over maxLow":       func(h *HomopolymerEffect) { h.Add[0][2] = []float64{0.6, 0.6} },
		"no rates":          func(h *HomopolymerEffect) { h.Rate = nil },
		"negative rate":     func(h *HomopolymerEffect) { h.Rate = []float64{-1} },
		"strength bins":     func(h *HomopolymerEffect) { h.Strength = [][]float64{{1}, {1}} },
		"no strengths":      func(h *HomopolymerEffect) { h.Strength = [][]float64{{}} },
		"strength mean":     func(h *HomopolymerEffect) { h.Strength = [][]float64{{0.5, 1}} },
		"strength order":    func(h *HomopolymerEffect) { h.Strength = [][]float64{{1.5, 0.5}} },
		"strength negative": func(h *HomopolymerEffect) { h.Strength = [][]float64{{-1, 3}} },
		"stick bins":        func(h *HomopolymerEffect) { h.Stick = []float64{0.1} },
		"stick 1":           func(h *HomopolymerEffect) { h.Stick = []float64{0.1, 1} },
		"class count":       func(h *HomopolymerEffect) { h.Weight, h.Mult = h.Weight[1:], h.Mult[1:] },
		"class weights":     func(h *HomopolymerEffect) { h.Weight[0] += 0.1 },
		"class mults":       func(h *HomopolymerEffect) { h.Mult[2] = []float64{1} },
		"class negative":    func(h *HomopolymerEffect) { h.Mult[2] = []float64{-1, 1} },
		"weights only":      func(h *HomopolymerEffect) { h.Mult = nil },
		"run class count":   func(h *HomopolymerEffect) { h.RunWeight = h.Weight[1:] },
		"run class weights": func(h *HomopolymerEffect) { h.RunWeight = slices.Clone(h.Weight); h.RunWeight[0] += 0.1 },
		"run without free":  func(h *HomopolymerEffect) { h.RunWeight, h.Weight, h.Mult = h.Weight, nil, nil },
	} {
		p := hpParams(0.1)
		w := make([]float64, len(p.Classes))
		for i, k := range p.Classes {
			w[i] = k.Weight
		}
		p = withClasses(p, w, 1)
		mut(p.Homopolymer)
		if p.Validate() == nil {
			t.Errorf("%s: accepted", name)
		}
	}
	p := hpParams(0.1)
	p.Homopolymer.Strength, p.Homopolymer.Stick = [][]float64{{0, 0.5, 2.5}}, []float64{0.2, 0.1}
	if err := p.Validate(); err != nil {
		t.Error(err)
	}
}

// A read with a run draws one strength, which multiplies its additions:
// with strengths 0 and 2 half the reads lose nothing after the run and
// half twice the addition, so the cycles' mean is unchanged. A read
// without a run draws nothing.
func TestQualities_HomopolymerStrength(t *testing.T) {
	loadReadCells(t)
	const add, reads = 0.15, 6000
	p := hpParams(add)
	q := hpParams(add)
	q.Homopolymer.Strength = [][]float64{{0, 2}}
	if err := q.Validate(); err != nil {
		t.Fatal(err)
	}
	r := rand.New(rand.NewPCG(7, 7))
	var withRun, noRun []byte
	for {
		pre, post := humanBasesMate(r, 40, 0), humanBasesMate(r, 91, 0)
		withRun = slices.Concat(pre, []byte(strings.Repeat("A", 20)), post)
		noRun = slices.Concat(pre, []byte("CTACTTGATTCAGTTTACGC"), post)
		if slices.Max(p.Homopolymer.slots(noRun)) == -1 && slices.Max(p.Homopolymer.slots(withRun[:40])) == -1 {
			break
		}
	}
	for i := range 20 {
		a := p.QualitiesForClass(rand.New(rand.NewPCG(uint64(i), 3)), noRun, 1)
		b := q.QualitiesForClass(rand.New(rand.NewPCG(uint64(i), 3)), noRun, 1)
		if string(a) != string(b) {
			t.Fatal("a read without a run draws a strength")
		}
	}
	// Q11 calls in cycles 70-130, per read, of class 1 reads.
	low := func(p QualityParams, seed uint64) (mean float64, counts []int) {
		rr := rand.New(rand.NewPCG(seed, 5))
		for range reads {
			k := 0
			for _, v := range p.QualitiesForClass(rr, withRun, 1)[70:130] {
				k += b2i(v == p.Bins[1])
			}
			counts = append(counts, k)
			mean += float64(k) / reads
		}
		return mean, counts
	}
	m1, _ := low(p, 1)
	m2, counts := low(q, 2)
	if math.Abs(m1-m2) > 4*math.Sqrt(60*0.3/reads)*1.5 {
		t.Errorf("Q11 calls after the run: %.2f with strengths 0 and 2, %.2f without", m2, m1)
	}
	// Strength 0: the class's rate, about 1 in 60 cycles; strength 2:
	// 60 × 0.3 = 18 more.
	few := 0
	for _, k := range counts {
		few += b2i(k < 8)
	}
	if f := float64(few) / reads; math.Abs(f-0.5) > 0.03 {
		t.Errorf("%.3f of reads with few Q11 after the run, want about 0.5", f)
	}
}

// The effect's read classes, when set, are those of reads with a
// sequence: their weights choose the class, their multipliers its levels,
// in the draws and in TargetFor; a read without a sequence keeps the
// profile's classes. The mates' joint class weights for them are
// HomopolymerJoint (WithHomopolymer).
func TestQualities_HomopolymerClasses(t *testing.T) {
	base := hpParams(0)
	nk := len(base.Classes)
	only := make([]float64, nk)
	only[nk-1] = 1 // every read in the poorest class
	p := withClasses(base, only, 0.5)
	if err := p.Validate(); err != nil {
		t.Fatal(err)
	}
	q := base // the poorest class at half its multipliers
	q.Classes = slices.Clone(q.Classes)
	for i := range q.Classes {
		q.Classes[i].Weight = only[i]
		q.Classes[i].Mult = []float64{q.Classes[i].Mult[0] * 0.5, q.Classes[i].Mult[1] * 0.5}
	}
	seq := humanBasesMate(newRand(9), 151, 0)
	for i := range 20 {
		a := p.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 6)), seq)
		b := q.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 6)), seq)
		if string(a) != string(b) {
			t.Fatalf("seed %d: the effect's classes give other qualities than the same classes in the model", i)
		}
		if a, b := p.Qualities(rand.New(rand.NewPCG(uint64(i), 6)), 151), base.Qualities(rand.New(rand.NewPCG(uint64(i), 6)), 151); string(a) != string(b) {
			t.Fatalf("seed %d: a read without a sequence takes the effect's classes", i)
		}
	}
	for c := 0; c < 151; c += 10 {
		if a, b := p.TargetFor(seq, c), q.TargetFor(seq, c); !slices.Equal(a, b) {
			t.Errorf("cycle %d: target %v, with the same classes in the model %v", c, a, b)
		}
	}
	pp := PairParams{Joint: [][]float64{{1, 0}, {0, 0}}}
	pp.HomopolymerJoint[0] = [][]float64{{0, 1}, {0, 0}}
	pp.HomopolymerJoint[2] = [][]float64{{0, 0}, {0, 1}}
	for _, tc := range []struct {
		run1, run2 bool
		k1, k2     int
	}{{false, false, 0, 1}, {true, false, 0, 1}, {false, true, 1, 1}, {true, true, 0, 1}} { // [1] and [3] unset: [0]
		if k1, k2 := pp.WithHomopolymer(tc.run1, tc.run2).Classes(0.5); k1 != tc.k1 || k2 != tc.k2 {
			t.Errorf("WithHomopolymer(%v, %v): classes %d, %d, want %d, %d", tc.run1, tc.run2, k1, k2, tc.k1, tc.k2)
		}
	}
	if k1, k2 := pp.Classes(0.5); k1 != 0 || k2 != 0 || (PairParams{Joint: pp.Joint}).WithHomopolymer(true, true).Joint[0][0] != 1 {
		t.Error("the joint class weights without the effect")
	}
}

// A read with a run of A or T of Lengths[0] or more takes the effect's
// RunWeight, one without its Weight, in the draws and in TargetFor; the
// cycles' base fractions are divided by the mean class level of reads of
// human composition, so that a mix of reads with and without a run at
// the share the run rates give (P = 1 − (1 − ΣRate)^n) has the profile's
// fractions where no addition applies.
func TestQualities_HomopolymerRunClasses(t *testing.T) {
	base := hpParams(0)
	base.Classes = slices.Clone(base.Classes)
	w := make([]float64, len(base.Classes))
	for i := range base.Classes {
		base.Classes[i].Context = nil
		w[i] = base.Classes[i].Weight
	}
	p := withClasses(base, w, 1)
	run := make([]float64, len(w))
	run[len(run)-1] = 1 // every read with a run in the poorest class
	p.Homopolymer.RunWeight = run
	if err := p.Validate(); err != nil {
		t.Fatal(err)
	}
	const n = 151
	free := []byte(strings.Repeat("ACGTTGCA", 19)[:n])
	withRun := slices.Clone(free)
	copy(withRun[n-12:], strings.Repeat("T", 12))
	if p.Homopolymer.HasRun(free) || !p.Homopolymer.HasRun(withRun) || !p.Homopolymer.HasRun([]byte("CCaaaaaaaaaaG")) {
		t.Fatal("HasRun")
	}
	// The draws: reads with a run are all in the poorest class.
	poor := base
	poor.Classes = slices.Clone(base.Classes)
	for i := range poor.Classes {
		poor.Classes[i].Weight = run[i]
	}
	for i := range 20 {
		a := p.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 3)), withRun)
		pa := poor.WithoutHomopolymer()
		pa.Homopolymer = p.Homopolymer
		if b := pa.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 3)), withRun); string(a) != string(b) {
			t.Fatalf("seed %d: a read with a run does not take RunWeight", i)
		}
	}
	// The mix at cycle 20, where neither read has an addition.
	tot := 0.0
	for _, v := range p.Homopolymer.Rate {
		tot += v
	}
	pr := 1 - math.Pow(1-tot, n)
	for _, c := range []int{20, 60, 100} {
		a, b, want := p.TargetFor(free, c), p.TargetFor(withRun, c), base.Target(c, n)
		for i := 1; i < len(want)-1; i++ {
			// the profile's classes average 1 to the 7 digits they are given
			if got := (1-pr)*a[i] + pr*b[i]; math.Abs(got-want[i]) > 1e-6*want[i] {
				t.Errorf("cycle %d: P(Q%d) %.9f in the mix of reads with and without a run, the profile's %.9f", c, p.Bins[i], got, want[i])
			}
		}
		if !(b[1] > 2*a[1]) {
			t.Errorf("cycle %d: P(Q%d) %.4f with a run, %.4f without", c, p.Bins[1], b[1], a[1])
		}
	}
}

// Stick, when set, is the stickiness of the reads with the effect.
func TestQualities_HomopolymerStick(t *testing.T) {
	p := hpParams(0.1)
	p.Homopolymer.Stick = []float64{0.3, 0.2}
	q := hpParams(0.1)
	q.Stick = []float64{0.3, 0.2}
	seq := []byte("ACGT" + strings.Repeat("A", 30) + "CGTTGCAACGGTCATTGCAACGTACGTTGCAACGGTCATTGCAACGTACGTTGCAACGG")
	for i := range 30 {
		a := p.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 4)), seq)
		b := q.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 4)), seq)
		if string(a) != string(b) {
			t.Fatalf("seed %d: %v, with the stickiness set in the model %v", i, a, b)
		}
	}
	if string(p.Qualities(rand.New(rand.NewPCG(1, 4)), 150)) == string(q.Qualities(rand.New(rand.NewPCG(1, 4)), 150)) {
		t.Error("a read without a sequence has the effect's stickiness")
	}
}

func b2i(b bool) int {
	if b {
		return 1
	}
	return 0
}

// WithoutHomopolymer leaves out the effect, and changes nothing else; the
// effect draws nothing from r, so one that adds nothing gives the same
// qualities as none.
func TestQualityParams_WithoutHomopolymer(t *testing.T) {
	p := hpParams(0)
	p.Homopolymer.Rate = []float64{0}
	q := p.WithoutHomopolymer()
	if q.Homopolymer != nil || p.Homopolymer == nil {
		t.Fatal("WithoutHomopolymer")
	}
	seq := []byte("ACGT" + strings.Repeat("A", 30) + "CGTTGCAACGGTCATTGCAACGTACGTTGCAACGGTCATTGCAACGTACGTTGCAACGG")
	for i := range 30 {
		a := p.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 2)), seq)
		b := q.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 2)), seq)
		if string(a) != string(b) {
			t.Fatalf("seed %d: %v, without the effect %v", i, a, b)
		}
	}
}

// hpRoot holds the committed results of scripts/acceptance/illumina_homopolymer.sh.
var hpRoot = filepath.Join(resultsRoot, "homopolymer")

// hpLengthLabels and hpOffsetLabels are the measurement's labels of the
// bins of hpLengths and hpOffsets (fit_homopolymer.py).
var (
	hpLengthLabels = []string{"8-9", "10-11", "12-13", "14-15", "16-19", "20+"}
	hpOffsetLabels = [][2]string{{"before", "6-20"}, {"before", "1-5"}, {"in", "-"}, {"after", "1"}, {"after", "2"},
		{"after", "3-5"}, {"after", "6-10"}, {"after", "11-20"}, {"after", "21-40"}, {"after", "41-80"}, {"after", "81+"}}
)

// Each profile's homopolymer effects are the fit committed in
// homopolymer_fit.tsv (profile_homopolymer.go is generated from it by
// fit_homopolymer.py): the additions of every length and offset bin, the
// run rates, the strengths of every length bin, the stickiness, the read
// classes of reads with the effect (without and with a run) and the mates'
// joint class weights for them (by which mates have a run); a profile not
// fitted has none.
func TestCalibration_HomopolymerIsTheFit(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = hpRoot
	if !slices.Equal(hpLengths, []int{8, 10, 12, 14, 16, 20}) || len(hpOffsets) != len(hpOffsetLabels) {
		t.Fatalf("bins %v, %v: not the measurement's", hpLengths, hpOffsets)
	}
	fits := map[string][]map[string]string{}
	for _, r := range readTSV(t, "homopolymer_fit.tsv") {
		fits[r["profile"]] = append(fits[r["profile"]], r)
	}
	near := func(got, want float64) bool { return math.Abs(got-want) <= 5e-6*math.Max(1, math.Abs(want)) }
	for _, p := range binnedProfiles() {
		rows, ok := fits[p.Name]
		if !ok {
			if p.Read1.Homopolymer != nil || p.Read2.Homopolymer != nil {
				t.Errorf("%s: has homopolymer effects, but no fit", p.Name)
			}
			continue
		}
		cells, rates, strengths, classes, runClasses := map[int]int{}, map[int]int{}, map[int]int{}, map[int]int{}, map[int]int{}
		joint := 0
		for _, r := range rows {
			if r["kind"] == "joint" {
				x := slices.Index([]string{"none", "read1", "read2", "both"}, r["region"])
				i, j := int(num(t, r["length"])), int(num(t, r["offset"]))
				joint++
				if x < 0 {
					t.Fatalf("%s: joint class weights of mates with runs %q", p.Name, r["region"])
				}
				if J := p.Pairs.HomopolymerJoint[x]; i >= len(J) || j >= len(J[i]) || !near(J[i][j], num(t, r["value"])) {
					t.Errorf("%s: joint class weight %d:%d of mates with runs %s not the fit's %s", p.Name, i, j, r["region"], r["value"])
				}
				continue
			}
			mate := int(num(t, r["mate"]))
			h := map[int]*HomopolymerEffect{1: p.Read1.Homopolymer, 2: p.Read2.Homopolymer}[mate]
			if h == nil {
				t.Fatalf("%s read %d: no homopolymer effect", p.Name, mate)
			}
			lower := p.Read1.Bins[1 : len(p.Read1.Bins)-1]
			switch r["kind"] {
			case "strength_var": // the strengths' distribution, given by kind strength
				continue
			case "class":
				k := int(num(t, r["length"]))
				classes[mate]++
				if h.Weight == nil || k >= len(h.Weight) || !near(h.Weight[k], num(t, r["value"])) {
					t.Errorf("%s read %d: class %d weight not the fit's %s", p.Name, mate, k, r["value"])
					continue
				}
				for b, q := range lower {
					if v := num(t, r[fmt.Sprintf("q%d", q)]); !near(h.Mult[k][b], v) {
						t.Errorf("%s read %d class %d: Q%d multiplier %g, fit %g", p.Name, mate, k, q, h.Mult[k][b], v)
					}
				}
				continue
			case "run_class":
				k := int(num(t, r["length"]))
				runClasses[mate]++
				if h.RunWeight == nil || k >= len(h.RunWeight) || !near(h.RunWeight[k], num(t, r["value"])) {
					t.Errorf("%s read %d: run class %d weight not the fit's %s", p.Name, mate, k, r["value"])
				}
				continue
			case "strength":
				l, i := slices.Index(hpLengthLabels, r["length"]), int(num(t, r["offset"]))
				strengths[mate]++
				if l < 0 || h.Strength == nil || i >= len(h.Strength[l]) || !near(h.Strength[l][i], num(t, r["value"])) {
					t.Errorf("%s read %d: strength %d of length bin %s not the fit's %s", p.Name, mate, i, r["length"], r["value"])
				}
				continue
			case "stick":
				for b, q := range lower {
					if v := num(t, r[fmt.Sprintf("q%d", q)]); h.Stick == nil || !near(h.Stick[b], v) {
						t.Errorf("%s read %d: Q%d stickiness %v, fit %g", p.Name, mate, q, h.Stick, v)
					}
				}
				continue
			}
			if r["kind"] == "rate" {
				i := rates[mate]
				rates[mate]++
				if L := h.Lengths[0] + i; r["length"] != strconv.Itoa(L) && r["length"] != strconv.Itoa(L)+"+" {
					t.Errorf("%s read %d: rate %d is of length %s, want %d", p.Name, mate, i, r["length"], L)
				}
				if i >= len(h.Rate) || !near(h.Rate[i], num(t, r["value"])) {
					t.Errorf("%s read %d: run rate %d not the fit's %s", p.Name, mate, i, r["value"])
				}
				continue
			}
			l, o := slices.Index(hpLengthLabels, r["length"]), slices.Index(hpOffsetLabels, [2]string{r["region"], r["offset"]})
			if l < 0 || o < 0 {
				t.Fatalf("%s: bin %s %s %s", p.Name, r["length"], r["region"], r["offset"])
			}
			cells[mate]++
			for b, q := range lower {
				if v := num(t, r[fmt.Sprintf("q%d", q)]); !near(h.Add[l][o][b], v) {
					t.Errorf("%s read %d, %s %s %s: Q%d added %g, fit %g", p.Name, mate, r["length"], r["region"], r["offset"], q, h.Add[l][o][b], v)
				}
			}
		}
		for mate, h := range map[int]*HomopolymerEffect{1: p.Read1.Homopolymer, 2: p.Read2.Homopolymer} {
			ns := 0
			if h.Strength != nil {
				ns = len(h.Strength) * len(h.Strength[0])
			}
			if cells[mate] != len(h.Lengths)*len(h.Offsets) || rates[mate] != len(h.Rate) || strengths[mate] != ns ||
				classes[mate] != len(h.Weight) || runClasses[mate] != len(h.RunWeight) {
				t.Errorf("%s read %d: %d cells, %d rates, %d strengths, %d classes and %d run classes in the fit",
					p.Name, mate, cells[mate], rates[mate], strengths[mate], classes[mate], runClasses[mate])
			}
		}
		if joint != 4*len(p.Read1.Classes)*len(p.Read2.Classes) {
			t.Errorf("%s: %d joint class weights in the fit", p.Name, joint)
		}
	}
}

// The closed loop (scripts/acceptance/illumina_homopolymer.sh): reads
// generated with each profile, measured as its run(s) were, add the run's
// low calls around runs of A or T. In each cell of run length, region and
// offset with 2000 cycles or more in the run and the generated reads, the
// addition to Q11 and to Q25 is within 0.01 of the run's or closer to it
// than the reads generated without the effect; except at read 2's cycles
// 81 or more after a run of 8 or 9, where the poorer classes of reads with
// a run (HomopolymerEffect.RunWeight) add more than the run's loss there,
// which the additions (at least 0) cannot take back: within 0.025 (0.025
// to 0.034 generated, the runs' 0.009 to 0.016). Against the runs no profile
// was fitted to, novaseq6000-pooled's additions are on average within a
// fifth of their distance without the effect, and in each cell within 0.01
// of the run's, closer than without the effect, or no further from it than
// the pooled runs' own (0.01 beyond).
func TestCalibration_HomopolymerClosedLoop(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = hpRoot
	type key struct{ profile, kind, mate, length, region, offset string }
	type cell struct{ mate, length, region, offset string }
	rows := map[key]map[string]string{}
	heldout := map[string]map[cell]map[string]string{}
	for _, r := range readTSV(t, "homopolymer_compare.tsv") {
		if r["kind"] == "heldout" {
			if heldout[r["set"]] == nil {
				heldout[r["set"]] = map[cell]map[string]string{}
			}
			heldout[r["set"]][cell{r["mate"], r["length"], r["region"], r["offset"]}] = r
			continue
		}
		rows[key{r["profile"], r["kind"], r["mate"], r["length"], r["region"], r["offset"]}] = r
	}
	enough := func(rs ...map[string]string) bool {
		for _, r := range rs {
			if num(t, r["cycles"]) < 2000 {
				return false
			}
		}
		return true
	}
	cols := []string{"add_q11", "add_q25"}
	for _, p := range binnedProfiles() {
		if p.Read1.Homopolymer == nil {
			continue
		}
		n := 0
		for k, real := range rows {
			if k.profile != p.Name || k.kind != "real" {
				continue
			}
			g, x := k, k
			g.kind, x.kind = "profile", "none"
			gen, none := rows[g], rows[x]
			if gen == nil || none == nil {
				t.Errorf("%s read %s, %s %s %s: no generated reads", p.Name, k.mate, k.length, k.region, k.offset)
				continue
			}
			if !enough(real, gen) {
				continue
			}
			n++
			late := k.mate == "2" && k.length == "8-9" && k.region == "after" && k.offset == "81+"
			for _, col := range cols {
				r, g, x := num(t, real[col]), num(t, gen[col]), num(t, none[col])
				if late {
					t.Logf("%s read 2, 8-9 after 81+: %s %.4f generated, %.4f without, the run's %.4f", p.Name, col, g, x, r)
					if math.Abs(g-r) > 0.025 {
						t.Errorf("%s read 2, 8-9 after 81+: %s %.4f generated, the run's %.4f", p.Name, col, g, r)
					}
					continue
				}
				if d := math.Abs(g - r); d > 0.01 && d >= math.Abs(x-r) {
					t.Errorf("%s read %s, %s %s %s: %s %.4f generated, %.4f without, the run's %.4f",
						p.Name, k.mate, k.length, k.region, k.offset, col, g, x, r)
				}
			}
		}
		t.Logf("%s: %d cells", p.Name, n)
		if n < 100 {
			t.Errorf("%s: %d cells with 2000 cycles in homopolymer_compare.tsv", p.Name, n)
		}
	}
	if len(heldout) != 3 {
		t.Errorf("%d held-out runs in homopolymer_compare.tsv", len(heldout))
	}
	const pooled = "novaseq6000-pooled"
	for run, cells := range heldout {
		var dg, dx float64
		n := 0
		for c, h := range cells {
			k := key{pooled, "profile", c.mate, c.length, c.region, c.offset}
			gen := rows[k]
			k.kind = "none"
			none := rows[k]
			k.kind = "real"
			real := rows[k]
			if gen == nil || none == nil || real == nil || !enough(h, gen) {
				continue
			}
			n++
			for _, col := range cols {
				v, g, x, r := num(t, h[col]), num(t, gen[col]), num(t, none[col]), num(t, real[col])
				d := math.Abs(g - v)
				dg, dx = dg+d, dx+math.Abs(x-v)
				if d > 0.01 && d >= math.Abs(x-v) && d > math.Abs(r-v)+0.01 {
					t.Errorf("%s read %s, %s %s %s: %s %.4f generated, %.4f without, the pooled runs' %.4f, the run's %.4f",
						run, c.mate, c.length, c.region, c.offset, col, g, x, r, v)
				}
			}
		}
		t.Logf("%s: %d cells, mean distance %.4f generated, %.4f without", run, n, dg/float64(2*n), dx/float64(2*n))
		if n < 100 || dg > 0.2*dx {
			t.Errorf("%s: %d cells, mean distance %.4f generated, %.4f without the effect", run, n, dg/float64(2*n), dx/float64(2*n))
		}
	}
}

// The reads (homopolymer_reads_compare.tsv) generated with each profile's
// homopolymer effect against its run(s), by mate, as the reads generated
// without it: the mean quality no further from the run's than 0.02 beyond
// theirs; the per-cycle fractions of the lower bins (mean absolute
// difference from the run's) no further than 0.0005 beyond; the share of
// adjacent cycles that stay in each lower bin within 0.004 of the run's
// (the effect's stickiness); the distribution of a read's low calls
// (largest difference of the cumulative fractions from the run's) no
// further than 0.002 beyond; and the variance of each read's strength of
// the effect, by run length, within a quarter of the run's (0.05 beyond).
// The mates' coupling, the correlation of their calls below Q30 and below
// Q20, is within 0.02 of the run's over the pairs without a run of A or T
// (the effect's joint class weights are fitted to those; 0.05 to 0.16
// below it without the effect) and within 0.04 over all pairs (the loss of
// a mate with a run is its own, and the share of such mates that take
// their class apart from their mate's is the least the class weights
// allow; without the effect, whose classes are fitted to all pairs,
// within 0.03). The
// runs no profile was fitted to are logged against the pooled runs: how
// far one run is from another.
func TestCalibration_HomopolymerReads(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = hpRoot
	type key struct{ profile, kind, mate, statistic, key string }
	rows := map[key]float64{}
	for _, r := range readTSV(t, "homopolymer_reads_compare.tsv") {
		k := r["key"]
		if r["statistic"] == "lowcount_cdf" { // the key is where the difference is largest
			k = ""
		}
		if r["kind"] == "heldout" {
			t.Logf("%s read %s against the pooled runs: %s %s %s", r["set"], r["mate"], r["statistic"], r["key"], r["value"])
			continue
		}
		rows[key{r["profile"], r["kind"], r["mate"], r["statistic"], k}] = num(t, r["value"])
	}
	for _, p := range binnedProfiles() {
		if p.Read1.Homopolymer == nil {
			continue
		}
		for _, mate := range []string{"1", "2"} {
			get := func(kind, stat, k string) float64 {
				v, ok := rows[key{p.Name, kind, mate, stat, k}]
				if !ok {
					t.Errorf("%s read %s: no %s %s %s in homopolymer_reads_compare.tsv", p.Name, mate, kind, stat, k)
				}
				return v
			}
			check := func(stat, k string, ok func(r, g, x float64) bool) {
				r, g, x := get("real", stat, k), get("profile", stat, k), get("none", stat, k)
				t.Logf("%s read %s: %s %s run %.4f, generated %.4f, without %.4f", p.Name, mate, stat, k, r, g, x)
				if !ok(r, g, x) {
					t.Errorf("%s read %s: %s %s %.4f generated, %.4f without the effect, the run's %.4f", p.Name, mate, stat, k, g, x, r)
				}
			}
			check("mean_q", "", func(r, g, x float64) bool { return math.Abs(g-r) <= math.Abs(x-r)+0.02 })
			check("lowcount_cdf", "", func(r, g, x float64) bool { return g <= x+0.002 })
			for _, q := range p.Read1.Bins[1 : len(p.Read1.Bins)-1] {
				b := fmt.Sprintf("Q%d", q)
				check("cycle_mad", b, func(r, g, x float64) bool { return g <= x+0.0005 })
				check("same", b, func(r, g, x float64) bool { return math.Abs(g-r) <= 0.004 })
			}
			for _, l := range hpLengthLabels {
				check("strength_var", l, func(r, g, x float64) bool { return math.Abs(g-r) <= 0.25*math.Abs(r)+0.05 })
			}
		}
		for _, k := range []string{"Q30_all", "Q20_all", "Q30_free", "Q20_free"} {
			r, ok1 := rows[key{p.Name, "real", "pair", "mate_corr", k}]
			g, ok2 := rows[key{p.Name, "profile", "pair", "mate_corr", k}]
			x, ok3 := rows[key{p.Name, "none", "pair", "mate_corr", k}]
			t.Logf("%s: mates' correlation %s run %.4f, generated %.4f, without %.4f", p.Name, k, r, g, x)
			tol := 0.02
			if strings.HasSuffix(k, "_all") {
				tol = 0.04
			}
			if !ok1 || !ok2 || !ok3 || math.Abs(g-r) > tol {
				t.Errorf("%s: mates' correlation %s %.4f generated, %.4f without the effect, the run's %.4f", p.Name, k, g, x, r)
			}
		}
	}
}
