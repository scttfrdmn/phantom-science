//go:build !release

package illumina

import (
	"math"
	"math/rand/v2"
	"path/filepath"
	"slices"
	"strings"
	"testing"
)

// gcParams returns hpParams(0) with run-free classes of the profile's
// weights and a GC quality effect of three bins (below 0.3, 0.3 to 0.6,
// 0.6 or more) whose weights are those, all in the best class, and all in
// the poorest.
func gcParams() QualityParams {
	base := hpParams(0)
	w := make([]float64, len(base.Classes))
	for i, k := range base.Classes {
		w[i] = k.Weight
	}
	p := withClasses(base, w, 1)
	best, poor := make([]float64, len(w)), make([]float64, len(w))
	best[0], poor[len(poor)-1] = 1, 1
	p.GCQuality = &GCQuality{Edges: []float64{0, 0.3, 0.6}, Weight: [][]float64{w, best, poor}}
	return p
}

func TestGCQuality_Bin(t *testing.T) {
	g := &GCQuality{Edges: []float64{0, 0.15, 0.2, 0.75}}
	for _, c := range []struct {
		seq  string
		want int
	}{
		{"", -1}, {"NNNN", -1}, {"AAAA", 0}, {"gcgc", 3}, {"GCGCGCGCGCGCGCGCGCGC", 3},
		// 3 of 20 is 0.15 exactly: the bin it is the lower edge of
		{"GGGAAAAAAAAAAAAAAAAA", 1}, {"GGAAAAAAAAAAAAAAAAAA", 0},
		// N is not counted: 3 G of 20 A/C/G/T
		{"GGGAAAAAAAAAAAAAAAAANNNN", 1},
		{"GGGGAAAAAAAAAAAAAAAA", 2}, {"GCGCGCAAAA", 2}, {"GCGCGCGCAA", 3},
	} {
		if got := g.Bin([]byte(c.seq)); got != c.want {
			t.Errorf("Bin(%q) = %d, want %d", c.seq, got, c.want)
		}
	}
}

func TestGCQuality_Validate(t *testing.T) {
	if err := gcParams().Validate(); err != nil {
		t.Fatal(err)
	}
	for name, change := range map[string]func(*QualityParams){
		"no homopolymer effect": func(p *QualityParams) { p.Homopolymer = nil },
		"no homopolymer classes": func(p *QualityParams) {
			h := p.Homopolymer
			p.Homopolymer = &HomopolymerEffect{Lengths: h.Lengths, Offsets: h.Offsets, Add: h.Add, Rate: h.Rate}
		},
		"first edge not 0":     func(p *QualityParams) { p.GCQuality.Edges = []float64{0.1, 0.3, 0.6} },
		"edges not increasing": func(p *QualityParams) { p.GCQuality.Edges = []float64{0, 0.6, 0.3} },
		"edge 1":               func(p *QualityParams) { p.GCQuality.Edges = []float64{0, 0.3, 1} },
		"a bin's weights missing": func(p *QualityParams) {
			p.GCQuality.Weight = p.GCQuality.Weight[:2]
		},
		"too few weights": func(p *QualityParams) {
			p.GCQuality.Weight = [][]float64{p.GCQuality.Weight[0], {1}, p.GCQuality.Weight[2]}
		},
		"weights not summing to 1": func(p *QualityParams) {
			w := slices.Clone(p.GCQuality.Weight[1])
			w[1] = 0.5
			p.GCQuality.Weight = [][]float64{p.GCQuality.Weight[0], w, p.GCQuality.Weight[2]}
		},
		"negative weight": func(p *QualityParams) {
			w := slices.Clone(p.GCQuality.Weight[1])
			w[0], w[1] = 1.5, -0.5
			p.GCQuality.Weight = [][]float64{p.GCQuality.Weight[0], w, p.GCQuality.Weight[2]}
		},
	} {
		p := gcParams()
		g := *p.GCQuality
		p.GCQuality = &g
		change(&p)
		if err := p.Validate(); err == nil {
			t.Errorf("%s: accepted", name)
		}
	}
	// WithoutHomopolymer takes the GC quality effect too: it weights the
	// homopolymer effect's classes.
	if q := gcParams().WithoutHomopolymer(); q.GCQuality != nil || q.Validate() != nil {
		t.Error("WithoutHomopolymer keeps the GC quality effect")
	}
}

// A read without a run takes its GC bin's class weights, drawing the same
// values from r as without the effect (one for the class): with every
// bin's weights those of the homopolymer classes the output is the same
// as without the effect, and with a bin all in one class the read is drawn
// as that class's. A read with a run keeps RunWeight, and TargetFor
// follows the bin's weights.
func TestQualities_GCQualityWeights(t *testing.T) {
	p := gcParams()
	none := p.WithoutGCQuality()
	same := p
	same.GCQuality = &GCQuality{Edges: p.GCQuality.Edges, Weight: [][]float64{p.Homopolymer.Weight, p.Homopolymer.Weight, p.Homopolymer.Weight}}
	const n = 151
	mid := []byte(strings.Repeat("ACGTTGCA", 20)[:n])  // GC 0.5
	rich := []byte(strings.Repeat("GCCGAGCT", 20)[:n]) // GC 0.75
	poor := []byte(strings.Repeat("ATTACGTA", 20)[:n]) // GC 0.25
	withRun := slices.Clone(rich)
	copy(withRun[60:], strings.Repeat("A", 12))
	if p.GCQuality.Bin(mid) != 1 || p.GCQuality.Bin(rich) != 2 || p.GCQuality.Bin(poor) != 0 || !p.Homopolymer.HasRun(withRun) {
		t.Fatal("test reads")
	}
	class := func(q QualityParams, k int) QualityParams {
		q.Homopolymer = &HomopolymerEffect{Lengths: q.Homopolymer.Lengths, Offsets: q.Homopolymer.Offsets,
			Add: q.Homopolymer.Add, Rate: q.Homopolymer.Rate, Mult: q.Homopolymer.Mult, Weight: make([]float64, len(q.Classes))}
		q.Homopolymer.Weight[k] = 1
		q.GCQuality = nil
		return q
	}
	for i := range 30 {
		seed := func() *rand.Rand { return rand.New(rand.NewPCG(uint64(i), 9)) }
		for _, seq := range [][]byte{mid, rich, poor, withRun} {
			if a, b := same.QualitiesFor(seed(), seq), none.QualitiesFor(seed(), seq); string(a) != string(b) {
				t.Fatalf("seed %d: bins of the homopolymer classes' weights change the output", i)
			}
		}
		if a, b := p.QualitiesFor(seed(), mid), class(p, 0).QualitiesFor(seed(), mid); string(a) != string(b) {
			t.Errorf("seed %d: a read of GC 0.5 is not drawn in the best class", i)
		}
		if a, b := p.QualitiesFor(seed(), rich), class(p, len(p.Classes)-1).QualitiesFor(seed(), rich); string(a) != string(b) {
			t.Errorf("seed %d: a read of GC 0.75 is not drawn in the poorest class", i)
		}
		if a, b := p.QualitiesFor(seed(), poor), none.QualitiesFor(seed(), poor); string(a) != string(b) {
			t.Errorf("seed %d: a read of GC 0.25 does not take the homopolymer classes' weights", i)
		}
		if a, b := p.QualitiesFor(seed(), withRun), none.QualitiesFor(seed(), withRun); string(a) != string(b) {
			t.Errorf("seed %d: a read with a run does not keep RunWeight (Weight)", i)
		}
	}
	for _, c := range []int{10, 70, 140} {
		a, b := p.TargetFor(rich, c), class(p, len(p.Classes)-1).TargetFor(rich, c)
		for i := range a {
			if math.Abs(a[i]-b[i]) > 1e-12 {
				t.Errorf("cycle %d: TargetFor of a GC-rich read %v, the poorest class's %v", c, a, b)
				break
			}
		}
	}
}

// With independent mates, the joint class weights tilted by both mates'
// factors are the outer product of their bins' weights; a mate with a run
// is not tilted, and a pair neither mate of which has a bin (no A/C/G/T)
// keeps the joint of its run status.
func TestGCPairs_Tilt(t *testing.T) {
	q1, q2 := gcParams(), gcParams()
	w1, w2 := q1.Homopolymer.Weight, q2.Homopolymer.Weight
	K := len(w1)
	indep := make([][]float64, K)
	for i := range indep {
		indep[i] = make([]float64, K)
		for j := range indep[i] {
			indep[i][j] = w1[i] * w2[j]
		}
	}
	pp := PairParams{Joint: indep}
	pp.HomopolymerJoint[0] = indep
	if (PairParams{}).WithGCQuality(q1, q2) != nil || pp.WithGCQuality(q1.WithoutGCQuality(), q2) != nil {
		t.Fatal("GC pairs without coupled mates or without both mates' effects")
	}
	gp := pp.WithGCQuality(q1, q2)
	// two GC bins of q1's GC quality effect, and a run
	mid := []byte(strings.Repeat("ACGTTGCA", 19))
	rich := []byte(strings.Repeat("GCCGAGCT", 19))
	run := slices.Clone(mid)
	copy(run[40:], strings.Repeat("T", 12))
	for _, c := range []struct {
		name       string
		s1, s2     []byte
		want1, wa2 []float64
	}{
		{"mid, rich", mid, rich, q1.GCQuality.Weight[1], q2.GCQuality.Weight[2]},
		{"rich, mid", rich, mid, q1.GCQuality.Weight[2], q2.GCQuality.Weight[1]},
		{"run, rich", run, rich, w1, q2.GCQuality.Weight[2]},
		{"N, N", []byte("NNNN"), []byte("NNNN"), w1, w2},
	} {
		j := gp.For(c.s1, c.s2).Joint
		for a := range K {
			for b := range K {
				// (the profile's weights sum to 1 to the 7 digits they are given)
				if want := c.want1[a] * c.wa2[b]; math.Abs(j[a][b]-want) > 1e-6*want+1e-12 {
					t.Fatalf("%s: joint [%d][%d] %v, want %v", c.name, a, b, j[a][b], want)
				}
			}
		}
	}
}

// gqRoot holds the committed results of scripts/acceptance/illumina_gcquality.sh.
var gqRoot = filepath.Join(resultsRoot, "gcquality")

// Each profile's GC quality effects are the fit committed in
// gcquality_fit.tsv (profile_gcquality.go is generated from it by
// fit_gcquality.py): the class weights of every GC bin of each mate, which
// average, over the GC distribution of the reads without a run generated
// without the effect, to the homopolymer effect's Weight (the fit's base);
// a profile not fitted has none.
func TestCalibration_GCQualityIsTheFit(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = gqRoot
	if !slices.Equal(gqEdges, []float64{0, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75}) {
		t.Fatalf("GC bins %v: not the measurement's", gqEdges)
	}
	type key struct{ profile, mate string }
	weights, shares, bases := map[key][][]float64{}, map[key][]float64{}, map[key][]float64{}
	for _, r := range readTSV(t, "gcquality_fit.tsv") {
		k := key{r["profile"], r["mate"]}
		switch r["kind"] {
		case "weight":
			g, c := int(num(t, r["gc_bin"])), int(num(t, r["class"]))
			for len(weights[k]) <= g {
				weights[k] = append(weights[k], nil)
			}
			for len(weights[k][g]) <= c {
				weights[k][g] = append(weights[k][g], 0)
			}
			weights[k][g][c] = num(t, r["value"])
		case "share":
			shares[k] = append(shares[k], num(t, r["value"]))
		case "base":
			bases[k] = append(bases[k], num(t, r["value"]))
		}
	}
	near := func(got, want float64) bool { return math.Abs(got-want) <= 5e-6*math.Max(1, math.Abs(want)) }
	for _, p := range binnedProfiles() {
		for mate, q := range map[string]QualityParams{"1": p.Read1, "2": p.Read2} {
			k := key{p.Name, mate}
			w, ok := weights[k]
			if !ok {
				if q.GCQuality != nil {
					t.Errorf("%s read %s: has a GC quality effect, but no fit", p.Name, mate)
				}
				continue
			}
			g := q.GCQuality
			if g == nil || len(g.Weight) != len(w) {
				t.Fatalf("%s read %s: GC quality %v, the fit's %d bins", p.Name, mate, g, len(w))
			}
			for b := range w {
				for c := range w[b] {
					if !near(g.Weight[b][c], w[b][c]) {
						t.Errorf("%s read %s: GC bin %d class %d weight %v, the fit's %v", p.Name, mate, b, c, g.Weight[b][c], w[b][c])
					}
				}
			}
			hw := q.Homopolymer.Weight
			if !slices.EqualFunc(bases[k], hw, near) {
				t.Errorf("%s read %s: the fit's base weights %v, the homopolymer effect's %v", p.Name, mate, bases[k], hw)
			}
			// raked: the GC bins' weights average to Weight
			for c := range hw {
				s := 0.0
				for b := range g.Weight {
					s += shares[k][b] * g.Weight[b][c]
				}
				if math.Abs(s-hw[c]) > 1e-4 {
					t.Errorf("%s read %s: class %d weights average %.6f over the reads' GC, Weight %.6f", p.Name, mate, c, s, hw[c])
				}
			}
		}
	}
}

// gqCurves reads gcquality_compare.tsv: per profile, kind and set (kind
// heldout: profile ""), per mate, the run-free reads and their mean calls
// below the top value relative to GC 0.40 to 0.45, by GC bin.
type gqCurve map[int][2]float64 // bin: reads, relative

type gqSet struct{ profile, kind, set string }

func gqCurves(t *testing.T) map[gqSet]map[string]gqCurve {
	out := map[gqSet]map[string]gqCurve{}
	for _, r := range readTSV(t, "gcquality_compare.tsv") {
		k := gqSet{r["profile"], r["kind"], r["set"]}
		if out[k] == nil {
			out[k] = map[string]gqCurve{}
		}
		if out[k][r["mate"]] == nil {
			out[k][r["mate"]] = gqCurve{}
		}
		out[k][r["mate"]][int(num(t, r["gc_bin"]))] = [2]float64{num(t, r["reads"]), num(t, r["relative"])}
	}
	return out
}

// gqDistance returns the mean, over the GC bins with 200 reads or more in
// model and every one of real, of |model's relative curve − the mean of
// real's|, and the bins.
func gqDistance(model gqCurve, real []gqCurve) (float64, int) {
	var d float64
	n := 0
	for g, m := range model {
		ok, r := m[0] >= 200, 0.0
		for _, c := range real {
			v, has := c[g]
			ok = ok && has && v[0] >= 200
			r += v[1] / float64(len(real))
		}
		if ok {
			d += math.Abs(m[1] - r)
			n++
		}
	}
	return d / float64(n), n
}

// The closed loop (gcquality_compare.tsv): per mate, the curve of the mean
// calls below the top value of reads without a run of A or T by their true
// GC, relative to the bin of GC 0.40 to 0.45, of reads generated with each
// profile's GC quality effect is on average within 0.035 of its run's (the
// mean of its runs' for the pooled profile; over the GC bins with 200 reads
// or more; 0.004 to 0.031), at most a third of the distance without the
// effect (0.05 to 0.29: without it GC-rich reads are slightly better), and
// no bin is further from the run's than without it by more than 0.1 (GC
// 0.75 or more: about 250 reads). The pooled profile's against the three
// runs no profile was fitted to is on average at most 0.85 of the distance
// without it (0.51 in read 1, 0.81 in read 2), and no further than without
// it plus 0.025 for each run: DRR260182's GC-rich reads are poorer by less
// than the pooled runs', and its reads of GC 0.50 to 0.60 are better, so
// the pooled effect takes it 0.02 further (0.12 against 0.10 in read 1).
func TestCalibration_GCQualityClosedLoop(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = gqRoot
	curves := gqCurves(t)
	set := func(profile, kind, name string) map[string]gqCurve {
		c, ok := curves[gqSet{profile, kind, name}]
		if !ok {
			t.Fatalf("no %s %s %s in gcquality_compare.tsv", profile, kind, name)
		}
		return c
	}
	for _, p := range binnedProfiles() {
		if p.Read1.GCQuality == nil {
			continue
		}
		var runs []map[string]gqCurve
		for k, c := range curves {
			if k.profile == p.Name && k.kind == "real" {
				runs = append(runs, c)
			}
		}
		if len(runs) == 0 {
			t.Errorf("%s: no runs in gcquality_compare.tsv", p.Name)
			continue
		}
		gen, none := set(p.Name, "profile", "generated-"+p.Name), set(p.Name, "none", "nobias-"+p.Name)
		for _, mate := range []string{"1", "2"} {
			var real []gqCurve
			for _, r := range runs {
				real = append(real, r[mate])
			}
			dg, n := gqDistance(gen[mate], real)
			dx, _ := gqDistance(none[mate], real)
			t.Logf("%s read %s: %d GC bins, mean distance %.4f generated, %.4f without", p.Name, mate, n, dg, dx)
			if n < 11 || dg > 0.035 || dg > dx/3 {
				t.Errorf("%s read %s: %d GC bins, mean distance %.4f generated, %.4f without the effect", p.Name, mate, n, dg, dx)
			}
			for g, v := range gen[mate] {
				r, ok := 0.0, v[0] >= 200
				for _, c := range real {
					ok = ok && c[g][0] >= 200
					r += c[g][1] / float64(len(real))
				}
				if x := none[mate][g]; ok && x[0] >= 200 && math.Abs(v[1]-r) > math.Abs(x[1]-r)+0.1 {
					t.Errorf("%s read %s, GC bin %d: relative %.3f generated, %.3f without, the run's %.3f", p.Name, mate, g, v[1], x[1], r)
				}
			}
		}
	}
	const pooled = "novaseq6000-pooled"
	gen, none := set(pooled, "profile", "generated-"+pooled), set(pooled, "none", "nobias-"+pooled)
	sum := map[string][2]float64{}
	runs := 0
	for k, c := range curves {
		if k.kind != "heldout" {
			continue
		}
		runs++
		for _, mate := range []string{"1", "2"} {
			dg, n := gqDistance(gen[mate], []gqCurve{c[mate]})
			dx, _ := gqDistance(none[mate], []gqCurve{c[mate]})
			t.Logf("%s read %s: %d GC bins, mean distance %.4f generated with the pooled profile, %.4f without", k.set, mate, n, dg, dx)
			if n < 11 || dg > dx+0.025 {
				t.Errorf("%s read %s: %d GC bins, mean distance %.4f generated, %.4f without the effect", k.set, mate, n, dg, dx)
			}
			s := sum[mate]
			sum[mate] = [2]float64{s[0] + dg, s[1] + dx}
		}
	}
	if runs != 3 {
		t.Errorf("%d held-out runs in gcquality_compare.tsv", runs)
	}
	for mate, s := range sum {
		if s[0] > 0.85*s[1] {
			t.Errorf("held-out runs, read %s: mean distance %.4f generated, %.4f without the effect", mate, s[0]/3, s[1]/3)
		}
	}
}

// The reads (gcquality_reads_compare.tsv) generated with each profile's GC
// quality effect against its run(s), by mate, as those generated without
// it: the mean quality no further from the run's than 0.02 beyond theirs
// (the raking keeps the profile's class weights over human GC), the
// distribution of a read's calls below the top value (largest difference
// of the cumulative fractions from the run's) no further than 0.002
// beyond, and the mates' correlation of their calls below Q30 within 0.01
// of theirs (the tilt of the joint class weights keeps the coupling).
func TestCalibration_GCQualityReads(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = gqRoot
	type key struct{ profile, kind, mate, statistic string }
	rows := map[key][]float64{}
	for _, r := range readTSV(t, "gcquality_reads_compare.tsv") {
		if r["kind"] == "heldout" {
			continue
		}
		k := key{r["profile"], r["kind"], r["mate"], r["statistic"]}
		rows[k] = append(rows[k], num(t, r["value"]))
	}
	mean := func(k key) float64 {
		v := rows[k]
		if len(v) == 0 {
			t.Errorf("no %v in gcquality_reads_compare.tsv", k)
			return math.NaN()
		}
		s := 0.0
		for _, x := range v {
			s += x
		}
		return s / float64(len(v))
	}
	for _, p := range binnedProfiles() {
		if p.Read1.GCQuality == nil {
			continue
		}
		for _, mate := range []string{"1", "2"} {
			r, g, x := mean(key{p.Name, "real", mate, "mean_q"}), mean(key{p.Name, "profile", mate, "mean_q"}), mean(key{p.Name, "none", mate, "mean_q"})
			t.Logf("%s read %s: mean Q run %.3f, generated %.3f, without %.3f", p.Name, mate, r, g, x)
			if !(math.Abs(g-r) <= math.Abs(x-r)+0.02) {
				t.Errorf("%s read %s: mean Q %.3f generated, %.3f without the effect, the run's %.3f", p.Name, mate, g, x, r)
			}
			g, x = mean(key{p.Name, "profile", mate, "lowcount_cdf"}), mean(key{p.Name, "none", mate, "lowcount_cdf"})
			t.Logf("%s read %s: low calls' CDF %.4f from the run's generated, %.4f without", p.Name, mate, g, x)
			if !(g <= x+0.002) {
				t.Errorf("%s read %s: low calls' CDF %.4f from the run's generated, %.4f without the effect", p.Name, mate, g, x)
			}
		}
		g, x := mean(key{p.Name, "profile", "pair", "mate_corr"}), mean(key{p.Name, "none", "pair", "mate_corr"})
		t.Logf("%s: mates' correlation below Q30 %.4f generated, %.4f without (run(s) %.4f)", p.Name, g, x, mean(key{p.Name, "real", "pair", "mate_corr"}))
		if !(math.Abs(g-x) <= 0.01) {
			t.Errorf("%s: mates' correlation below Q30 %.4f generated, %.4f without the effect", p.Name, g, x)
		}
	}
}
