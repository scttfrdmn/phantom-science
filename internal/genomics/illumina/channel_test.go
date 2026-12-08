//go:build !release

package illumina

import (
	"math"
	"math/rand/v2"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"
)

// The factors of lower bin b at C, G and T are exp(o_C + s·g),
// exp(o_G + s·(g + r)) and exp(o_T + s·r) times that at A (o the bin's
// offsets), with (g, r) =
// Slope·(GC − ChannelGC) + Chol·z, and their mean weighted by the bin's
// weights at each base is 1.
func TestChannelEffect_Factors(t *testing.T) {
	ch := &ChannelEffect{Offset: [][3]float64{{0.1, -0.3, 0.2}, {-0.2, 0.15, 0}}, Slope: [2]float64{-1, 0.5}, Chol: [3]float64{0.5, 0.1, 0.3}}
	scale := []float64{0.8, 1.2}
	z := [2]float64{0.7, -1.1}
	w := []float64{3, 1.5, 2, 6, 0.5, 4, 2.5, 1}
	const gc = 0.55
	g := -(gc - 0.4) + 0.5*0.7
	r := 0.5*(gc-0.4) + 0.1*0.7 + 0.3*-1.1
	f := ch.channelFactors(w, gc, z, scale)
	if len(f) != 4*len(scale) {
		t.Fatalf("%d factors for %d bins", len(f), len(scale))
	}
	for b, s := range scale {
		v, wb := f[4*b:4*b+4], w[4*b:4*b+4]
		o := ch.Offset[b]
		for i, want := range []float64{1, math.Exp(o[0] + s*g), math.Exp(o[1] + s*(g+r)), math.Exp(o[2] + s*r)} {
			if got := v[i] / v[0]; math.Abs(got-want) > 1e-12*want {
				t.Errorf("bin %d base %c: %g times A's, want %g", b, "ACGT"[i], got, want)
			}
		}
		mean, tot := 0.0, 0.0
		for i := range v {
			mean += wb[i] * v[i]
			tot += wb[i]
		}
		if mean /= tot; math.Abs(mean-1) > 1e-12 {
			t.Errorf("bin %d: mean factor %g, want 1", b, mean)
		}
	}
	for i, v := range ch.channelFactors(make([]float64, 8), gc, z, scale) {
		if v != 1 {
			t.Errorf("no weights: factor %d is %g, want 1", i, v)
		}
	}
}

// channelWeights sums each lower bin's context factors over the cycles
// past the head, by base, and gives the read's GC.
func TestQualityParams_ChannelWeights(t *testing.T) {
	p := profileDRR394916.Read1
	k := &p.Classes[3]
	seq := []byte("GGNACGTTACCAGTNNACGGTACATTGCAGTCCATGACAGT")
	w, gc := p.channelWeights(k, seq, len(seq))
	want := make([]float64, len(w))
	var cnt [4]float64
	for c, b := range seq {
		i := baseIndex[b]
		if i < 0 {
			continue
		}
		cnt[i]++
		if c < len(p.Head) {
			continue
		}
		for bin := range len(w) / 4 {
			want[4*bin+int(i)] += k.Context.at(contextAt(seq, c))[bin]
		}
	}
	for i := range w {
		if math.Abs(w[i]-want[i]) > 1e-12 {
			t.Errorf("weight %d: %g, want %g", i, w[i], want[i])
		}
	}
	if g := (cnt[1] + cnt[2]) / (cnt[0] + cnt[1] + cnt[2] + cnt[3]); gc != g {
		t.Errorf("GC %g, want %g", gc, g)
	}
}

// channelParams is DRR394916's read 1 without stickiness, with a channel
// effect on class k: g = 1·z[0], r = 0.5·z[1], at scale 1.
func channelParams(k int) QualityParams {
	p := profileDRR394916.Read1
	p.Classes = slices.Clone(p.Classes)
	p.Stick = make([]float64, len(p.Stick))
	p.Classes[k].Channel = &ChannelEffect{Offset: make([][3]float64, 2), Chol: [3]float64{1, 0, 0.5}}
	p.ChannelScale = []float64{1, 1}
	return p
}

// A read's low calls at C, G and T are exp(g), exp(g + r) and exp(r) as
// likely as at A, relative to the read without the effect, and the read's
// share of low calls is kept.
func TestQualities_ChannelShiftsLowCalls(t *testing.T) {
	const k, reads = 2, 6000
	p := channelParams(k)
	if err := p.Validate(); err != nil {
		t.Fatal(err)
	}
	h := len(p.Head)
	count := func(z [2]float64, seed uint64) (low, all [4]float64) {
		r := rand.New(rand.NewPCG(seed, 9))
		seq := make([]byte, 151)
		for range reads {
			for i := range seq {
				seq[i] = "ACGT"[r.IntN(4)]
			}
			q := p.QualitiesForDraw(r, seq, ReadDraw{Class: k, Channel: z, HasChannel: true})
			for c := h; c < len(q); c++ {
				i := baseIndex[seq[c]]
				all[i]++
				if q[c] != p.Bins[0] && q[c] != p.Bins[len(p.Bins)-1] {
					low[i]++
				}
			}
		}
		return low, all
	}
	l0, a0 := count([2]float64{}, 1)
	z := [2]float64{1, -1} // g = 1, r = -0.5
	l1, a1 := count(z, 2)
	for i, want := range []float64{1, math.E, math.Exp(0.5), math.Exp(-0.5)} {
		rate := func(l, a [4]float64, i int) float64 { return l[i] / a[i] }
		got := rate(l1, a1, i) / rate(l1, a1, 0) / (rate(l0, a0, i) / rate(l0, a0, 0))
		se := math.Sqrt(1/l1[i] + 1/l1[0] + 1/l0[i] + 1/l0[0])
		if math.Abs(math.Log(got/want)) > 4*se {
			t.Errorf("%c: low calls %.3f times A's relative to no effect, want %.3f (±%.3f)", "ACGT"[i], got, want, 4*se)
		}
	}
	s0 := (l0[0] + l0[1] + l0[2] + l0[3]) / (a0[0] + a0[1] + a0[2] + a0[3])
	s1 := (l1[0] + l1[1] + l1[2] + l1[3]) / (a1[0] + a1[1] + a1[2] + a1[3])
	if math.Abs(s1/s0-1) > 0.03 {
		t.Errorf("share of low calls %.4f with the effect, %.4f without", s1, s0)
	}
}

// Draw's channel values are standard normal, independent within a read
// and correlated ChannelCorr between the mates; without channels Draw
// draws only the classes, as Classes does.
func TestPairParams_DrawChannels(t *testing.T) {
	pp := profileDRR394916.Pairs
	pp.ChannelCorr = 0.4
	r := rand.New(rand.NewPCG(7, 7))
	const n = 100000
	var s, ss [2][2]float64
	var cross, within [2]float64
	for range n {
		d := pp.Draw(r, true)
		for m := range 2 {
			if !d[m].HasChannel {
				t.Fatal("no channel values")
			}
			for i := range 2 {
				s[m][i] += d[m].Channel[i]
				ss[m][i] += d[m].Channel[i] * d[m].Channel[i]
			}
			within[m] += d[m].Channel[0] * d[m].Channel[1]
		}
		for i := range 2 {
			cross[i] += d[0].Channel[i] * d[1].Channel[i]
		}
	}
	tol := 4 / math.Sqrt(n)
	for m := range 2 {
		for i := range 2 {
			if mean, v := s[m][i]/n, ss[m][i]/n; math.Abs(mean) > tol || math.Abs(v-1) > 3*tol {
				t.Errorf("mate %d value %d: mean %.4f, variance %.4f", m+1, i, mean, v)
			}
		}
		if c := within[m] / n; math.Abs(c) > tol {
			t.Errorf("mate %d: values correlated %.4f", m+1, c)
		}
	}
	for i := range 2 {
		if c := cross[i] / n; math.Abs(c-0.4) > 2*tol {
			t.Errorf("value %d: mates correlated %.4f, want 0.4", i, c)
		}
	}
	a, b := rand.New(rand.NewPCG(3, 3)), rand.New(rand.NewPCG(3, 3))
	for range 1000 {
		d := pp.Draw(a, false)
		k1, k2 := pp.Classes(b.Float64())
		if d[0].Class != k1 || d[1].Class != k2 || d[0].HasChannel || d[1].HasChannel {
			t.Fatalf("Draw without channels %+v, Classes %d %d", d, k1, k2)
		}
	}
}

func TestQualityParams_WithoutChannels(t *testing.T) {
	p := channelParams(1)
	p.ChannelStick = []float64{0.1, 0.02}
	q := p.WithoutChannels()
	if q.HasChannels() || q.ChannelScale != nil || q.ChannelStick != nil {
		t.Error("WithoutChannels kept channel effects")
	}
	if !p.HasChannels() || p.Classes[1].Channel == nil || p.ChannelScale == nil {
		t.Error("WithoutChannels changed its receiver")
	}
	if err := q.Validate(); err != nil {
		t.Error(err)
	}
	// Without channels the reads are those of the class alone.
	seq := []byte("ACGTTGCAACGGTCATTGCAACGTACGTTGCAACGGTCATTGCAACGTACGTTGCAACGGTCATTGCAACGT")
	base := profileDRR394916.Read1
	base.Classes = slices.Clone(base.Classes)
	for i := range base.Classes {
		base.Classes[i].Channel = nil
	}
	base.ChannelScale, base.ChannelStick, base.Stick = nil, nil, q.Stick
	for i := range 50 {
		a := q.QualitiesForDraw(rand.New(rand.NewPCG(uint64(i), 1)), seq, ReadDraw{Class: 1})
		b := base.QualitiesForDraw(rand.New(rand.NewPCG(uint64(i), 1)), seq, ReadDraw{Class: 1})
		if string(a) != string(b) {
			t.Fatalf("seed %d: %v, without the effect %v", i, a, b)
		}
	}
}

func TestQualityParams_ValidateChannels(t *testing.T) {
	for name, mut := range map[string]func(*QualityParams){
		"no scales":       func(p *QualityParams) { p.ChannelScale = nil },
		"scales per bin":  func(p *QualityParams) { p.ChannelScale = []float64{1} },
		"negative scale":  func(p *QualityParams) { p.ChannelScale = []float64{1, -0.1} },
		"NaN scale":       func(p *QualityParams) { p.ChannelScale = []float64{1, math.NaN()} },
		"negative L11":    func(p *QualityParams) { p.Classes[2].Channel.Chol[0] = -1 },
		"negative L22":    func(p *QualityParams) { p.Classes[2].Channel.Chol[2] = -1 },
		"infinite offset": func(p *QualityParams) { p.Classes[2].Channel.Offset[1][2] = math.Inf(1) },
		"stick per bin":   func(p *QualityParams) { p.ChannelStick = []float64{0.1} },
		"stick of 1":      func(p *QualityParams) { p.ChannelStick = []float64{0.1, 1} },
		"offsets per bin": func(p *QualityParams) { p.Classes[2].Channel.Offset = p.Classes[2].Channel.Offset[:1] },
	} {
		p := channelParams(2)
		p.Classes[2].Channel = &ChannelEffect{Offset: make([][3]float64, 2), Chol: [3]float64{1, 0, 0.5}}
		mut(&p)
		if p.Validate() == nil {
			t.Errorf("%s: accepted", name)
		}
	}
	prof := *Profiles()[0]
	for _, c := range []float64{-0.1, 1.1, math.NaN()} {
		prof.Pairs.ChannelCorr = c
		if prof.Validate() == nil {
			t.Errorf("mate correlation %g accepted", c)
		}
	}
}

// chRoot holds the committed results of scripts/acceptance/illumina_channels.sh.
var chRoot = filepath.Join(resultsRoot, "channels")

// Each profile's channel effects are the fit committed in channel_fit.tsv
// (profile_channel.go is generated from it by fit_channel.py): its
// classes' covariance Chol·Cholᵀ, slopes and offsets, the bin scales, the
// stickiness refitted with them and the mates' correlation; a profile not
// fitted has none.
func TestCalibration_ChannelIsTheFit(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = chRoot
	fits := map[string][]map[string]string{}
	for _, r := range readTSV(t, "channel_fit.tsv") {
		fits[r["profile"]] = append(fits[r["profile"]], r)
	}
	near := func(got, want float64) bool { return math.Abs(got-want) <= 5e-5*math.Max(1, math.Abs(want)) }
	for _, p := range binnedProfiles() {
		rows, ok := fits[p.Name]
		if !ok {
			if p.Read1.HasChannels() || p.Read2.HasChannels() || p.Pairs.ChannelCorr != 0 {
				t.Errorf("%s: has channel effects, but no fit", p.Name)
			}
			continue
		}
		fitted := map[[2]int]bool{}
		for _, r := range rows {
			if r["class"] == "rho" {
				if !near(p.Pairs.ChannelCorr, num(t, r["value"])) {
					t.Errorf("%s: mate correlation %g, fit %s", p.Name, p.Pairs.ChannelCorr, r["value"])
				}
				continue
			}
			mate := int(num(t, r["mate"]))
			q := map[int]*QualityParams{1: &p.Read1, 2: &p.Read2}[mate]
			lower := q.Bins[1 : len(q.Bins)-1]
			bin := func(s string) int { // the index of lower bin "Qb"
				return slices.Index(lower, byte(num(t, strings.TrimPrefix(s, "Q"))))
			}
			if kind, sel, ok := strings.Cut(r["class"], "_"); ok {
				if kind == "shift" { // in the classes' offsets
					continue
				}
				vals := map[string][]float64{"scale": q.ChannelScale, "stick": q.ChannelStick}[kind]
				if b := bin(sel); b < 0 || b >= len(vals) || !near(vals[b], num(t, r["value"])) {
					t.Errorf("%s read %d: %s %s %v, fit %s", p.Name, mate, sel, kind, vals, r["value"])
				}
				continue
			}
			k := int(num(t, r["class"]))
			fitted[[2]int{mate, k}] = true
			ch := q.Classes[k].Channel
			if ch == nil {
				t.Errorf("%s read %d class %d: no channel effect", p.Name, mate, k)
				continue
			}
			l := ch.Chol
			got := map[string]float64{"var_green": l[0] * l[0], "var_red": l[1]*l[1] + l[2]*l[2], "cov": l[0] * l[1],
				"slope_green": ch.Slope[0], "slope_red": ch.Slope[1]}
			for col := range r {
				if sel, x, ok := strings.Cut(strings.TrimPrefix(col, "offset_"), "_"); ok && strings.HasPrefix(col, "offset_") {
					if b := bin(sel); b >= 0 && b < len(ch.Offset) {
						got[col] = ch.Offset[b][strings.Index("cgt", x)]
					}
				}
			}
			for col, v := range r {
				if col != "var_green" && col != "var_red" && col != "cov" && !strings.HasPrefix(col, "slope_") && !strings.HasPrefix(col, "offset_") {
					continue
				}
				if g, ok := got[col]; !ok || !near(g, num(t, v)) {
					t.Errorf("%s read %d class %d: %s %g, fit %s", p.Name, mate, k, col, g, v)
				}
			}
		}
		for mate, q := range map[int]QualityParams{1: p.Read1, 2: p.Read2} {
			for k := range q.Classes {
				if q.Classes[k].Channel != nil && !fitted[[2]int{mate, k}] {
					t.Errorf("%s read %d class %d: a channel effect not in the fit", p.Name, mate, k)
				}
			}
		}
	}
}

// The closed loop (scripts/acceptance/illumina_channels.sh): reads
// generated with each profile, measured as its run was, are closer to the
// run than reads generated without the channel effects in how unevenly
// each read's low calls fall on its bases (the mean chi-square over the
// bases, and the variance of the share on C and G over its binomial
// value), by mate and stratum of low calls, and in the correlation of the
// mates' unevenness.
func TestCalibration_ChannelClosedLoop(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = chRoot
	type key struct{ profile, kind, mate, stratum string }
	rows := map[key]map[string]string{}
	for _, r := range readTSV(t, "channel_compare.tsv") {
		rows[key{r["profile"], r["channels"], r["mate"], r["low_calls"]}] = r
	}
	for _, p := range binnedProfiles() {
		if !p.Read1.HasChannels() && !p.Read2.HasChannels() {
			continue
		}
		n, corr := 0, false
		for k, real := range rows {
			if k.profile != p.Name || k.kind != "real" {
				continue
			}
			gen, none := rows[key{p.Name, "profile", k.mate, k.stratum}], rows[key{p.Name, "none", k.mate, k.stratum}]
			if gen == nil || none == nil {
				t.Errorf("%s read %s, %s low calls: no generated reads", p.Name, k.mate, k.stratum)
				continue
			}
			n++
			for _, col := range []string{"mean_chi2", "cg_variance_ratio"} {
				r, g, x := num(t, real[col]), num(t, gen[col]), num(t, none[col])
				t.Logf("%s read %s, %s low calls: %s run %.3f, generated %.3f, without %.3f", p.Name, k.mate, k.stratum, col, r, g, x)
				if math.Abs(g-r) >= math.Abs(x-r) {
					t.Errorf("%s read %s, %s low calls: %s %.3f generated, %.3f without, the run's %.3f", p.Name, k.mate, k.stratum, col, g, x, r)
				}
			}
			if !corr { // a set's correlation is on each of its rows
				corr = true
				r, g, x := num(t, real["mate_corr"]), num(t, gen["mate_corr"]), num(t, none["mate_corr"])
				t.Logf("%s: mates' correlation run %.3f, generated %.3f, without %.3f", p.Name, r, g, x)
				if math.Abs(g-r) >= math.Abs(x-r) {
					t.Errorf("%s: mates' correlation %.3f generated, %.3f without, the run's %.3f", p.Name, g, x, r)
				}
			}
		}
		if n == 0 {
			t.Errorf("%s: not in channel_compare.tsv", p.Name)
		}
	}
	// channel_rates.tsv: each base's share of low calls, as a ratio to A's,
	// within 0.03 of the run's (log) or no further than without the
	// effects; and the share of adjacent cycles that stay in each lower bin
	// within 0.004 of the run's (the stickiness is refitted).
	rates := map[[3]string]map[string]string{}
	for _, r := range readTSV(t, "channel_rates.tsv") {
		rates[[3]string{r["profile"], r["channels"], r["mate"]}] = r
	}
	for _, p := range binnedProfiles() {
		if !p.Read1.HasChannels() && !p.Read2.HasChannels() {
			continue
		}
		for _, mate := range []string{"1", "2"} {
			real, gen, none := rates[[3]string{p.Name, "real", mate}], rates[[3]string{p.Name, "profile", mate}], rates[[3]string{p.Name, "none", mate}]
			if real == nil || gen == nil || none == nil {
				t.Errorf("%s read %s: not in channel_rates.tsv", p.Name, mate)
				continue
			}
			lr := func(r map[string]string, x string) float64 {
				return math.Log(num(t, r["low_rate_"+x]) / num(t, r["low_rate_a"]))
			}
			for _, x := range []string{"c", "g", "t"} {
				d, d0 := math.Abs(lr(gen, x)-lr(real, x)), math.Abs(lr(none, x)-lr(real, x))
				t.Logf("%s read %s: low calls at %s over A, log ratio off the run's by %.3f (without %.3f)", p.Name, mate, x, d, d0)
				if d > 0.03 && d > d0 {
					t.Errorf("%s read %s: low calls at %s over A off the run's by %.3f, without the effects %.3f", p.Name, mate, x, d, d0)
				}
			}
			same := func(r map[string]string) map[string]float64 {
				out := map[string]float64{}
				for _, kv := range strings.Fields(r["same_next"]) {
					q, v, _ := strings.Cut(kv, ":")
					out[q] = num(t, v)
				}
				return out
			}
			sr, sg := same(real), same(gen)
			for q, want := range sr {
				if math.Abs(sg[q]-want) > 0.004 {
					t.Errorf("%s read %s: %.4f of cycles after a %s call stay in it, the run's %.4f", p.Name, mate, sg[q], q, want)
				}
			}
		}
	}
}

// The default models are the default profile's, completed by the
// generated files (the channel scales and the mates' correlation are set
// by profile_channel.go's init).
func TestDefaultModelsAreTheDefaultProfile(t *testing.T) {
	p, err := LookupProfile(DefaultProfile)
	if err != nil {
		t.Fatal(err)
	}
	if !reflect.DeepEqual(Read1, p.Read1) || !reflect.DeepEqual(Read2, p.Read2) ||
		!reflect.DeepEqual(NovaSeqPairs, p.Pairs) || !reflect.DeepEqual(NovaSeqErrors, p.Errors) {
		t.Error("the default models differ from the default profile's")
	}
	for m, q := range []QualityParams{Read1, Read2} {
		if err := q.Validate(); err != nil {
			t.Errorf("read %d: %v", m+1, err)
		}
	}
}

// ChannelStick, when set, is the stickiness of a read with channel
// factors: the reads are those of the model with Stick set to it. A read
// without them (no sequence) keeps Stick.
func TestQualityParams_ChannelStick(t *testing.T) {
	p := profileDRR394916.Read1.WithoutHomopolymer() // whose Stick replaces ChannelStick
	cs := []float64{0.2, 0.05}
	a, b := p, p
	a.ChannelStick, b.Stick, b.ChannelStick = cs, cs, nil
	seq := humanBasesMate(newRand(3), 151, 0)
	differ := false
	for i := range 200 {
		qa := a.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 4)), seq)
		qb := b.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 4)), seq)
		qp := p.QualitiesFor(rand.New(rand.NewPCG(uint64(i), 4)), seq)
		if string(qa) != string(qb) {
			t.Fatalf("seed %d: ChannelStick gives other qualities than Stick", i)
		}
		differ = differ || string(qa) != string(qp)
		na := a.Qualities(rand.New(rand.NewPCG(uint64(i), 5)), 151)
		np := p.WithoutChannels().Qualities(rand.New(rand.NewPCG(uint64(i), 5)), 151)
		if string(na) != string(np) {
			t.Fatalf("seed %d: ChannelStick changed a read without a sequence", i)
		}
	}
	if !differ {
		t.Error("ChannelStick changed nothing")
	}
}
