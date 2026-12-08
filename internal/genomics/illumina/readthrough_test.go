//go:build !release

package illumina

import (
	"fmt"
	"math"
	"math/rand/v2"
	"path/filepath"
	"strings"
	"testing"
)

// testThrough is a read-through over NovaSeq's bins: 10 % short pairs of a
// 100-base read, inserts 20 or 60 equally, read 1's read-through "ACGT..."
// and read 2's all T; at offset 0 every call is Q37 and agrees, from
// offset 1 on a quarter differ at Q11 and a tenth are no-calls.
func testThrough() ReadThrough {
	ins := make([]float64, 100)
	ins[20], ins[60] = 0.5, 0.5
	first := []float64{0, 0, 0, 0, 0, 0, 1, 0}
	rest := []float64{0.1, 0, 0, 0.25, 0, 0, 0.65, 0}
	return ReadThrough{Short: 0.1, ReadLength: 100, Inserts: ins, Mates: [2]ThroughMate{
		{Bases: strings.Repeat("ACGT", 10), Calls: [][]float64{first, rest}},
		{Bases: strings.Repeat("T", 40), Calls: [][]float64{first, rest}},
	}}
}

func TestReadThrough_Validate(t *testing.T) {
	good := testThrough()
	if err := good.Validate(NovaSeqBins); err != nil {
		t.Fatal(err)
	}
	if err := (&ReadThrough{}).Validate(NovaSeqBins); err != nil {
		t.Errorf("empty: %v", err)
	}
	for name, mut := range map[string]func(*ReadThrough){
		"share 1":           func(t *ReadThrough) { t.Short = 1 },
		"weights":           func(t *ReadThrough) { t.Inserts[20] = 0.4 },
		"dimer weight":      func(t *ReadThrough) { t.Inserts[0], t.Inserts[20] = 0.1, 0.4 },
		"read length":       func(t *ReadThrough) { t.ReadLength = 99 },
		"base":              func(t *ReadThrough) { t.Mates[1].Bases = "TTN" },
		"calls sum":         func(t *ReadThrough) { t.Mates[0].Calls[1] = []float64{0.5, 0, 0, 0, 0, 0, 0.4, 0} },
		"calls per bin":     func(t *ReadThrough) { t.Mates[0].Calls[0] = []float64{0, 0, 1} },
		"no calls":          func(t *ReadThrough) { t.Mates[0].Calls = nil },
		"weights, no share": func(t *ReadThrough) { t.Short = 0 },
	} {
		tt := testThrough()
		tt.Inserts = append([]float64(nil), tt.Inserts...)
		tt.Mates[0].Calls = append([][]float64(nil), tt.Mates[0].Calls...)
		mut(&tt)
		if tt.Validate(NovaSeqBins) == nil {
			t.Errorf("%s: accepted", name)
		}
	}
	for _, p := range Profiles() {
		if err := p.ReadThrough.Validate(p.Bins()); err != nil {
			t.Errorf("%s: %v", p.Name, err)
		}
	}
}

// ShortInsert makes Short of the pairs short, with the weighted inserts;
// a shorter read admits only the inserts below it, at their weight.
func TestReadThrough_ShortInsert(t *testing.T) {
	tt := testThrough()
	r := rand.New(rand.NewPCG(3, 4))
	const n = 200000
	count := func(readLen int) (short int, by map[int]int) {
		by = map[int]int{}
		for range n {
			if f, ok := tt.ShortInsert(r, readLen); ok {
				short++
				by[f]++
			}
		}
		return short, by
	}
	within := func(name string, got int, p float64) {
		t.Helper()
		sd := math.Sqrt(n * p * (1 - p))
		if math.Abs(float64(got)-n*p) > 4*sd {
			t.Errorf("%s: %d of %d, want %.0f ± %.0f", name, got, n, n*p, 4*sd)
		}
	}
	short, by := count(100)
	within("read length 100", short, 0.1)
	if by[20]+by[60] != short || math.Abs(float64(by[20]-by[60])) > 4*math.Sqrt(float64(short)) {
		t.Errorf("inserts %v", by)
	}
	short, by = count(50) // only the 20-base inserts are below 50
	within("read length 50", short, 0.05)
	if by[60] != 0 {
		t.Errorf("an insert of 60 for reads of 50: %v", by)
	}
	if short, _ = count(20); short != 0 {
		t.Errorf("read length 20: %d short pairs", short)
	}
}

// Read writes the read-through from the insert's end: the bases and
// qualities of the call table, a differing call another base, a no-call N.
func TestReadThrough_Read(t *testing.T) {
	tt := testThrough()
	r := rand.New(rand.NewPCG(5, 6))
	const reads, f, n = 20000, 30, 100
	var calls, differ, noCall, other int
	for range reads {
		seq := []byte(strings.Repeat("C", n))
		qual := make([]byte, n)
		tt.Read(r, 1, f, seq, qual, NovaSeqBins)
		if string(seq[:f]) != strings.Repeat("C", f) || qual[f-1] != 0 {
			t.Fatalf("the insert was changed: %s", seq)
		}
		if seq[f] != 'A' || qual[f] != 37 {
			t.Fatalf("offset 0: %c Q%d, want A Q37", seq[f], qual[f])
		}
		for c := f + 1; c < n; c++ {
			calls++
			want := tt.Base(1, c-f)
			switch {
			case seq[c] == 'N':
				noCall++
				if qual[c] != 2 {
					t.Fatalf("N at Q%d", qual[c])
				}
			case seq[c] != want:
				differ++
				if qual[c] != 11 {
					t.Fatalf("a differing call at Q%d", qual[c])
				}
			default:
				if qual[c] != 37 {
					other++
				}
			}
		}
	}
	for name, got := range map[string][2]float64{"no-call": {float64(noCall), 0.1}, "differing": {float64(differ), 0.25}} {
		p := got[1]
		sd := math.Sqrt(float64(calls) * p * (1 - p))
		if math.Abs(got[0]-float64(calls)*p) > 4*sd {
			t.Errorf("%s calls %g of %d, want %.0f", name, got[0], calls, float64(calls)*p)
		}
	}
	if other != 0 {
		t.Errorf("%d agreeing calls not at Q37", other)
	}
	// Past the bases a mate reads G.
	if tt.Base(1, 40) != 'G' || tt.Base(2, 39) != 'T' {
		t.Errorf("Base past the end: %c, %c", tt.Base(1, 40), tt.Base(2, 39))
	}
}

// A noise class scales how often calls differ and keeps each quality's
// share: drawCall over a fine grid of u.
func TestReadThrough_NoiseScale(t *testing.T) {
	row := []float64{0.1, 0, 0.1, 0.1, 0, 0, 0.6, 0.1}
	for _, scale := range []float64{0, 0.5, 1, 3, 20} {
		var got [8]float64
		const n = 100000
		for i := range n {
			got[drawCall((float64(i)+0.5)/n, row, scale)]++
		}
		for b := 0; b < 8; b += 2 {
			want := row[b] + row[b+1]
			if q := (got[b] + got[b+1]) / n; math.Abs(q-want) > 1e-4 {
				t.Errorf("scale %g: quality %d has share %g, want %g", scale, b/2, q, want)
			}
			wantD := min(row[b+1]*scale, want)
			if d := got[b+1] / n; math.Abs(d-wantD) > 1e-4 {
				t.Errorf("scale %g: quality %d differs %g, want %g", scale, b/2, d, wantD)
			}
		}
	}
	tt := testThrough()
	tt.Mates[0].Noise = []NoiseClass{{Weight: 0.8, Scale: 0.25}, {Weight: 0.2, Scale: 4}}
	if err := tt.Validate(NovaSeqBins); err != nil {
		t.Fatal(err)
	}
	tt.Mates[0].Noise[1].Scale = 3
	if tt.Validate(NovaSeqBins) == nil {
		t.Error("scales averaging 0.8 accepted")
	}
}

func TestRead2Failure(t *testing.T) {
	g37, n2 := make([]float64, 20), make([]float64, 20)
	g37[2*4+3] = 1 // G at Q37
	n2[4*4+0] = 1  // N at Q2
	f := Read2Failure{Share: 0.01, Calls: [][]float64{n2, g37}}
	if err := f.Validate(NovaSeqBins); err != nil {
		t.Fatal(err)
	}
	seq, qual := f.Read(rand.New(rand.NewPCG(1, 1)), 4, NovaSeqBins)
	if string(seq) != "NGGG" || qual[0] != 2 || qual[1] != 37 || qual[3] != 37 {
		t.Errorf("read %s %v, want NGGG with Q2 then Q37", seq, qual)
	}
	bad := make([]float64, 20)
	bad[4*4+3] = 1 // N at Q37
	if (&Read2Failure{Share: 0.01, Calls: [][]float64{bad}}).Validate(NovaSeqBins) == nil {
		t.Error("an N at Q37 accepted")
	}
	r := rand.New(rand.NewPCG(2, 2))
	fails := 0
	for range 100000 {
		if f.Fails(r) {
			fails++
		}
	}
	if math.Abs(float64(fails)-1000) > 4*math.Sqrt(1000) {
		t.Errorf("%d of 100000 failed, want 1000", fails)
	}
	for _, p := range Profiles() {
		if err := p.Read2Failure.Validate(p.Bins()); err != nil {
			t.Errorf("%s: %v", p.Name, err)
		}
	}
}

// rtRoot holds the committed results of
// scripts/acceptance/illumina_readthrough.sh.
var rtRoot = filepath.Join(resultsRoot, "readthrough")

// Each profile's ReadThrough and Read2Failure are the fits committed in
// readthrough_fit.tsv (profile_readthrough.go is generated from it by
// fit_readthrough.py); a profile not fitted has neither.
func TestCalibration_ReadThroughIsTheFit(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = rtRoot
	fits := map[string]map[string]string{}
	for _, r := range readTSV(t, "readthrough_fit.tsv") {
		fits[r["profile"]] = r
	}
	for _, p := range binnedProfiles() {
		r, ok := fits[p.Name]
		if !ok || r["shipped"] != "yes" {
			if p.ReadThrough.Enabled() || p.Read2Failure.Enabled() {
				t.Errorf("%s: has a read-through or read-2 failures, but no shipped fit", p.Name)
			}
			continue
		}
		rt := p.ReadThrough
		if want := num(t, r["short_share"]); math.Abs(rt.Short-want) > 1e-5*want {
			t.Errorf("%s: short share %g, fit %g", p.Name, rt.Short, want)
		}
		if want := num(t, r["read2_failure_share"]); math.Abs(p.Read2Failure.Share-want) > 1e-5*want {
			t.Errorf("%s: read-2 failure share %g, fit %g", p.Name, p.Read2Failure.Share, want)
		}
		for m, col := range []string{"start_read1", "start_read2"} {
			if !strings.HasPrefix(rt.Mates[m].Bases, r[col]) {
				t.Errorf("%s read %d: read-through %.20s does not start with the measured %s", p.Name, m+1, rt.Mates[m].Bases, r[col])
			}
			var noise []string
			for _, c := range rt.Mates[m].Noise {
				noise = append(noise, fmt.Sprintf("%.3fx%.3g", c.Weight, c.Scale))
			}
			if got, want := strings.Join(noise, " "), r[fmt.Sprintf("noise_read%d", m+1)]; got != want {
				t.Errorf("%s read %d: noise classes %s, fit %s", p.Name, m+1, got, want)
			}
		}
		if p.Run.ReadLength != rt.ReadLength {
			t.Errorf("%s: read-through measured at %d, the run's reads are %d", p.Name, rt.ReadLength, p.Run.ReadLength)
		}
	}
}

// A failed read's noise class scales its calls other than G and keeps each
// quality's share and the no-calls.
func TestRead2Failure_NoiseScale(t *testing.T) {
	nb := len(NovaSeqBins)
	row := make([]float64, 5*nb)
	row[4*nb+0] = 0.05                   // N at Q2
	row[2*nb+1], row[0*nb+1] = 0.2, 0.1  // G, A at Q11
	row[2*nb+3], row[3*nb+3] = 0.55, 0.1 // G, T at Q37
	for _, scale := range []float64{0, 0.5, 1, 2, 10} {
		got := make([]float64, 5*nb)
		const n = 100000
		for i := range n {
			got[drawFailureCall((float64(i)+0.5)/n, row, nb, scale)]++
		}
		for b := range nb {
			var want, have, wantOther, haveOther float64
			for x := range 5 {
				want += row[x*nb+b]
				have += got[x*nb+b] / n
				if x != 2 && x != 4 {
					wantOther += row[x*nb+b]
					haveOther += got[x*nb+b] / n
				}
			}
			if math.Abs(have-want) > 1e-4 {
				t.Errorf("scale %g: quality %d has share %g, want %g", scale, NovaSeqBins[b], have, want)
			}
			if w := min(want-row[4*nb+b], wantOther*scale); math.Abs(haveOther-w) > 1e-4 {
				t.Errorf("scale %g: quality %d has %g other than G, want %g", scale, NovaSeqBins[b], haveOther, w)
			}
		}
	}
}

// The closed loop (scripts/acceptance/illumina_readthrough.sh): reads
// generated with each profile, measured as its run was, have its run's
// share of short pairs and of failed reads 2 (two-sample z below 3), its
// read-through calls (each quality's share within 0.03, agreement with
// the consensus within 0.02, by mate) and are closer to its run's share
// of reads ending in 20 or more G than reads generated without either.
// Without them no pair is short.
func TestCalibration_ReadThroughClosedLoop(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = rtRoot
	sets := map[string]map[string]map[string]string{} // profile, kind
	for _, r := range readTSV(t, "readthrough_compare.tsv") {
		if sets[r["profile"]] == nil {
			sets[r["profile"]] = map[string]map[string]string{}
		}
		sets[r["profile"]][r["read_through"]] = r
	}
	z := func(a, b map[string]string, col string) float64 {
		p1, p2 := num(t, a[col]), num(t, b[col])
		n1, n2 := num(t, a["pairs"]), num(t, b["pairs"])
		se := math.Sqrt(p1*(1-p1)/n1 + p2*(1-p2)/n2)
		if se == 0 {
			return 0
		}
		return math.Abs(p1-p2) / se
	}
	calls := func(s string) map[string]float64 {
		out := map[string]float64{}
		for _, kv := range strings.Split(s, ",") {
			k, v, _ := strings.Cut(kv, ":")
			out[k] = num(t, v)
		}
		return out
	}
	for _, p := range binnedProfiles() {
		if !p.ReadThrough.Enabled() {
			continue
		}
		s := sets[p.Name]
		real, gen, none := s["real"], s["profile"], s["none"]
		if real == nil || gen == nil || none == nil {
			t.Errorf("%s: not in readthrough_compare.tsv", p.Name)
			continue
		}
		for _, col := range []string{"short_share", "read2_failure_share"} {
			if v := z(gen, real, col); v > 3 {
				t.Errorf("%s: %s %s generated, %s in the run (z %.1f)", p.Name, col, gen[col], real[col], v)
			}
		}
		if none["short_pairs"] != "0" || num(t, none["read2_failure_share"]) > 2e-4 {
			t.Errorf("%s without them: %s short pairs, read-2 failure share %s", p.Name, none["short_pairs"], none["read2_failure_share"])
		}
		for m := 1; m <= 2; m++ {
			gc, rc := calls(gen[fmt.Sprintf("calls_read%d", m)]), calls(real[fmt.Sprintf("calls_read%d", m)])
			for q, want := range rc {
				if math.Abs(gc[q]-want) > 0.03 {
					t.Errorf("%s read %d: read-through %s share %.3f, the run's %.3f", p.Name, m, q, gc[q], want)
				}
			}
			col := fmt.Sprintf("agree_read%d", m)
			if d := math.Abs(num(t, gen[col]) - num(t, real[col])); d > 0.02 {
				t.Errorf("%s read %d: %s of read-through calls agree, the run's %s", p.Name, m, gen[col], real[col])
			}
			col = fmt.Sprintf("g_tail20_read%d", m)
			r, g, n := num(t, real[col]), num(t, gen[col]), num(t, none[col])
			t.Logf("%s read %d: reads ending in 20 G: run %.5f, generated %.5f, without %.5f", p.Name, m, r, g, n)
			if math.Abs(g-r) >= math.Abs(n-r) {
				t.Errorf("%s read %d: %.5f of generated reads end in 20 G, %.5f without, the run's %.5f", p.Name, m, g, n, r)
			}
		}
	}
}
