//go:build !release

package illumina

import (
	"math"
	"math/rand/v2"
	"path/filepath"
	"strings"
	"testing"
)

// GCPercent counts G and C among A/C/G/T bases of either case, ignores
// other codes and rounds half up, as illumina_stats.py gc does.
func TestGCPercent(t *testing.T) {
	for _, c := range []struct {
		seq  string
		want int
		ok   bool
	}{
		{"GGCC", 100, true}, {"AATT", 0, true}, {"ACGT", 50, true}, {"acgtNN", 50, true},
		{"G" + strings.Repeat("A", 199), 1, true},  // 0.5 % rounds up
		{"G" + strings.Repeat("A", 200), 0, true},  // 0.4975 %
		{"GC" + strings.Repeat("A", 130), 2, true}, // 1.515 %
		{"NNRY", 0, false}, {"", 0, false},
	} {
		got, ok := GCPercent([]byte(c.seq))
		if got != c.want || ok != c.ok {
			t.Errorf("GCPercent(%.12q…) = %d, %v; want %d, %v", c.seq, got, ok, c.want, c.ok)
		}
	}
}

// Validate accepts the empty bias and a curve of 101 probabilities in
// [MinGCKeep, 1] that peaks at 1, and rejects the others.
func TestGCBias_Validate(t *testing.T) {
	flat := func(p float64) []float64 {
		k := make([]float64, GCPercents)
		for i := range k {
			k[i] = p
		}
		return k
	}
	peaked := flat(0.5)
	peaked[40] = 1
	low := flat(1)
	low[3] = MinGCKeep / 2
	nan := flat(1)
	nan[7] = math.NaN()
	for name, c := range map[string]struct {
		keep []float64
		ok   bool
	}{
		"empty": {nil, true}, "flat": {flat(1), true}, "peaked": {peaked, true},
		"short": {flat(1)[:100], false}, "below peak": {flat(0.9), false},
		"too low": {low, false}, "NaN": {nan, false}, "above 1": {append(flat(1)[:100], 1.5), false},
	} {
		b := GCBias{Keep: c.keep}
		if err := b.Validate(); (err == nil) != c.ok {
			t.Errorf("%s: Validate() = %v", name, err)
		}
	}
	for _, p := range Profiles() {
		if err := p.GCBias.Validate(); err != nil {
			t.Error(err)
		}
	}
}

// Kept draws one value from the stream per fragment and keeps a fragment
// with the probability of its GC (here half at 50 % GC, MinGCKeep at 25 %
// and all at 100 %), and every fragment without A/C/G/T bases.
func TestGCBias_Kept(t *testing.T) {
	keep := make([]float64, GCPercents)
	for i := range keep {
		keep[i] = 1
	}
	keep[50], keep[25] = 0.5, MinGCKeep
	b := GCBias{Keep: keep}
	const n = 40000
	r, ref := rand.New(rand.NewPCG(1, 2)), rand.New(rand.NewPCG(1, 2))
	counts := map[string]int{}
	for i := 0; i < n; i++ {
		for _, seq := range []string{"ACGT", "ACAT", "GCCG", "NNNN"} {
			kept := b.Kept(r, []byte(seq))
			if want := ref.Float64() < map[string]float64{"ACGT": 0.5, "ACAT": MinGCKeep, "GCCG": 1, "NNNN": 1}[seq]; kept != want {
				t.Fatalf("%s: Kept = %v, but the stream's next value gives %v", seq, kept, want)
			}
			if kept {
				counts[seq]++
			}
		}
	}
	for seq, p := range map[string]float64{"ACGT": 0.5, "ACAT": MinGCKeep, "GCCG": 1, "NNNN": 1} {
		sd := math.Sqrt(n * p * (1 - p))
		if math.Abs(float64(counts[seq])-n*p) > 5*sd+0.5 {
			t.Errorf("%s kept %d of %d, want %g", seq, counts[seq], n, p)
		}
	}
}

// gcRoot holds the committed results of scripts/acceptance/illumina_gcbias.sh.
var gcRoot = filepath.Join(resultsRoot, "gcbias")

// Each profile's GCBias is the fit committed in gc_fit.tsv (profile_gc.go
// is generated from it by fit_gc.py), so the code and the results agree; a
// profile whose fit is not shipped has none.
func TestCalibration_GCBiasIsTheFit(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = gcRoot
	keep := map[string][]float64{}
	shipped := map[string]bool{}
	for _, r := range readTSV(t, "gc_fit.tsv") {
		keep[r["profile"]] = append(keep[r["profile"]], num(t, r["keep"]))
		shipped[r["profile"]] = r["shipped"] == "yes"
	}
	for _, p := range binnedProfiles() {
		want, ok := keep[p.Name]
		if !ok {
			t.Errorf("%s: not in gc_fit.tsv", p.Name)
			continue
		}
		if !shipped[p.Name] {
			if p.GCBias.Enabled() {
				t.Errorf("%s: has a GC bias, but its fit is not shipped", p.Name)
			}
			continue
		}
		if len(want) != len(p.GCBias.Keep) {
			t.Fatalf("%s: %d values fitted, %d in the profile", p.Name, len(want), len(p.GCBias.Keep))
		}
		for k := range want {
			if math.Abs(want[k]-p.GCBias.Keep[k]) > 1e-5*want[k] {
				t.Errorf("%s at %d %% GC: profile %g, fit %g", p.Name, k, p.GCBias.Keep[k], want[k])
			}
		}
	}
}

// The closed loop (scripts/acceptance/illumina_gcbias.sh): reads generated
// from GRCh38 with each profile's fitted bias (shipped or not), aligned and
// measured like the real ones, have the fragment GC of the profile's runs:
// closer to them than reads generated without the bias, and within
// gcSamplingTVD of them.
func TestCalibration_GCClosedLoop(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = gcRoot
	own := map[[2]string]float64{}
	for _, r := range readTSV(t, "gc_spread.tsv") {
		if r["tvd_own_runs"] != "" {
			own[[2]string{r["profile"], r["set"]}] = num(t, r["tvd_own_runs"])
		}
	}
	for _, p := range binnedProfiles() {
		before, ok1 := own[[2]string{p.Name, "nobias"}]
		after, ok2 := own[[2]string{p.Name, "generated"}]
		if !ok1 || !ok2 {
			t.Errorf("%s: not in gc_spread.tsv", p.Name)
			continue
		}
		t.Logf("%s: distance to its runs %.4f without the bias, %.4f with it", p.Name, before, after)
		if after >= before || after > gcSamplingTVD {
			t.Errorf("%s: distance to its runs %.4f with the bias, %.4f without (sampling about %.3f)", p.Name, after, before, gcSamplingTVD)
		}
	}
}

// A profile's fitted bias is not shipped when, applied to the runs no
// profile is fitted to at their own insert sizes, it brings fewer of them
// closer than it takes further (gc_heldout.tsv): the decision that leaves
// novaseq6000-pooled without a bias holds for the committed results.
func TestCalibration_GCHeldOutDecision(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = gcRoot
	none := map[string]float64{}
	with := map[string]map[string]float64{} // profile -> run -> distance
	for _, r := range readTSV(t, "gc_heldout.tsv") {
		switch r["bias"] {
		case "real":
		case "nobias":
			none[r["run"]] = num(t, r["tvd"])
		default:
			if with[r["bias"]] == nil {
				with[r["bias"]] = map[string]float64{}
			}
			with[r["bias"]][r["run"]] = num(t, r["tvd"])
		}
	}
	for _, p := range binnedProfiles() {
		runs, ok := with[p.Name]
		if !ok {
			continue
		}
		closer := 0
		for run, d := range runs {
			t.Logf("%s on %s: distance %.4f without the bias, %.4f with it", p.Name, run, none[run], d)
			if d < none[run] {
				closer++
			}
		}
		if better := 2*closer > len(runs); better != p.GCBias.Enabled() {
			t.Errorf("%s: its bias brings %d of %d held-out runs closer, but it is shipped = %v", p.Name, closer, len(runs), p.GCBias.Enabled())
		}
	}
}

// gcSamplingTVD bounds the total variation distance between the fragment
// GC of two samples of about 160,000 fragments of one distribution: about
// 0.009 is expected for the GC distribution of these runs.
const gcSamplingTVD = 0.02
