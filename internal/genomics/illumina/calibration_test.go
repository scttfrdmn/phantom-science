//go:build !release

package illumina

import (
	"bufio"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
)

// These tests compare each profile with the measurements of the real reads
// it was fitted to (200,000 pairs of its run) committed by
// scripts/acceptance/illumina_calibrate.sh. The raw reads are not needed.

var resultsRoot = filepath.Join("..", "..", "..", "scripts", "acceptance", "calibrate", "illumina", "results")

// resultsDir holds the measured tables of cur, the profile under test
// (forProfiles).
var (
	resultsDir = resultsRoot
	cur        = &profileDRR276626
)

// profileResults returns the directory of the measured tables of p.
func profileResults(p *Profile) string {
	switch {
	case p == &profileDRR276626:
		return resultsRoot
	case p == &profilePOOLED:
		// a pooled profile (illumina_calibrate.sh with several runs)
		return filepath.Join(resultsRoot, "profiles", "pooled")
	case len(p.Runs) > 0:
		return filepath.Join(resultsRoot, "profiles", p.Name)
	}
	return filepath.Join(resultsRoot, "profiles", p.Run.Accession)
}

// forProfiles runs f for every binned profile (the latent ones have
// their own tests, latent_calibration_test.go) as a subtest named after
// it, with resultsDir, cur and the measured read cells (loadReadCells) of
// that profile.
func forProfiles(t *testing.T, f func(t *testing.T, p *Profile)) {
	t.Helper()
	defer func() { resultsDir, cur = resultsRoot, &profileDRR276626 }()
	for _, p := range binnedProfiles() {
		t.Run(p.Name, func(t *testing.T) {
			resultsDir, cur = profileResults(p), p
			loadReadCells(t)
			f(t, p)
		})
	}
}

// binnedProfiles returns the profiles of the binned model (read classes).
func binnedProfiles() []*Profile {
	var out []*Profile
	for _, p := range profiles {
		if p.Read1.Latent == nil {
			out = append(out, p)
		}
	}
	return out
}

// readTSV returns the rows of a results table as maps from column name.
func readTSV(t *testing.T, name string) []map[string]string {
	t.Helper()
	f, err := os.Open(filepath.Join(resultsDir, name))
	if err != nil {
		t.Fatalf("measured table: %v", err)
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	sc.Scan()
	head := strings.Split(sc.Text(), "\t")
	var rows []map[string]string
	for sc.Scan() {
		row := map[string]string{}
		for i, v := range strings.Split(sc.Text(), "\t") {
			row[head[i]] = v
		}
		rows = append(rows, row)
	}
	if err := sc.Err(); err != nil {
		t.Fatal(err)
	}
	return rows
}

func num(t *testing.T, s string) float64 {
	t.Helper()
	v, err := strconv.ParseFloat(s, 64)
	if err != nil {
		t.Fatalf("%q: %v", s, err)
	}
	return v
}

// count is num for a count column that a table may lack (no Q2 calls in a
// run): 0 when s is empty.
func count(t *testing.T, s string) float64 {
	t.Helper()
	if s == "" {
		return 0
	}
	return num(t, s)
}

// realMate holds the measured statistics of one mate, bins indexed as in
// the profile's Bins.
type realMate struct {
	perCycle   [][]float64 // bin fractions per cycle
	lowCDF     []float64   // P(reads with <= k bases below the top bin)
	same       []float64   // P(bin at c+1 = bin at c | bin)
	meanQ, q30 float64
}

func loadReal(t *testing.T, bins []byte) [2]realMate { return loadRealWith(t, bins, true) }

// loadRealWith is loadReal, the per-read composition (read_composition.tsv,
// lowCDF) only with composition.
func loadRealWith(t *testing.T, bins []byte, composition bool) [2]realMate {
	nb := len(bins)
	var m [2]realMate
	for _, r := range readTSV(t, "cycle_quals.tsv") {
		i := int(num(t, r["mate"])) - 1
		n := num(t, r["bases"])
		f := make([]float64, nb)
		for b, q := range bins {
			f[b] = count(t, r["Q"+strconv.Itoa(int(q))]) / n
		}
		m[i].perCycle = append(m[i].perCycle, f)
	}
	if composition {
		counts := [2][]float64{make([]float64, 302), make([]float64, 302)}
		for _, r := range readTSV(t, "read_composition.tsv") {
			i := int(num(t, r["mate"])) - 1
			k := 0.0
			for _, q := range bins[:nb-1] {
				k += count(t, r["n_Q"+strconv.Itoa(int(q))])
			}
			counts[i][int(k)] += num(t, r["reads"])
		}
		for i := range m {
			total, acc := 0.0, 0.0
			for _, v := range counts[i] {
				total += v
			}
			for _, v := range counts[i] {
				acc += v
				m[i].lowCDF = append(m[i].lowCDF, acc/total)
			}
		}
	}
	from, same := [2][]float64{make([]float64, nb), make([]float64, nb)}, [2][]float64{make([]float64, nb), make([]float64, nb)}
	for _, r := range readTSV(t, "transitions.tsv") {
		i := int(num(t, r["mate"])) - 1
		a, b := binIn(bins, byte(num(t, r["from"]))), binIn(bins, byte(num(t, r["to"])))
		if a < 0 || b < 0 {
			t.Fatalf("transition Q%s to Q%s: not the profile's values %v", r["from"], r["to"], bins)
		}
		from[i][a] += num(t, r["count"])
		if a == b {
			same[i][a] += num(t, r["count"])
		}
	}
	for i := range m {
		m[i].same = make([]float64, nb)
		for b := range nb {
			if from[i][b] > 0 {
				m[i].same[b] = same[i][b] / from[i][b]
			}
		}
	}
	for _, r := range readTSV(t, "fastq_summary.tsv") {
		i := int(num(t, r["mate"])) - 1
		switch r["key"] {
		case "mean_q":
			m[i].meanQ = num(t, r["value"])
		case "frac_ge_q30":
			m[i].q30 = num(t, r["value"])
		case "alphabet_phred":
			for _, s := range strings.Split(r["value"], ",") {
				if binIn(bins, byte(num(t, s))) < 0 {
					t.Errorf("read %d: measured quality %s is not in the profile's bins %v", i+1, s, bins)
				}
			}
		}
	}
	return m
}

// Generated reads have the measured head of the profile's run (the leading
// cycles without the top bin; none on NovaSeq) and never write the top bin
// there, and the run's measured per-cycle bin frequencies (mean |Δ| over
// cycles < 0.0025 per bin, every cycle within 0.015: the smooth curve does
// not follow single-cycle features such as DRR276626 read 2 cycles
// 148-149, about 0.01 worse than their neighbours), the measured
// distribution of low-quality bases per read after the head (CDF within
// 0.02), the measured adjacent-cycle repeat rates of the lower
// bins (Q11 and Q25 on NovaSeq; within 0.01), mean quality (within 0.05)
// and ≥ Q30 fraction (within 0.003); read 2 is worse than read 1, as
// measured. calTol lists the tolerances of the other runs.
func TestCalibration_QualitiesMatchRun(t *testing.T) {
	forProfiles(t, testQualitiesMatch)
}

// qualTol are the tolerances of TestCalibration_QualitiesMatchRun: of the
// per-cycle fractions (mean |Δ| over cycles, largest |Δ|), the per-read
// CDF of low-quality bases, the repeat rates, mean Q and the ≥ Q30
// fraction.
type qualTol struct{ cycleMean, cycleWorst, cdf, same, meanQ, q30 float64 }

// calTol returns the tolerances of profile p: the other NovaSeq runs have
// more single-cycle structure than the smooth curves follow (DRR394916
// read 2 cycle 149, ERR15600747 read 2 cycle 147).
func calTol(p *Profile) qualTol {
	if p == &profileDRR276626 {
		return qualTol{0.0025, 0.015, 0.02, 0.01, 0.05, 0.003}
	}
	return qualTol{0.0035, 0.02, 0.02, 0.01, 0.05, 0.003}
}

func testQualitiesMatch(t *testing.T, pr *Profile) {
	bins := pr.Bins()
	nb := len(bins)
	tol := calTol(pr)
	real := loadReal(t, bins)
	const reads = 100000
	var genMean [2]float64
	// Without the homopolymer effect: the reads of humanBasesMate have more
	// runs of A or T than the runs' reads (0.00073–0.00081 of 8 or more per
	// position, against 0.00060–0.00068), so with it they would test the
	// reads, not the model. The effect is checked with reads from GRCh38
	// (TestCalibration_HomopolymerReads).
	for i, p := range []QualityParams{pr.Read1.WithoutHomopolymer(), pr.Read2.WithoutHomopolymer()} {
		rm := real[i]
		n := len(rm.perCycle)
		if n != pr.Run.ReadLength {
			t.Fatalf("read %d: %d measured cycles, want %d", i+1, n, pr.Run.ReadLength)
		}
		// the head: the measured leading cycles without the top bin
		h := 0
		for h < n && rm.perCycle[h][nb-1] == 0 {
			h++
		}
		if len(p.Head) != h {
			t.Errorf("read %d: a head of %d cycles, measured %d", i+1, len(p.Head), h)
		}
		s := generate(p, uint64(10+i), reads, n, func(r *rand.Rand, n int) []byte { return humanBasesMate(r, n, i) })
		for c := range min(h, len(p.Head)) {
			if k := s.perCycle[c][nb-1]; k > 0 {
				t.Errorf("read %d cycle %d: %d generated Q%d, which the run never writes there", i+1, c+1, k, bins[nb-1])
			}
		}
		for b := 1; b < nb; b++ {
			sum, worst, at := 0.0, 0.0, 0
			for c := range n {
				d := math.Abs(float64(s.perCycle[c][b])/reads - rm.perCycle[c][b])
				sum += d
				if d > worst {
					worst, at = d, c+1
				}
			}
			mean := sum / float64(n)
			t.Logf("read %d Q%d: mean |Δ| %.5f, max %.5f at cycle %d", i+1, bins[b], mean, worst, at)
			if mean > tol.cycleMean || worst > tol.cycleWorst {
				t.Errorf("read %d Q%d per-cycle fractions: mean |Δ| %.5f, max %.5f at cycle %d", i+1, bins[b], mean, worst, at)
			}
		}
		acc, worst, at := 0.0, 0.0, 0
		for k := 0; k <= n; k++ {
			acc += float64(s.lowCounts[k]) / reads
			if d := math.Abs(acc - rm.lowCDF[k]); d > worst {
				worst, at = d, k
			}
		}
		t.Logf("read %d: low-quality bases per read, max |ΔCDF| %.4f at %d", i+1, worst, at)
		if worst > tol.cdf {
			t.Errorf("read %d: per-read low-quality CDF differs by %.4f at %d bases", i+1, worst, at)
		}
		for b := 1; b < nb-1; b++ {
			got := float64(s.same[b]) / float64(s.from[b])
			t.Logf("read %d: P(Q%d|Q%d) %.4f, measured %.4f", i+1, bins[b], bins[b], got, rm.same[b])
			if math.Abs(got-rm.same[b]) > tol.same {
				t.Errorf("read %d: P(Q%d|Q%d) = %.4f, measured %.4f", i+1, bins[b], bins[b], got, rm.same[b])
			}
		}
		bases := float64(reads * n)
		genMean[i] = s.sum / bases
		q30 := 0.0
		for c := range n {
			for b, q := range bins {
				if q >= 30 {
					q30 += float64(s.perCycle[c][b])
				}
			}
		}
		q30 /= bases
		t.Logf("read %d: mean Q %.3f (measured %.3f), >=Q30 %.4f (measured %.4f)", i+1, genMean[i], rm.meanQ, q30, rm.q30)
		if math.Abs(genMean[i]-rm.meanQ) > tol.meanQ || math.Abs(q30-rm.q30) > tol.q30 {
			t.Errorf("read %d: mean Q %.3f, >=Q30 %.4f; measured %.3f, %.4f", i+1, genMean[i], q30, rm.meanQ, rm.q30)
		}
	}
	if !(real[0].meanQ > real[1].meanQ) || !(genMean[0] > genMean[1]) {
		t.Errorf("mean Q: measured R1 %.3f R2 %.3f, model R1 %.3f R2 %.3f; want R1 > R2 in both",
			real[0].meanQ, real[1].meanQ, genMean[0], genMean[1])
	}
}

// The substitution model reproduces the measured rates: per lower bin and
// block of 30 cycles, the mismatch rate against GRCh38 less the sample's
// variant rate is within 15 % of Rate (and within 5 % over all cycles); the
// top bin's rate (Q37 on NovaSeq) is the mate-overlap rate. The final cycle
// (151 or 150) is logged, not checked: on NovaSeq its Q25 rate is about 1.3
// times the curve's, which the model does not reproduce. errTol lists the
// tolerances of the other runs.
func TestCalibration_ErrorRatesMatchRun(t *testing.T) {
	forProfiles(t, func(t *testing.T, pr *Profile) { testErrorRatesMatch(t, pr.Errors, pr.Run.ReadLength, errTol(pr)) })
}

// errTol returns the relative tolerances of the measured substitution rate
// of each lower bin of profile p, over all cycles and per block of 30.
func errTol(p *Profile) func(q byte) (all, block float64) {
	return func(byte) (float64, float64) { return 0.05, 0.15 }
}

func testErrorRatesMatch(t *testing.T, e ErrorParams, n int, tol func(q byte) (all, block float64)) {
	lower := e.Bins[1 : len(e.Bins)-1]
	top := e.Bins[len(e.Bins)-1]
	variant := math.NaN()
	for _, r := range readTSV(t, "fit.tsv") {
		if r["param"] == "variant_rate" {
			variant = num(t, r["value"])
		}
	}
	if math.IsNaN(variant) {
		t.Fatal("fit.tsv has no variant_rate")
	}
	type acc struct{ aligned, mism, model float64 }
	blocks := map[[2]int]*acc{}
	all := map[int]*acc{}
	for _, r := range readTSV(t, "errors_cycle.tsv") {
		q, c := int(num(t, r["phred"])), int(num(t, r["cycle"]))
		if binIn(lower, byte(q)) < 0 {
			continue
		}
		a, k := num(t, r["aligned"]), num(t, r["mismatches"])
		m := e.Rate(byte(q), c-1) * a
		b := (c - 1) / 30
		if c >= n {
			b = 5 // the final cycle, logged only
		}
		for _, x := range []*acc{getAcc(blocks, [2]int{q, b}), getAcc(all, q)} {
			x.aligned += a
			x.mism += k
			x.model += m
		}
	}
	check := func(label string, x *acc, tol float64) {
		got := x.mism/x.aligned - variant
		want := x.model / x.aligned
		t.Logf("%s: measured %.5f (n=%.0f), model %.5f", label, got, x.aligned, want)
		if math.Abs(got-want) > tol*want {
			t.Errorf("%s: measured substitution rate %.5f, model %.5f", label, got, want)
		}
	}
	for q := range all {
		ta, tb := tol(byte(q))
		check("Q"+strconv.Itoa(q)+" all cycles", all[q], ta)
		for b := range 5 {
			check("Q"+strconv.Itoa(q)+" cycles from "+strconv.Itoa(30*b+1), getAcc(blocks, [2]int{q, b}), tb)
		}
		x := getAcc(blocks, [2]int{q, 5})
		t.Logf("Q%d final cycle: measured %.5f, model %.5f (not checked)", q, x.mism/x.aligned-variant, x.model/x.aligned)
	}
	for _, r := range readTSV(t, "errors_quality.tsv") {
		if r["mate"] == "both" && r["phred"] == strconv.Itoa(int(top)) {
			if got := num(t, r["overlap_rate"]); math.Abs(got-e.Top) > 1e-6 {
				t.Errorf("Q%d rate %v, measured overlap rate %v", top, e.Top, got)
			}
		}
	}
}

func getAcc[K comparable, V any](m map[K]*V, k K) *V {
	if m[k] == nil {
		m[k] = new(V)
	}
	return m[k]
}
