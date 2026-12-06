//go:build !release

package illumina

import (
	"math"
	"path/filepath"
	"slices"
	"testing"
)

// srcRoot holds scripts/acceptance/illumina_sources.sh's tables: where the
// reads of the six runs come from, against reads generated from GRCh38's
// primary chromosomes and from T2T-CHM13v2.0 (#36).
var srcRoot = filepath.Join(resultsRoot, "sources")

// TestCalibration_Sources checks what the README and SCIENTIFIC_VALIDATION
// say of the reference a run generates from against the measured tables.
// Satellite reads (HSat2 and HSat3) are 17 to 31 times as common in the
// runs as in reads from GRCh38's primary chromosomes, and reads from CHM13
// have 1.6 to 2.8 times the runs' share; neither reference gives
// mitochondrial reads at the runs' share; a generated sample has two
// copies of X and of Y, where no run's Y is near the autosomes' depth and
// the runs with a Y have one X; and the classifiers do not move between
// the references.
func TestCalibration_Sources(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = srcRoot
	type key struct{ set, mate, statistic string }
	v := map[key]float64{}
	kind := map[string]string{}
	for _, r := range readTSV(t, "sources_compare.tsv") {
		v[key{r["set"], r["mate"], r["statistic"]}] = num(t, r["value"])
		kind[r["set"]] = r["kind"]
	}
	get := func(set, mate, stat string) float64 {
		x, ok := v[key{set, mate, stat}]
		if !ok {
			t.Fatalf("no %s %s %s in sources_compare.tsv", set, mate, stat)
		}
		return x
	}
	var runs []string
	for s, k := range kind {
		if k == "real" {
			runs = append(runs, s)
		}
	}
	slices.Sort(runs)
	if len(runs) != 6 {
		t.Fatalf("%d runs in sources_compare.tsv, want 6", len(runs))
	}
	for _, mate := range []string{"1", "2"} {
		g38, t2t := get("generated-grch38", mate, "satellite"), get("generated-chm13", mate, "satellite")
		m38, mt2t := get("generated-grch38", mate, "mitochondrial"), get("generated-chm13", mate, "mitochondrial")
		tv38, tvt2t := 0.0, 0.0
		for _, r := range runs {
			sat, mt := get(r, mate, "satellite"), get(r, mate, "mitochondrial")
			t.Logf("%s read %s: satellite %.4f (GRCh38 %.4f, CHM13 %.4f), mitochondrial %.5f (%.5f, %.5f)", r, mate, sat, g38, t2t, mt, m38, mt2t)
			if !(sat >= 15*g38 && t2t >= 1.4*sat) {
				t.Errorf("%s read %s: satellite reads %.4f, generated from GRCh38 %.4f and from CHM13 %.4f", r, mate, sat, g38, t2t)
			}
			if !(mt >= 10*max(m38, mt2t)) {
				t.Errorf("%s read %s: mitochondrial reads %.5f, generated %.5f and %.5f", r, mate, mt, m38, mt2t)
			}
			tv38 += get(r, mate, "kmer_tv_grch38") / float64(len(runs))
			tvt2t += get(r, mate, "kmer_tv_chm13") / float64(len(runs))
		}
		t.Logf("read %s: the runs' 4-mer distance from GRCh38's reads %.4f, from CHM13's %.4f", mate, tv38, tvt2t)
		if !(math.Abs(tv38-tvt2t) <= 0.002) {
			t.Errorf("read %s: the runs' 4-mer distance %.4f from GRCh38's reads, %.4f from CHM13's", mate, tv38, tvt2t)
		}
	}
	for _, g := range []string{"generated-grch38", "generated-chm13"} {
		if x, y := get(g, "both", "depth_chrX"), get(g, "both", "depth_chrY"); !(x >= 0.95 && y >= 0.95) {
			t.Errorf("%s: chrX depth %.3f, chrY %.3f of the autosomes' (over GRCh38's reads)", g, x, y)
		}
	}
	for _, r := range runs {
		x, y := get(r, "both", "depth_chrX"), get(r, "both", "depth_chrY")
		t.Logf("%s: chrX depth %.3f, chrY %.3f of generated reads'", r, x, y)
		if !(y <= 0.8) {
			t.Errorf("%s: chrY depth %.3f, near a generated sample's", r, y)
		}
		if y >= 0.4 && !(math.Abs(x-0.5) <= 0.05) {
			t.Errorf("%s: a Y (depth %.3f) and chrX depth %.3f, not one X", r, y, x)
		}
	}
	for _, r := range readTSV(t, "classifier_sources.tsv") {
		if c := num(t, r["change"]); !(math.Abs(c) <= 0.01) {
			t.Errorf("%s read %s %s: accuracy %s from GRCh38, %s from CHM13", r["run"], r["read"], r["features"], r["accuracy_grch38"], r["accuracy_chm13"])
		}
	}
}
