//go:build !release

package genomics

import (
	"bytes"
	"fmt"
	"math"
	"path/filepath"
	"sort"
	"strings"
	"testing"
)

// drawTally runs n allele draws of variants (sorted by descending position)
// in a 60-base window and counts how many draws planted each variant's ALT
// (by ID), and how many planted none. It fails when two planted ALTs
// overlap, or a REF is to be written for a site inside a planted ALT (such
// a site is not drawn).
func drawTally(t *testing.T, n int, variants []VariantRecord) (alts map[string]int, none, unmet int) {
	t.Helper()
	r := testRand()
	var d siteDraws
	alts = map[string]int{}
	for i := 0; i < n; i++ {
		unmet += d.draw(r, 0, 60, variants)
		if len(d.alts) == 0 {
			none++
		}
		for k, a := range d.alts {
			alts[a.v.ID]++
			for _, b := range d.alts[k+1:] { // b lies to the left
				if b.off+int64(len(b.v.Ref)) > a.off {
					t.Fatalf("draw %d: ALTs %s and %s overlap", i, a.v.ID, b.v.ID)
				}
			}
			for _, b := range d.refs {
				if b.off >= a.off && b.off < a.off+int64(len(a.v.Ref)) {
					t.Fatalf("draw %d: REF of %s written inside the ALT of %s", i, b.v.ID, a.v.ID)
				}
			}
		}
	}
	return alts, none, unmet
}

// within reports whether k successes of n are within 5 standard errors of
// a binomial proportion p (the draws are seeded, so this is not flaky; 5σ
// leaves room for any seed).
func within(k, n int, p float64) bool {
	sd := math.Sqrt(float64(n) * p * (1 - p))
	return math.Abs(float64(k)-float64(n)*p) <= 5*sd+1e-9
}

// Records at one position, as in a split multi-allelic site, are one
// categorical draw: ALT 1, ALT 2 and REF in proportions AF1, AF2 and
// 1 − AF1 − AF2. Before #41 the second record was never planted.
func TestDraw_SamePositionIsCategorical(t *testing.T) {
	const n = 40000
	vs := []VariantRecord{
		{ID: "alt1", Chromosome: "chr1", Position: 21, Ref: "A", Alt: "G", Freq: 0.3},
		{ID: "alt2", Chromosome: "chr1", Position: 21, Ref: "A", Alt: "T", Freq: 0.2},
	}
	alts, none, unmet := drawTally(t, n, vs)
	for _, c := range []struct {
		name string
		k    int
		p    float64
	}{{"alt1", alts["alt1"], 0.3}, {"alt2", alts["alt2"], 0.2}, {"REF", none, 0.5}} {
		if !within(c.k, n, c.p) {
			t.Errorf("%s in %d of %d draws, want %.0f", c.name, c.k, n, c.p*n)
		}
	}
	if unmet != 0 {
		t.Errorf("unmet = %d, want 0", unmet)
	}
}

// A SNV inside a deletion's span is planted at its own AF, and the deletion
// at its AF too, never on the same fragment. Before #41 one of the two was
// never planted. A chain of nested records (a deletion inside a longer
// deletion, a SNV inside both) keeps every AF, and an unrelated SNV to the
// right is unaffected.
func TestDraw_RecordInsideLongerREFKeepsItsAF(t *testing.T) {
	const n = 40000
	t.Run("snv in deletion", func(t *testing.T) {
		vs := []VariantRecord{ // descending position
			{ID: "snv", Chromosome: "chr1", Position: 23, Ref: "A", Alt: "G", Freq: 0.4},
			{ID: "del", Chromosome: "chr1", Position: 20, Ref: "AAAAAA", Alt: "A", Freq: 0.2},
		}
		alts, none, unmet := drawTally(t, n, vs)
		if !within(alts["snv"], n, 0.4) || !within(alts["del"], n, 0.2) || !within(none, n, 0.4) || unmet != 0 {
			t.Errorf("snv %d, del %d, neither %d of %d (want 0.4, 0.2, 0.4); unmet %d", alts["snv"], alts["del"], none, n, unmet)
		}
	})
	t.Run("nested chain", func(t *testing.T) {
		vs := []VariantRecord{
			{ID: "right", Chromosome: "chr1", Position: 40, Ref: "C", Alt: "T", Freq: 0.5},
			{ID: "snv", Chromosome: "chr1", Position: 17, Ref: "A", Alt: "G", Freq: 0.3},
			{ID: "inner", Chromosome: "chr1", Position: 14, Ref: "AAAAA", Alt: "A", Freq: 0.15},
			{ID: "outer", Chromosome: "chr1", Position: 10, Ref: strings.Repeat("A", 12), Alt: "A", Freq: 0.1},
		}
		alts, _, unmet := drawTally(t, n, vs)
		for _, v := range vs {
			if !within(alts[v.ID], n, v.Freq) {
				t.Errorf("%s (AF %g) in %d of %d draws", v.ID, v.Freq, alts[v.ID], n)
			}
		}
		if unmet != 0 {
			t.Errorf("unmet = %d, want 0", unmet)
		}
	})
}

// When overlapping AFs sum to more than 1 no draw can honour them: a site's
// records are scaled to sum to 1, a record covered by ALTs too often is
// capped, and every such draw is counted.
func TestDraw_InconsistentAFsAreCounted(t *testing.T) {
	const n = 20000
	alts, none, unmet := drawTally(t, n, []VariantRecord{
		{ID: "a", Chromosome: "chr1", Position: 21, Ref: "A", Alt: "G", Freq: 0.7},
		{ID: "b", Chromosome: "chr1", Position: 21, Ref: "A", Alt: "T", Freq: 0.6},
	})
	if unmet != n || none != 0 || !within(alts["a"], n, 0.7/1.3) || !within(alts["b"], n, 0.6/1.3) {
		t.Errorf("AF 0.7 + 0.6: a %d, b %d, REF %d of %d, unmet %d", alts["a"], alts["b"], none, n, unmet)
	}
	alts, _, unmet = drawTally(t, n, []VariantRecord{
		{ID: "snv", Chromosome: "chr1", Position: 23, Ref: "A", Alt: "G", Freq: 0.8},
		{ID: "del", Chromosome: "chr1", Position: 20, Ref: "AAAAAA", Alt: "A", Freq: 0.5},
	})
	// The deletion is drawn first; the SNV fits only where it is REF.
	if unmet != n || !within(alts["snv"], n, 0.5) || !within(alts["del"], n, 0.5) {
		t.Errorf("SNV 0.8 in deletion 0.5: snv %d, del %d of %d, unmet %d", alts["snv"], alts["del"], n, unmet)
	}
}

// Variants that do not overlap draw exactly as before #41: one
// r.Float64() < AF per variant, right to left, so output for them is
// unchanged.
func TestDraw_NonOverlappingIsBernoulli(t *testing.T) {
	vs := []VariantRecord{
		{ID: "c", Chromosome: "chr1", Position: 50, Ref: "A", Alt: "G", Freq: 0.5},
		{ID: "b", Chromosome: "chr1", Position: 30, Ref: "AC", Alt: "A", Freq: 0.3},
		{ID: "z", Chromosome: "chr1", Position: 20, Ref: "A", Alt: "C", Freq: 0},
		{ID: "a", Chromosome: "chr1", Position: 10, Ref: "A", Alt: "AT", Freq: 1},
	}
	r, want := testRand(), testRand()
	var d siteDraws
	for i := 0; i < 1000; i++ {
		d.draw(r, 0, 60, vs)
		var got, exp []string
		for _, a := range d.alts {
			got = append(got, a.v.ID)
		}
		for _, v := range vs {
			if want.Float64() < v.Freq {
				exp = append(exp, v.ID)
			}
		}
		if fmt.Sprint(got) != fmt.Sprint(exp) {
			t.Fatalf("draw %d: ALTs %v, Bernoulli draws give %v", i, got, exp)
		}
	}
	if r.Float64() != want.Float64() {
		t.Error("the draws consumed a different number of values")
	}
}

// Writing the drawn alleles. The deletion is drawn first. REF bases (region
// mode writes them over generated bases) go first, so a SNV drawn ALT
// inside a deletion drawn REF sits in the deletion's REF bases, and a
// deletion drawn ALT leaves the SNV undrawn. The log records both REFs when
// neither is ALT, and only the planted ALT otherwise.
func TestInjectAtPosition_NestedAllelesWritten(t *testing.T) {
	vs := []VariantRecord{
		{ID: "snv", Chromosome: "chr1", Position: 13, Ref: "A", Alt: "G", Freq: 0.5},
		{ID: "del", Chromosome: "chr1", Position: 10, Ref: "AAAAAA", Alt: "A", Freq: 0.4},
	}
	base := strings.Repeat("C", 30)
	seen := map[string]bool{}
	r := testRand()
	for i := 0; i < 200; i++ {
		log := &plantLog{}
		seq, qual, _ := injectAtPositionLog(r, []byte(base), bytes.Repeat([]byte{30}, 30), 0, vs, log, nil)
		var kinds []string
		for _, a := range log.alleles {
			kind := a.v.ID + ":REF"
			if a.alt {
				kind = a.v.ID + ":ALT"
			}
			kinds = append(kinds, kind)
		}
		sort.Strings(kinds)
		key := strings.Join(kinds, ",")
		var want string
		switch key {
		case "del:REF,snv:REF":
			want = base[:9] + "AAAAAA" + base[15:]
		case "snv:ALT":
			want = base[:9] + "AAAGAA" + base[15:]
		case "del:ALT":
			want = base[:9] + "A" + base[15:]
		default:
			t.Fatalf("draw %d: logged %q", i, key)
		}
		if string(seq) != want || len(qual) != len(seq) {
			t.Fatalf("draw %d (%s): %s, want %s", i, key, seq, want)
		}
		seen[key] = true
	}
	if len(seen) != 3 {
		t.Errorf("outcomes %v, want all three", seen)
	}
}

// File output with overlapping records in reference mode: every read is the
// reference fragment with its recorded alleles, a split multi-allelic site
// and a SNV inside a deletion keep their AFs, and the output is the same
// for any number of workers.
func TestVariants_OverlappingRecordsKeepTheirAF(t *testing.T) {
	ref := writeTestReference(t)
	c := refConfig(t, ref)
	c.ReferenceRegion = "chr2:2001-4000"
	c.ReadsPerBatch, c.TotalBatches = 2000, 4
	s := ref.seqs["chr2"]
	next := map[byte]byte{'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
	b := s[2499]
	vs := []VariantRecord{
		{ID: "m1", Chromosome: "chr2", Position: 2500, Ref: string(b), Alt: string(next[b]), Freq: 0.3},
		{ID: "m2", Chromosome: "chr2", Position: 2500, Ref: string(b), Alt: string(next[next[b]]), Freq: 0.2},
		{ID: "del", Chromosome: "chr2", Position: 3000, Ref: s[2999:3006], Alt: s[2999:3000], Freq: 0.2},
		{ID: "inner", Chromosome: "chr2", Position: 3003, Ref: s[3002:3003], Alt: string(next[s[3002]]), Freq: 0.4},
	}
	c.VariantsPath = writeVCF(t, vs)
	c.Workers = 1
	tree, e := runTree(t, c)
	if n := e.UnmetVariantDraws(); n != 0 {
		t.Errorf("unmet draws = %d, want 0", n)
	}

	// Fragments that hold a site's whole span, and what they carry there.
	counts := map[string]map[string]int{"2500": {}, "3000": {}}
	for batch := 1; batch <= c.TotalBatches; batch++ {
		r1name := filepath.Base(e.outputPath(batch, 1))
		rows := parseTruth(t, tree[filepath.Base(truthPath(e.outputPath(batch, 1)))])
		planted := map[string][]plantedRow{}
		for _, a := range parsePlanted(t, tree[strings.TrimSuffix(r1name, ".fastq")+".variants.tsv"]) {
			planted[a.name] = append(planted[a.name], a)
		}
		r1 := parseFASTQ(t, string(tree[r1name]))
		for i, row := range rows {
			frag := expectedFragment(t, ref, row, planted[row.name])
			if r1[i].seq != frag[:c.ReadLength] {
				t.Fatalf("batch %d read %d: R1 is not the fragment with its recorded alleles", batch, i)
			}
			holds := func(pos int64, n int) bool {
				return pos-1 >= row.start && pos-1+int64(n) <= row.start+int64(row.length)
			}
			carried := func(ids ...string) string {
				for _, a := range planted[row.name] {
					for _, id := range ids {
						if a.id == id && a.isAlt {
							return id
						}
					}
				}
				return "REF"
			}
			if holds(2500, 1) {
				counts["2500"][carried("m1", "m2")]++
			}
			if holds(3000, 7) {
				alts := 0
				for _, a := range planted[row.name] {
					if (a.id == "del" || a.id == "inner") && a.isAlt {
						alts++
					}
				}
				if alts > 1 {
					t.Fatalf("%s carries both the deletion and the SNV inside it", row.name)
				}
				counts["3000"][carried("del", "inner")]++
			}
		}
	}
	for site, want := range map[string]map[string]float64{
		"2500": {"m1": 0.3, "m2": 0.2, "REF": 0.5},
		"3000": {"del": 0.2, "inner": 0.4, "REF": 0.4},
	} {
		n := 0
		for _, k := range counts[site] {
			n += k
		}
		if n < 1000 {
			t.Fatalf("site %s: only %d fragments hold it", site, n)
		}
		for allele, p := range want {
			if !within(counts[site][allele], n, p) {
				t.Errorf("site %s: %s in %d of %d fragments, want %.0f", site, allele, counts[site][allele], n, p*float64(n))
			}
		}
		t.Logf("site %s: %v of %d", site, counts[site], n)
	}

	c.OutputDir, c.Workers = t.TempDir(), 8
	eight, _ := runTree(t, c)
	if len(eight) != len(tree) {
		t.Fatalf("%d files with 1 worker, %d with 8", len(tree), len(eight))
	}
	for name, data := range tree {
		if !bytes.Equal(data, eight[name]) {
			t.Errorf("%s differs between 1 and 8 workers", name)
		}
	}
}

// The unmet-draw count is taken once per written fragment: not again for
// read 2's file, which regenerates read 1's fragments, nor for units that
// a bases target discards or cuts. So it equals the fragments that carry
// the inconsistent site, whatever the number of workers.
func TestVariants_UnmetDrawsCountedOncePerFragment(t *testing.T) {
	ref := writeTestReference(t)
	s := ref.seqs["chr2"]
	next := map[byte]byte{'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
	b := s[2499]
	vs := []VariantRecord{ // AF 0.7 + 0.6 at one position: every draw is unmet
		{ID: "a", Chromosome: "chr2", Position: 2500, Ref: string(b), Alt: string(next[b]), Freq: 0.7},
		{ID: "b", Chromosome: "chr2", Position: 2500, Ref: string(b), Alt: string(next[next[b]]), Freq: 0.6},
	}
	var counts []int64
	for _, workers := range []int{1, 8} {
		c := refConfig(t, ref)
		c.ReferenceRegion = "chr2:2001-4000"
		c.VariantsPath = writeVCF(t, vs)
		c.TotalBatches, c.ReadsPerBatch = 0, 300
		c.TotalBases = 300 * 2 * 100 * 4.5 // cuts batch 5
		c.Workers = workers
		tree, e := runTree(t, c)
		rows := 0
		for name, data := range tree {
			if strings.HasSuffix(name, ".variants.tsv") {
				for _, a := range parsePlanted(t, data) {
					if a.pos == 2500 && a.isAlt {
						rows++
					}
				}
			}
		}
		if got := e.UnmetVariantDraws(); got != int64(rows) || rows < 100 {
			t.Errorf("%d workers: %d unmet draws, %d fragments carry the site", workers, got, rows)
		}
		counts = append(counts, e.UnmetVariantDraws())
	}
	if counts[0] != counts[1] {
		t.Errorf("unmet draws %v differ between 1 and 8 workers", counts)
	}
}
