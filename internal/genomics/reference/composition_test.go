//go:build !release

package reference_test

import (
	"crypto/sha256"
	"encoding/hex"
	"math"
	"math/rand/v2"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics/reference"
)

// WithCopies weights each contig by its A/C/G/T length times its copies
// (#48): contig shares within 4 SD of the multinomial expectation, none
// from a contig of 0 copies (whose bases stay readable), an added contig
// drawn at its share and listed, and the original sampler unchanged.
func TestSamplerWithCopies(t *testing.T) {
	path, want := writeFixture(t, t.TempDir(), []fixtureContig{
		{name: "chr1", length: 3000}, {name: "chrX", length: 2000}, {name: "chrY", length: 1000},
	}, 60, "\n", false)
	s := newSampler(t, path, "")
	before := draw(t, s, 3, 200, 50)
	mito := []byte(strings.Repeat("ACGTTGCA", 125)) // 1000 bases
	copies := map[string]int64{"chr1": 2, "chrX": 1, "chrY": 0, "chrM": 3}
	w, err := s.WithCopies(func(name string) int64 { return copies[name] }, reference.Extra{Name: "chrM", Seq: mito})
	if err != nil {
		t.Fatal(err)
	}
	weight := map[string]float64{"chr1": 6000, "chrX": 2000, "chrM": 3000}
	const draws = 20000
	got := map[string]int{}
	for _, f := range draw(t, w, 4, draws, 50) {
		got[f.chrom]++
	}
	for name, wt := range weight {
		p := wt / 11000
		mean, sd := draws*p, math.Sqrt(draws*p*(1-p))
		if math.Abs(float64(got[name])-mean) > 4*sd {
			t.Errorf("%s drawn %d times, want %.0f ± %.0f", name, got[name], mean, 4*sd)
		}
	}
	if got["chrY"] != 0 {
		t.Errorf("chrY (0 copies) drawn %d times", got["chrY"])
	}
	if b, err := w.Bases("chrY", 0, 10); err != nil || string(b) != string(want["chrY"][:10]) {
		t.Errorf("Bases of a 0-copy contig: %q, %v", b, err)
	}
	if b, err := w.Bases("chrM", 0, 8); err != nil || string(b) != "ACGTTGCA" {
		t.Errorf("Bases of the added contig: %q, %v", b, err)
	}
	if cs := w.Contigs(); len(cs) != 4 || cs[3] != (reference.Contig{Name: "chrM", Length: 1000}) {
		t.Errorf("contigs %v, want the FASTA's then chrM", cs)
	}
	if len(s.Contigs()) != 3 {
		t.Errorf("the original sampler gained contigs: %v", s.Contigs())
	}
	for i, f := range draw(t, s, 3, 200, 50) {
		if f != before[i] {
			t.Fatalf("the original sampler changed: draw %d %v, before %v", i, f, before[i])
		}
	}
	// Equal copies of every contig draw as the FASTA does: the contig
	// draw is over the same weights, times a constant.
	same, err := s.WithCopies(func(string) int64 { return 1 })
	if err != nil {
		t.Fatal(err)
	}
	for i, f := range draw(t, same, 3, 200, 50) {
		if f != before[i] {
			t.Fatalf("copies 1: draw %d %v, the FASTA's %v", i, f, before[i])
		}
	}
	if _, err := s.WithCopies(func(string) int64 { return 0 }); err == nil {
		t.Error("every contig at 0 copies accepted")
	}
	if _, err := s.WithCopies(func(string) int64 { return 1 }, reference.Extra{Name: "X", Seq: mito}); err == nil {
		t.Error("an extra contig the FASTA holds (X, chrX) accepted")
	}
	if n := w.LongestFragment(); n != 3000 {
		t.Errorf("LongestFragment %d, want chr1's 3000", n)
	}
	// A fragment only a 0-copy contig could hold is an error.
	noAuto, err := s.WithCopies(func(name string) int64 { return map[string]int64{"chrX": 2, "chrY": 1}[name] })
	if err != nil {
		t.Fatal(err)
	}
	if _, _, _, _, err := noAuto.Fragment(rand.New(rand.NewPCG(1, 2)), 2500); err == nil {
		t.Error("a 2500-base fragment drawn with only chrX (2000) and chrY (1000) weighted")
	}
}

// RCRS is NC_012920.1: 16,569 bases, the Cambridge numbering's N at 3107,
// and the sequence NCBI distributes (SHA-256 of the bases).
func TestRCRS(t *testing.T) {
	s := reference.RCRS()
	sum := sha256.Sum256(s)
	if len(s) != 16569 || s[3106] != 'N' || strings.Count(string(s), "N") != 1 || !strings.HasPrefix(string(s), "GATCACAGGTCTATCACCC") ||
		hex.EncodeToString(sum[:]) != "f156ff3f65bbcc80c7ebb9936dceb96b1477b4f8f535c4e1dbe7baea225cbc66" {
		t.Errorf("rCRS: %d bases, N at 3107 %q, sha256 %x", len(s), s[3106], sum)
	}
	s[0] = 'x'
	if reference.RCRS()[0] != 'G' {
		t.Error("RCRS returns a shared slice")
	}
}
