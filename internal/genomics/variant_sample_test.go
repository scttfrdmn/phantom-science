//go:build !release

package genomics

import (
	"bytes"
	"fmt"
	"io/fs"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// A sample's alleles follow the read's haplotype: "0|1" is ALT on
// haplotype 2 only and "1|0" on haplotype 1 only, so two nearby sites
// phased apart are never both ALT; "1|1" is always ALT; a "1|2" site
// carries ALT 1 on haplotype 1 and ALT 2 on haplotype 2. Each draw takes
// one value from the stream, and the haplotypes are drawn half and half.
func TestDrawHaplotype_AllelesFollowTheHaplotype(t *testing.T) {
	vs := []VariantRecord{ // descending position
		{ID: "multi1", Position: 30, Ref: "A", Alt: "G", Haps: 1},
		{ID: "multi2", Position: 30, Ref: "A", Alt: "T", Haps: 2},
		{ID: "hom", Position: 20, Ref: "A", Alt: "C", Haps: 3},
		{ID: "hap1", Position: 15, Ref: "A", Alt: "G", Haps: 1},
		{ID: "hap2", Position: 10, Ref: "A", Alt: "G", Haps: 2},
	}
	const n = 20000
	r, ref := testRand(), testRand()
	d := siteDraws{genotyped: true}
	hap2 := 0
	for i := 0; i < n; i++ {
		if conflicts := d.draw(r, 0, 60, vs); conflicts != 0 {
			t.Fatalf("draw %d: %d conflicts", i, conflicts)
		}
		if want := ref.IntN(2); d.hap != want {
			t.Fatalf("draw %d: haplotype %d, the stream's next IntN(2) is %d", i, d.hap, want)
		}
		hap2 += d.hap
		alts, refs := map[string]bool{}, map[string]bool{}
		for _, a := range d.alts {
			alts[a.v.ID] = true
		}
		for _, a := range d.refs {
			refs[a.v.ID] = true
		}
		want := map[int][]string{0: {"multi1", "hom", "hap1"}, 1: {"multi2", "hom", "hap2"}}[d.hap]
		if len(alts) != len(want) {
			t.Fatalf("draw %d (haplotype %d): ALTs %v, want %v", i, d.hap+1, alts, want)
		}
		for _, id := range want {
			if !alts[id] {
				t.Fatalf("draw %d (haplotype %d): ALTs %v, want %v", i, d.hap+1, alts, want)
			}
		}
		other := map[int]string{0: "hap2", 1: "hap1"}[d.hap]
		if !refs[other] || len(refs) != 1 {
			t.Fatalf("draw %d (haplotype %d): REFs %v, want %s", i, d.hap+1, refs, other)
		}
	}
	if !within(hap2, n, 0.5) {
		t.Errorf("haplotype 2 in %d of %d draws", hap2, n)
	}
}

// Two ALTs that overlap on one haplotype (not in a well-formed phased VCF)
// are not both planted: the right one is, and the other is counted.
func TestDrawHaplotype_OverlapOnOneHaplotypeCounted(t *testing.T) {
	vs := []VariantRecord{
		{ID: "snv", Position: 23, Ref: "A", Alt: "G", Haps: 1},
		{ID: "del", Position: 20, Ref: "AAAAAA", Alt: "A", Haps: 1},
	}
	d := siteDraws{genotyped: true}
	r := testRand()
	for i := 0; i < 200; i++ {
		conflicts := d.draw(r, 0, 60, vs)
		switch {
		case d.hap == 0 && (conflicts != 1 || len(d.alts) != 1 || d.alts[0].v.ID != "snv"):
			t.Fatalf("haplotype 1: conflicts %d, ALTs %+v", conflicts, d.alts)
		case d.hap == 1 && (conflicts != 0 || len(d.alts) != 0 || len(d.refs) != 2):
			t.Fatalf("haplotype 2: conflicts %d, ALTs %+v, REFs %+v", conflicts, d.alts, d.refs)
		}
	}
}

// parseGT reads haploid and diploid genotypes, phased or not, with missing
// alleles, and rejects others.
func TestParseGT(t *testing.T) {
	for _, c := range []struct {
		gt             string
		h1, h2         int
		phased, wantOK bool
	}{
		{"0|1", 0, 1, true, true}, {"1|0", 1, 0, true, true}, {"1/1", 1, 1, false, true},
		{"0/1", 0, 1, false, true}, {"2|1", 2, 1, true, true}, {"1", 1, 1, true, true},
		{".|1", -1, 1, true, true}, {"./.", -1, -1, false, true}, {".", -1, -1, true, true},
		{"0|1|1", 0, 0, false, false}, {"a|1", 0, 0, false, false}, {"-1|0", 0, 0, false, false}, {"", 0, 0, false, false},
	} {
		h1, h2, phased, ok := parseGT(c.gt)
		if ok != c.wantOK || (ok && (h1 != c.h1 || h2 != c.h2 || phased != c.phased)) {
			t.Errorf("parseGT(%q) = %d, %d, %v, %v; want %d, %d, %v, %v", c.gt, h1, h2, phased, ok, c.h1, c.h2, c.phased, c.wantOK)
		}
	}
}

// sampleVCF writes a VCF with samples S1 and S2 and GT/DP FORMAT fields:
// each record is CHROM, POS, ID, REF, ALT, S1's GT, S2's GT.
func sampleVCF(t *testing.T, recs [][7]string) string {
	t.Helper()
	var b strings.Builder
	b.WriteString("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
	b.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n")
	for _, r := range recs {
		fmt.Fprintf(&b, "%s\t%s\t%s\t%s\t%s\t.\tPASS\tAF=0.5\tGT:DP\t%s:30\t%s:31\n", r[0], r[1], r[2], r[3], r[4], r[5], r[6])
	}
	path := filepath.Join(t.TempDir(), "calls.vcf")
	if err := os.WriteFile(path, []byte(b.String()), 0o600); err != nil {
		t.Fatal(err)
	}
	return path
}

// With a sample, the loader keeps only the ALTs the sample carries, with
// their haplotypes and genotype, counts unphased hets, missing alleles,
// symbolic ALTs the sample carries and unplaced ALTs, and fails for a
// sample that is not in the VCF.
func TestLoadVariantsVCF_Sample(t *testing.T) {
	path := sampleVCF(t, [][7]string{
		{"chr1", "100", "het", "A", "G", "0|0", "0|1"},
		{"chr1", "110", "s1only", "A", "G", "1|1", "0|0"},
		{"chr1", "120", "hom", "C", "T", "0|0", "1/1"},
		{"chr1", "130", "multi", "C", "A,T", "0|0", "2|1"},
		{"chr1", "140", "unphased", "G", "A", "0|0", "0/1"},
		{"chr1", "150", "missing", "G", "A", "0|0", ".|1"},
		{"chr1", "160", "sv", "G", "<DEL>", "0|0", "1|0"},
		{"chr1", "170", "sv_s1", "G", "<DEL>", "1|1", "0|0"},
		{"chr1", "x", "nopos", "G", "A", "0|0", "1|1"},
		{"chr1", "180", "haploid", "T", "C", "0", "1"},
	})
	vs, st, err := loadVariantsVCF(path, "S2")
	if err != nil {
		t.Fatal(err)
	}
	var got []string
	for _, v := range vs {
		got = append(got, fmt.Sprintf("%s:%s:%d:%s", v.ID, v.Alt, v.Haps, v.GT))
	}
	want := "het:G:2:0|1 hom:T:3:1/1 multi:A:2:2|1 multi:T:1:2|1 missing:A:2:.|1 haploid:C:3:1"
	if strings.Join(got, " ") != want {
		t.Errorf("kept %v, want %s", got, want)
	}
	if st.unphased.n != 1 || st.unphased.first != "chr1:140 0/1" || st.missing != 1 || st.skipped.n != 1 || st.unplaced != 1 {
		t.Errorf("stats %+v", st)
	}
	if _, _, err := loadVariantsVCF(path, "S3"); err == nil || !strings.Contains(err.Error(), `sample "S3" is not in the VCF (2 samples)`) {
		t.Errorf("unknown sample: err = %v", err)
	}
}

// File output of a sample's genotypes in reference mode (#42): every
// fragment carries one haplotype's alleles, recorded with the genotype and
// haplotype in the variants table; sites phased apart are never ALT on one
// fragment, "1|1" always is, "0|0" never appears; the haplotypes are drawn
// half and half; reads are the reference with their recorded alleles; the
// output is the same for any number of workers; and the manifest records
// the sample, so Regenerate reproduces the run.
func TestVariants_SampleGenotypes(t *testing.T) {
	ref := writeTestReference(t)
	c := refConfig(t, ref)
	c.ReferenceRegion = "chr2:2001-4000"
	c.ReadsPerBatch, c.TotalBatches = 1500, 2
	s := ref.seqs["chr2"]
	next := map[byte]byte{'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}
	snv := func(pos int, id, gt string) [7]string {
		return [7]string{"chr2", strconv.Itoa(pos), id, s[pos-1 : pos], string(next[s[pos-1]]), "1|1", gt}
	}
	c.VariantsPath = sampleVCF(t, [][7]string{
		snv(2300, "a", "0|1"),
		snv(2310, "b", "1|0"), // phased apart from a, in the same reads
		snv(2600, "hom", "1|1"),
		snv(2700, "none", "0|0"),
		{"chr2", "2800", "multi", s[2799:2800], string(next[s[2799]]) + "," + string(next[next[s[2799]]]), "0|0", "1|2"},
		{"chr2", "3000", "del", s[2999:3006], s[2999:3000], "0|0", "0|1"},
		snv(3003, "inner", "1|0"), // inside the deletion, on the other haplotype
		snv(3200, "unphased_hom", "1/1"),
	})
	c.VariantsSample = "S2"
	var log bytes.Buffer
	e := NewEngineLog(c, &log)
	t.Cleanup(e.Close)
	if err := e.Generate(); err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(log.String(), "Loaded 8 ALT alleles of sample S2") || strings.Contains(log.String(), "were not planted") {
		t.Errorf("log: %s", log.String())
	}
	tree := outputTree(t, c.OutputDir)
	gts := map[string][2]string{} // id -> the alleles of haplotypes 1 and 2 ("" for REF)
	for id, h := range map[string][2]string{"a": {"", "A"}, "b": {"A", ""}, "hom": {"A", "A"}, "multi": {"1", "2"},
		"del": {"", "A"}, "inner": {"A", ""}, "unphased_hom": {"A", "A"}} {
		gts[id] = h
	}
	hap2, frags := 0, 0
	for batch := 1; batch <= c.TotalBatches; batch++ {
		r1name := filepath.Base(e.outputPath(batch, 1))
		vname := strings.TrimSuffix(r1name, ".fastq") + ".variants.tsv"
		data := tree[vname]
		if !bytes.HasPrefix(data, []byte(variantsHeaderGT)) {
			t.Fatalf("%s does not start with the genotype header", vname)
		}
		rows := parseTruth(t, tree[filepath.Base(truthPath(e.outputPath(batch, 1)))])
		planted := map[string][]plantedRow{}
		haps := map[string]string{}
		for _, line := range strings.Split(strings.TrimSpace(string(data)), "\n")[1:] {
			f := strings.Split(line, "\t")
			if len(f) != 11 {
				t.Fatalf("bad line %q", line)
			}
			if h, ok := haps[f[0]]; ok && h != f[10] {
				t.Fatalf("%s: rows of haplotypes %s and %s", f[0], h, f[10])
			}
			haps[f[0]] = f[10]
			h := f[10]
			if h != "1" && h != "2" {
				t.Fatalf("bad haplotype in %q", line)
			}
			id, isAlt := f[4], f[7] == "ALT"
			want, ok := gts[id]
			if !ok {
				t.Fatalf("%s planted: %q", id, line)
			}
			carries := want[h[0]-'1']
			switch {
			case id == "multi":
				if !isAlt || (carries == "1") != (f[6] == string(next[s[2799]])) {
					t.Fatalf("multi-allelic site on haplotype %s: %q", h, line)
				}
			case isAlt != (carries != ""):
				t.Fatalf("%s on haplotype %s: %q", id, h, line)
			}
			// Reuse the 9-column parser for the reconstruction.
			planted[f[0]] = append(planted[f[0]], parsePlanted(t, []byte(variantsHeader+strings.Join(f[:9], "\t")+"\n"))...)
		}
		r1 := parseFASTQ(t, string(tree[r1name]))
		for i, row := range rows {
			frag := expectedFragment(t, ref, row, planted[row.name])
			if r1[i].seq != frag[:c.ReadLength] {
				t.Fatalf("batch %d read %d: R1 is not the fragment with its recorded alleles", batch, i)
			}
			if h, ok := haps[row.name]; ok {
				frags++
				if h == "2" {
					hap2++
				}
			}
		}
	}
	if frags < 1000 || !within(hap2, frags, 0.5) {
		t.Errorf("haplotype 2 in %d of %d fragments with variants", hap2, frags)
	}

	m := e.Manifest()
	if m.Config.VariantsSample != "S2" {
		t.Errorf("manifest config variants_sample = %q", m.Config.VariantsSample)
	}
	c8 := c
	c8.OutputDir, c8.Workers = t.TempDir(), 8
	eight, _ := runTree(t, c8)
	if len(eight) != len(tree) {
		t.Errorf("%d files with 1 worker, %d with 8", len(tree), len(eight))
	}
	for name, data := range tree {
		if !bytes.Equal(data, eight[name]) {
			t.Errorf("%s differs between 1 and 8 workers", name)
		}
	}

	var files []RunFile
	var want []string
	n := 0
	for _, o := range m.Outputs {
		if o.Role != manifest.RoleFASTQ {
			continue
		}
		for _, r := range parseFASTQ(t, string(tree[filepath.Base(o.Path)])) {
			want = append(want, r.seq)
		}
		files = append(files, RunFile{FlowCell: 1, Batch: n/2 + 1, Mate: n%2 + 1, Reads: int(o.Reads)})
		n++
	}
	cfg := m.Config
	cfg.Seed, cfg.ReferencePath, cfg.VariantsPath = m.Seed, ref.path, c.VariantsPath
	var got []string
	if _, err := NewEngineLog(cfg, nil).Regenerate(RegenOptions{Files: files, Variants: m.Variants, Reference: m.Reference}, func(_ RunFile, seq []byte) error {
		got = append(got, string(seq))
		return nil
	}); err != nil {
		t.Fatal(err)
	}
	if strings.Join(got, "\n") != strings.Join(want, "\n") {
		t.Errorf("Regenerate: %d reads differ from the run's %d", len(got), len(want))
	}
}

// outputTree returns every file under dir (relative path → content).
func outputTree(t *testing.T, dir string) map[string][]byte {
	t.Helper()
	tree := map[string][]byte{}
	err := filepath.WalkDir(dir, func(path string, d fs.DirEntry, err error) error {
		if err != nil || d.IsDir() {
			return err
		}
		rel, _ := filepath.Rel(dir, path)
		tree[filepath.ToSlash(rel)] = mustRead(t, path)
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	return tree
}

// A sample with an unphased heterozygous genotype, a sample not in the
// VCF, and a sample without a VCF all fail before anything is written.
func TestVariants_SampleErrors(t *testing.T) {
	ref := writeTestReference(t)
	s := ref.seqs["chr2"]
	path := sampleVCF(t, [][7]string{{"chr2", "2300", "x", s[2299:2300], "A", "0|0", "0/1"}})
	for name, set := range map[string]func(*types.SequencerConfig){
		"unphased heterozygous": func(c *types.SequencerConfig) { c.VariantsPath, c.VariantsSample = path, "S2" },
		"is not in the VCF":     func(c *types.SequencerConfig) { c.VariantsPath, c.VariantsSample = path, "S9" },
		"needs variants_path":   func(c *types.SequencerConfig) { c.VariantsSample = "S2" },
	} {
		c := refConfig(t, ref)
		c.ReferenceRegion = "chr2:2001-4000"
		c.OutputDir = filepath.Join(t.TempDir(), "out")
		set(&c)
		if err := NewEngineLog(c, nil).Generate(); err == nil || !strings.Contains(err.Error(), name) {
			t.Errorf("%s: err = %v", name, err)
		}
		if _, err := os.Stat(c.OutputDir); !os.IsNotExist(err) {
			t.Errorf("%s: output directory created", name)
		}
	}
}
