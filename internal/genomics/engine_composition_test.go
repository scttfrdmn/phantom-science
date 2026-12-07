//go:build !release

package genomics

// Sample composition (#48): copies of chrX, chrY and chrM, the sex of a
// VCF sample, a male's hemizygous genotypes, and what the manifest
// records.

import (
	"bytes"
	"encoding/json"
	"fmt"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// sexFixture writes a FASTA of the contigs (name, length) with random
// bases and returns its path and the bases.
func sexFixture(t *testing.T, contigs ...struct {
	name string
	n    int
}) (string, map[string][]byte) {
	t.Helper()
	r := rand.New(rand.NewPCG(48, 1))
	var buf bytes.Buffer
	seqs := map[string][]byte{}
	for _, c := range contigs {
		s := make([]byte, c.n)
		for i := range s {
			s[i] = "ACGT"[r.IntN(4)]
		}
		seqs[c.name] = s
		buf.WriteString(">" + c.name + "\n")
		for i := 0; i < len(s); i += 60 {
			buf.Write(s[i:min(i+60, len(s))])
			buf.WriteByte('\n')
		}
	}
	path := filepath.Join(t.TempDir(), "sex.fa")
	if err := os.WriteFile(path, buf.Bytes(), 0o600); err != nil {
		t.Fatal(err)
	}
	return path, seqs
}

type contigLen = struct {
	name string
	n    int
}

var sexContigs = []contigLen{{"chr1", 30000}, {"chr2", 20000}, {"chrX", 20000}, {"chrY", 10000}}

// compositionRun generates c to files and returns the truth table's reads
// per contig, the files and the log.
func compositionRun(t *testing.T, c types.SequencerConfig) (map[string]int, map[string][]byte, string) {
	t.Helper()
	c.OutputDir = t.TempDir()
	var log bytes.Buffer
	e := NewEngineLog(c, &log)
	defer e.Close()
	if err := e.Generate(); err != nil {
		t.Fatalf("generate: %v\n%s", err, log.String())
	}
	files := map[string][]byte{}
	counts := map[string]int{}
	entries, err := os.ReadDir(c.OutputDir)
	if err != nil {
		t.Fatal(err)
	}
	for _, d := range entries {
		data := mustRead(t, filepath.Join(c.OutputDir, d.Name()))
		files[d.Name()] = data
		if strings.HasSuffix(d.Name(), ".truth.tsv") {
			for _, row := range parseTruth(t, data) {
				counts[row.chrom]++
			}
		}
	}
	if len(counts) == 0 && c.ReferencePath != "" {
		t.Fatalf("no truth table in %v", sortedKeys(files))
	}
	return counts, files, log.String()
}

// Each contig gives reads in proportion to its A/C/G/T length times the
// sample's copies of it: two of the autosomes, a female's two chrX and no
// chrY, a male's one of each, and mito_copies of the built-in rCRS, which
// is added as chrM (16,568 A/C/G/T); sex none gives each contig by its
// length. Counts within 4 SD of the multinomial expectation.
func TestComposition_Copies(t *testing.T) {
	path, _ := sexFixture(t, sexContigs...)
	two := 2
	for _, tc := range []struct {
		sex    string
		mito   *int
		copies map[string]float64
	}{
		{types.SexFemale, &two, map[string]float64{"chr1": 2, "chr2": 2, "chrX": 2, "chrY": 0, "chrM": 2}},
		{"", &two, map[string]float64{"chr1": 2, "chr2": 2, "chrX": 2, "chrY": 0, "chrM": 2}},
		{types.SexMale, &two, map[string]float64{"chr1": 2, "chr2": 2, "chrX": 1, "chrY": 1, "chrM": 2}},
		{types.SexMale, nil, map[string]float64{"chr1": 2, "chr2": 2, "chrX": 1, "chrY": 1, "chrM": DefaultMitoCopies}},
		{types.SexNone, nil, map[string]float64{"chr1": 1, "chr2": 1, "chrX": 1, "chrY": 1}},
	} {
		t.Run(fmt.Sprintf("%s-%v", tc.sex, tc.mito != nil), func(t *testing.T) {
			c := refConfig(t, testReference{path: path})
			c.ReadsPerBatch, c.TotalBatches = 2000, 2
			c.Sample = types.SampleSpec{Sex: tc.sex, MitoCopies: tc.mito}
			got, _, log := compositionRun(t, c)
			length := map[string]float64{"chr1": 30000, "chr2": 20000, "chrX": 20000, "chrY": 10000, "chrM": 16568}
			var total float64
			for k, v := range tc.copies {
				total += v * length[k]
			}
			n := float64(c.ReadsPerBatch * c.TotalBatches)
			for k, v := range tc.copies {
				p := v * length[k] / total
				mean, sd := n*p, math.Sqrt(n*p*(1-p))
				if math.Abs(float64(got[k])-mean) > 4*sd+0.5 {
					t.Errorf("%s: %d reads, want %.0f ± %.0f", k, got[k], mean, 4*sd)
				}
			}
			if tc.sex != types.SexNone && !strings.Contains(log, "built-in rCRS (NC_012920.1) as chrM") {
				t.Errorf("log does not name the built-in rCRS:\n%s", log)
			}
		})
	}
}

// Sex none is the reads of releases before 0.19.0: every contig by its
// length. A reference without a chrX gets no composition either, so the
// same FASTA with chrX and chrY renamed gives the same reads by default.
func TestComposition_NoneIsByLength(t *testing.T) {
	path, seqs := sexFixture(t, sexContigs...)
	renamed, _ := sexFixture(t, contigLen{"chr1", 30000}, contigLen{"chr2", 20000}, contigLen{"chrQ", 20000}, contigLen{"chrR", 10000})
	for _, k := range []string{"chr1", "chr2"} {
		if !bytes.Equal(seqs[k], mustReadFASTA(t, renamed, k)) {
			t.Fatalf("fixtures differ on %s", k)
		}
	}
	c := refConfig(t, testReference{path: path})
	c.Sample.Sex = types.SexNone
	_, none, _ := compositionRun(t, c)
	c.ReferencePath, c.Sample = renamed, types.SampleSpec{}
	_, noX, log := compositionRun(t, c)
	if strings.Contains(log, "Sample:") {
		t.Errorf("composition applied without a chrX:\n%s", log)
	}
	compared := 0
	for name, data := range none {
		if strings.HasSuffix(name, ".fastq") {
			compared++
			if !bytes.Equal(data, noX[name]) {
				t.Errorf("%s: sex none differs from a reference without chrX", name)
			}
		}
	}
	if compared != 6 {
		t.Errorf("%d FASTQ files compared, want 6", compared)
	}
}

// mustReadFASTA returns contig name's bases from the FASTA at path.
func mustReadFASTA(t *testing.T, path, name string) []byte {
	t.Helper()
	var seq []byte
	in := false
	for _, line := range strings.Split(string(mustRead(t, path)), "\n") {
		if strings.HasPrefix(line, ">") {
			in = strings.TrimPrefix(line, ">") == name
			continue
		}
		if in {
			seq = append(seq, line...)
		}
	}
	return seq
}

// Composition keeps output a function of the seed: the same for any
// number of workers. The manifest records the resolved sex and copies, so
// that verify regenerates the run with them.
func TestComposition_WorkersAndManifest(t *testing.T) {
	path, _ := sexFixture(t, sexContigs...)
	c := refConfig(t, testReference{path: path})
	c.Workers = 1
	_, one, _ := compositionRun(t, c)
	c.Workers = 3
	_, three, _ := compositionRun(t, c)
	for name, data := range one {
		if name != manifest.FileName && !bytes.Equal(data, three[name]) {
			t.Errorf("%s differs between 1 and 3 workers", name)
		}
	}
	for _, tc := range []struct {
		sample types.SampleSpec
		sex    string
		mito   int
	}{{types.SampleSpec{}, types.SexFemale, DefaultMitoCopies}, {types.SampleSpec{Sex: types.SexMale}, types.SexMale, DefaultMitoCopies}, {types.SampleSpec{Sex: types.SexNone}, types.SexNone, -1}} {
		c.Sample = tc.sample
		_, files, _ := compositionRun(t, c)
		var m manifest.Manifest
		if err := json.Unmarshal(files[manifest.FileName], &m); err != nil {
			t.Fatal(err)
		}
		got := m.Config.Sample
		if got.Sex != tc.sex || (tc.mito < 0) != (got.MitoCopies == nil) || got.MitoCopies != nil && *got.MitoCopies != tc.mito {
			t.Errorf("%+v: manifest records %+v", tc.sample, got)
		}
	}
}

// A region is one contig: a female sample has no chrY to sample, a male
// one does; settings outside sample.Validate's are errors.
func TestComposition_RegionsAndErrors(t *testing.T) {
	path, _ := sexFixture(t, sexContigs...)
	c := refConfig(t, testReference{path: path})
	c.ReferenceRegion = "chrY:1-5000"
	if err := NewEngine(c).Generate(); err == nil || !strings.Contains(err.Error(), "female sample does not have") {
		t.Errorf("female sample on chrY: %v", err)
	}
	c.Sample.Sex = types.SexMale
	if got, _, _ := compositionRun(t, c); got["chrY"] != c.ReadsPerBatch*c.TotalBatches {
		t.Errorf("male sample on chrY: reads %v", got)
	}
	c.ReferenceRegion = ""
	for _, s := range []types.SampleSpec{{Sex: "XY"}, {Sex: types.SexNone, MitoCopies: new(int)}, {MitoCopies: ptr(-1)}} {
		c.Sample = s
		if err := NewEngine(c).Generate(); err == nil || !strings.Contains(err.Error(), "sample") {
			t.Errorf("%+v accepted: %v", s, err)
		}
	}
	// Without a reference the setting is checked, and has no effect.
	nc := binnedConfig(t.TempDir())
	nc.Sample.Sex = "unknown"
	if err := NewEngine(nc).Generate(); err == nil {
		t.Error("sample sex unknown accepted without a reference")
	}
}

func ptr(n int) *int { return &n }

// sexVCF writes a VCF of one sample S with the genotypes at chrom:pos and
// REF A, ALT C.
func sexVCF(t *testing.T, gts ...[3]string) string {
	t.Helper()
	var b strings.Builder
	b.WriteString("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
	for _, g := range gts {
		fmt.Fprintf(&b, "%s\t%s\t.\tA\tC\t.\t.\t.\tGT\t%s\n", g[0], g[1], g[2])
	}
	path := filepath.Join(t.TempDir(), "s.vcf")
	if err := os.WriteFile(path, []byte(b.String()), 0o600); err != nil {
		t.Fatal(err)
	}
	return path
}

// A VCF sample's sex is what its genotypes outside the pseudoautosomal
// regions show: haploid calls a male, heterozygous chrX calls (10 or more,
// a fifth of the ALT calls) a female; sample.sex contradicting them, or
// genotypes showing both, are errors; genotypes inside the PARs or on the
// autosomes show nothing.
func TestComposition_VCFSex(t *testing.T) {
	path, _ := sexFixture(t, sexContigs...)
	var haploid, het, par [][3]string
	for i := range 12 {
		pos := fmt.Sprint(5_000_000 + 1000*i)
		haploid = append(haploid, [3]string{"chrX", pos, "1"})
		het = append(het, [3]string{"chrX", pos, "0|1"})
		par = append(par, [3]string{"chrX", fmt.Sprint(100_000 + 1000*i), "1"}, [3]string{"chr1", pos, "0|1"})
	}
	for _, tc := range []struct {
		name string
		gts  [][3]string
		sex  string
		want string // the resolved sex, or an error's text
	}{
		{"haploid", haploid, "", types.SexMale},
		{"haploid-Y", [][3]string{{"chrY", "10000000", "0"}, {"chrY", "10001000", "1"}}, "", types.SexMale},
		{"het", het, "", types.SexFemale},
		{"par-and-autosomes", par, "", types.SexFemale},
		{"haploid-set-female", haploid, types.SexFemale, "is male by its genotypes"},
		{"het-set-male", het, types.SexMale, "is female by its genotypes"},
		{"het-set-none", het, types.SexNone, types.SexNone},
		{"both", append(append([][3]string{}, het...), [3]string{"chrY", "10000000", "1"}, [3]string{"chrY", "10001000", "1"}, [3]string{"chrY", "10002000", "1"}, [3]string{"chrX", "6000000", "1"},
			[3]string{"chrX", "6001000", "1"}, [3]string{"chrX", "6002000", "1"}, [3]string{"chrX", "6003000", "1"}, [3]string{"chrX", "6004000", "1"}, [3]string{"chrX", "6005000", "1"},
			[3]string{"chrX", "6006000", "1"}, [3]string{"chrX", "6007000", "1"}, [3]string{"chrX", "6008000", "1"}, [3]string{"chrX", "6009000", "1"}), "", "both a male's"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			c := refConfig(t, testReference{path: path})
			c.VariantsPath, c.VariantsSample, c.Sample.Sex = sexVCF(t, tc.gts...), "S", tc.sex
			e := NewEngineLog(c, &bytes.Buffer{})
			defer e.Close()
			err := e.checkExtensions()
			switch {
			case tc.want == types.SexMale || tc.want == types.SexFemale || tc.want == types.SexNone:
				if err != nil || e.config.Sample.Sex != tc.want {
					t.Errorf("sex %q, err %v; want %s", e.config.Sample.Sex, err, tc.want)
				}
			case err == nil || !strings.Contains(err.Error(), tc.want):
				t.Errorf("err %v, want %q", err, tc.want)
			}
		})
	}
}

// A male sample's genotypes on chrX outside the pseudoautosomal regions
// are haplotype 1's, on its one X: an ALT on haplotype 1 is on every read,
// one on haplotype 2 on none; a female sample has each on about half.
func TestComposition_MaleHemizygous(t *testing.T) {
	const xLen = 2_950_000
	path, seqs := sexFixture(t, contigLen{"chr1", 20000}, contigLen{"chrX", xLen})
	x := seqs["chrX"]
	const p1, p2 = 2_902_000, 2_903_000 // 1-based, outside every build's PARs
	vcf := filepath.Join(t.TempDir(), "s.vcf")
	alt := func(b byte) byte {
		if b == 'A' {
			return 'C'
		}
		return 'A'
	}
	body := "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" +
		fmt.Sprintf("chrX\t%d\tv1\t%c\t%c\t.\t.\t.\tGT\t0|1\n", p1, x[p1-1], alt(x[p1-1])) +
		fmt.Sprintf("chrX\t%d\tv2\t%c\t%c\t.\t.\t.\tGT\t1|0\n", p2, x[p2-1], alt(x[p2-1]))
	if err := os.WriteFile(vcf, []byte(body), 0o600); err != nil {
		t.Fatal(err)
	}
	for _, sex := range []string{types.SexMale, types.SexFemale} {
		c := refConfig(t, testReference{path: path})
		c.ReferenceRegion = "chrX:2900001-2905000"
		c.VariantsPath, c.VariantsSample, c.Sample.Sex = vcf, "S", sex
		_, files, log := compositionRun(t, c)
		alts, reads := map[string]int{}, map[string]int{}
		for name, data := range files {
			if !strings.HasSuffix(name, ".variants.tsv") {
				continue
			}
			for _, line := range strings.Split(strings.TrimSpace(string(data)), "\n")[1:] {
				f := strings.Split(line, "\t")
				reads[f[4]]++
				if f[7] == "ALT" {
					alts[f[4]]++
				}
			}
		}
		if sex == types.SexMale {
			if reads["v1"] != 0 || reads["v2"] < 50 || alts["v2"] != reads["v2"] || !strings.Contains(log, "planted as haplotype 1's") {
				t.Errorf("male: v1 (0|1) on %d reads, v2 (1|0) ALT on %d of %d\n%s", reads["v1"], alts["v2"], reads["v2"], log)
			}
			continue
		}
		for _, v := range []string{"v1", "v2"} {
			n, k := float64(reads[v]), float64(alts[v])
			if n < 50 || math.Abs(k-n/2) > 4*math.Sqrt(n/4) {
				t.Errorf("female: %s ALT on %v of %v reads, want about half", v, k, n)
			}
		}
	}
}

// compositionResults holds scripts/acceptance/illumina_composition.sh's
// tables.
var compositionResults = filepath.Join("..", "..", "scripts", "acceptance", "calibrate", "illumina", "results", "composition")

// compositionTable reads a two-or-more-column TSV of the composition
// results into rows keyed by their columns.
func compositionTable(t *testing.T, name string) []map[string]string {
	t.Helper()
	lines := strings.Split(strings.TrimSpace(string(mustRead(t, filepath.Join(compositionResults, name)))), "\n")
	head := strings.Split(lines[0], "\t")
	var rows []map[string]string
	for _, l := range lines[1:] {
		row := map[string]string{}
		for i, v := range strings.Split(l, "\t") {
			row[head[i]] = v
		}
		rows = append(rows, row)
	}
	return rows
}

// The shipped composition is the measured one
// (illumina_composition.sh, against the runs of illumina_sources.sh):
// DefaultMitoCopies is the fit; generated female and male samples have
// their copies of chrX and chrY; their mitochondrial share is the default
// profile's runs'; sex none gives the reads of before; and what is left is
// as the docs say: the runs' chrY has reads a female's too has.
func TestCalibration_Composition(t *testing.T) {
	fit := map[string]float64{}
	for _, r := range compositionTable(t, "composition_fit.tsv") {
		if v, err := strconv.ParseFloat(r["value"], 64); err == nil {
			fit[r["statistic"]] = v
		}
	}
	share := fit["mitochondrial_target"]
	copies := share / (1 - share) * fit["nuclear_male"] / fit["acgt_chrM"]
	if DefaultMitoCopies != int(math.Round(fit["mito_copies"])) || math.Abs(copies-fit["mito_copies"]) > 0.5 ||
		fit["acgt_chrM"] != 16568 || fit["nuclear_male"] != 2*fit["acgt_autosomes"]+fit["acgt_chrX"]+fit["acgt_chrY"] {
		t.Errorf("fit %v: %.1f copies, DefaultMitoCopies %d", fit, copies, DefaultMitoCopies)
	}
	v := map[string]float64{}
	for _, r := range compositionTable(t, "composition_compare.tsv") {
		x, err := strconv.ParseFloat(r["value"], 64)
		if err != nil {
			t.Fatalf("bad value %v", r)
		}
		v[r["set"]+"/"+r["mate"]+"/"+r["statistic"]] = x
	}
	within := func(what string, got, want, tol float64) {
		if math.Abs(got-want) > tol {
			t.Errorf("%s: %.4f, want %.4f ± %.4f", what, got, want, tol)
		}
	}
	f, m := "generated-grch38-female/", "generated-grch38-male/"
	// chrX and chrY: two of chrX and none of chrY, one of each; the
	// counts (MAPQ 30 or more, about 900 chrY reads of a male) are
	// within 4 SD.
	within("female chrX", v[f+"both/depth_chrX"], 1, 0.03)
	within("female chrY", v[f+"both/depth_chrY"], 0, 0)
	within("male chrX", v[m+"both/depth_chrX"], 0.5, 0.03)
	within("male chrY", v[m+"both/depth_chrY"], 0.5, 0.07)
	for _, run := range []string{"DRR276626", "DRR394916", "ERR15600747", "ERR12737258"} {
		within(run+" chrX against the male's", v[run+"/both/depth_chrX"], v[m+"both/depth_chrX"], 0.03)
		if d := v[run+"/both/depth_chrY"] - v[m+"both/depth_chrY"]; d < 0.03 || d > 0.3 {
			t.Errorf("%s chrY %.3f against the male's %.3f", run, v[run+"/both/depth_chrY"], v[m+"both/depth_chrY"])
		}
	}
	for _, run := range []string{"SRR30646135", "DRR260182"} {
		if y := v[run+"/both/depth_chrY"]; y < 0.05 || y > 0.09 {
			t.Errorf("%s (no Y) chrY %.3f, want the 0.06-0.08 background", run, y)
		}
	}
	// Mitochondria: the target share at a male's nuclear genome, a
	// female's larger one dilutes it; 4 SD of about 340 reads.
	for mate := range 2 {
		k := fmt.Sprintf("/%d/mitochondrial", mate+1)
		within("male mito"+k, v["generated-grch38-male"+k], share, 4*math.Sqrt(share/200000))
		fs := share * fit["nuclear_male"] / fit["nuclear_female"]
		within("female mito"+k, v["generated-grch38-female"+k], fs, 4*math.Sqrt(fs/200000))
	}
	if v["generated-grch38-none/both/reads_as_sources_generated_grch38"] != 1 ||
		v["generated-grch38-none/both/aligned_reads_moved_from_sources_generated_grch38"] > 100 {
		t.Errorf("sex none: not the reads of illumina_sources.sh's generated-grch38 (%v)", v)
	}
}
