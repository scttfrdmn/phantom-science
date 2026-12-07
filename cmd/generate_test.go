//go:build !release
// +build !release

package cmd

import (
	"bytes"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics"
	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/spf13/pflag"
)

// setGenerateFlags sets generate flags for one test and restores them after.
func setGenerateFlags(t *testing.T, kv map[string]string) {
	t.Helper()
	t.Cleanup(func() {
		generateCmd.Flags().VisitAll(func(f *pflag.Flag) {
			if f.Changed {
				_ = f.Value.Set(f.DefValue)
				f.Changed = false
			}
		})
	})
	for k, v := range kv {
		if err := generateCmd.Flags().Set(k, v); err != nil {
			t.Fatalf("set --%s: %v", k, err)
		}
	}
}

func writeGenerateConfig(t *testing.T, readLength, reads int) string {
	t.Helper()
	dir := t.TempDir()
	path := filepath.Join(dir, "seq.json")
	cfg := fmt.Sprintf(`{"sample_name":"CLI","lane":1,"output_dir":%q,"read_length":%d,"reads_per_batch":%d,"total_batches":1,"base_quality":35,"quality_decay":0.1}`,
		filepath.Join(dir, "out"), readLength, reads)
	if err := os.WriteFile(path, []byte(cfg), 0o600); err != nil {
		t.Fatal(err)
	}
	return path
}

func TestGenerateCommand_NewFlags(t *testing.T) {
	for _, name := range []string{"seed", "platform", "read-length-dist", "read-length-n50", "read-length-median",
		"read-length-mean", "read-length-sd", "basecaller-tier", "quality-model", "illumina-profile", "illumina-errors", "illumina-channels", "illumina-homopolymer", "illumina-gc-quality", "insert-size-mean", "insert-size-sd", "compress", "region", "reference", "strict-ref", "sex", "mito-copies", "truth", "total-bases", "total-reads", "workers", "flow-cells", "output"} {
		if generateCmd.Flags().Lookup(name) == nil {
			t.Errorf("generateCmd should have --%s flag", name)
		}
	}
}

func TestParseRegion(t *testing.T) {
	r, err := genomics.ParseRegion("chr7:1,001-2,000")
	if err != nil || r.Chromosome != "chr7" || r.Start != 1000 || r.End != 2000 {
		t.Errorf("parseRegion = %+v, %v", r, err)
	}
	for _, bad := range []string{"chr7", "chr7:10", "chr7:0-5", "chr7:9-5", ":1-5", "chr7:a-b"} {
		if _, err := genomics.ParseRegion(bad); err == nil {
			t.Errorf("genomics.ParseRegion(%q) should fail", bad)
		}
	}
}

func TestParseBaseCount(t *testing.T) {
	for in, want := range map[string]int64{"140G": 140e9, "1.5m": 1.5e6, "1000": 1000, "2T": 2e12, "3k": 3000} {
		if got, err := parseBaseCount(in); err != nil || got != want {
			t.Errorf("parseBaseCount(%q) = %d, %v; want %d", in, got, err, want)
		}
	}
	for _, bad := range []string{"", "G", "-5", "x1"} {
		if _, err := parseBaseCount(bad); err == nil {
			t.Errorf("parseBaseCount(%q) should fail", bad)
		}
	}
}

func TestResolveStreamRegion(t *testing.T) {
	vs := []genomics.VariantRecord{
		{Chromosome: "chr1", Position: 500, Ref: "A", Alt: "T"},
		{Chromosome: "chr1", Position: 700, Ref: "ACG", Alt: "A"},
		{Ref: "C", Alt: "G"}, // position-blind: ignored for the span
	}
	r, err := genomics.ResolveVariantRegion(vs, "", 100)
	if err != nil || r == nil || r.Chromosome != "chr1" || r.Start != 399 || r.End != 802 {
		t.Errorf("span region = %+v, %v; want chr1 [399, 802)", r, err)
	}
	r, _ = genomics.ResolveVariantRegion(vs[:1], "", 1000)
	if r.Start != 0 {
		t.Errorf("region start not clamped at 0: %+v", r)
	}
	if r, err := genomics.ResolveVariantRegion(vs[2:], "", 100); r != nil || err != nil {
		t.Errorf("position-blind variants: got %+v, %v; want nil", r, err)
	}
	multi := append(append([]genomics.VariantRecord(nil), vs...), genomics.VariantRecord{Chromosome: "chr2", Position: 5, Ref: "A", Alt: "C"})
	if _, err := genomics.ResolveVariantRegion(multi, "", 100); err == nil || !strings.Contains(err.Error(), "--region") {
		t.Errorf("multiple chromosomes: err = %v, want a --region hint", err)
	}
	if r, err := genomics.ResolveVariantRegion(multi, "chr2:1-500", 100); err != nil || r.Chromosome != "chr2" || r.Start != 0 || r.End != 500 {
		t.Errorf("--region: %+v, %v", r, err)
	}
	if _, err := genomics.ResolveVariantRegion(nil, "chr2:1-50", 100); err == nil {
		t.Error("--region shorter than a read should fail")
	}
}

// generate --stdout with a positioned VCF places reads around the variants
// and writes each allele at its exact coordinate.
func TestGenerateStdout_PositionedVCF(t *testing.T) {
	const readLength = 50
	vcf := filepath.Join(t.TempDir(), "pos.vcf")
	body := "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
		"chr3\t1000\t.\tA\tAGGGGGGGG\t.\t.\tAF=1\n" +
		"chr3\t1030\t.\tC\tT\t.\t.\tAF=0\n"
	if err := os.WriteFile(vcf, []byte(body), 0o600); err != nil {
		t.Fatal(err)
	}
	truth := filepath.Join(t.TempDir(), "reads.truth.tsv")
	setGenerateFlags(t, map[string]string{
		"config": writeGenerateConfig(t, readLength, 400), "stdout": "true", "variants": vcf, "seed": "11",
		"illumina-errors": "none", // exact alleles: no sequencing errors
		"truth":           truth,
	})
	var out bytes.Buffer
	if err := runGenerate(generateCmd, &out); err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimSpace(out.String()), "\n")
	if len(lines) != 400*4 {
		t.Fatalf("%d lines, want %d: stdout must hold only FASTQ", len(lines), 400*4)
	}
	starts := truthStartsOf(t, truth)
	if len(starts) != 400 {
		t.Fatalf("--truth: %d reads, want 400", len(starts))
	}
	header := regexp.MustCompile(`^@A0\d{4}:\d+:H[A-Z0-9]{4}DSX[XY2357]:1:1[1-6]\d\d:\d+:\d+ 1:N:0:1$`)
	covered := 0
	for i := 0; i < len(lines); i += 4 {
		h, seq := lines[i], lines[i+1]
		if !header.MatchString(h) || len(seq) != readLength || strings.Contains(seq, "N") {
			t.Fatalf("bad record %q / %q", h, seq)
		}
		start, ok := starts[strings.Fields(h)[0][1:]]
		if !ok {
			t.Fatalf("read %s is not in the --truth table", h)
		}
		if start < 999-readLength || start >= 1030+readLength {
			t.Fatalf("read start %d outside the variant span", start)
		}
		if off := 999 - start; off >= 0 && off+9 <= readLength {
			covered++
			if seq[off:off+9] != "AGGGGGGGG" {
				t.Errorf("read at %d: insertion missing at offset %d: %s", start, off, seq)
			}
		}
		// The AF=0 SNV at 1030 is always REF ("C"); it sits 8 bases further
		// right in reads that also contain the insertion.
		if off := 1029 - start; off >= 0 {
			if 999-start >= 0 {
				off += 8
			}
			if off < readLength && seq[off] != 'C' {
				t.Errorf("read at %d: REF not enforced at offset %d: %s", start, off, seq)
			}
		}
	}
	if covered < 50 {
		t.Errorf("only %d reads cover the insertion", covered)
	}
}

// truthStartsOf reads a truth table's fragment start of each read.
func truthStartsOf(t *testing.T, path string) map[string]int64 {
	t.Helper()
	data, err := os.ReadFile(path) // #nosec G304 -- test file
	if err != nil {
		t.Fatal(err)
	}
	rows := strings.Split(strings.TrimSpace(string(data)), "\n")
	if rows[0] != "#read_name\tchrom\tstart\tstrand\tfragment_length" {
		t.Fatalf("truth table header %q", rows[0])
	}
	starts := map[string]int64{}
	for _, row := range rows[1:] {
		f := strings.Split(row, "\t")
		s, err := strconv.ParseInt(f[2], 10, 64)
		if len(f) != 5 || f[1] != "chr3" || err != nil {
			t.Fatalf("bad truth line %q", row)
		}
		if _, dup := starts[f[0]]; dup {
			t.Fatalf("read %s twice in the truth table", f[0])
		}
		starts[f[0]] = s
	}
	return starts
}

// --truth is for streamed output; file output writes its own tables.
func TestGenerate_TruthNeedsStdout(t *testing.T) {
	setGenerateFlags(t, map[string]string{"config": writeGenerateConfig(t, 50, 5), "truth": filepath.Join(t.TempDir(), "t.tsv")})
	if err := runGenerate(generateCmd, io.Discard); err == nil || !strings.Contains(err.Error(), "--stdout") {
		t.Errorf("--truth without --stdout: err = %v, want a --stdout error", err)
	}
}

func TestGenerateStdout_SeedReproducible(t *testing.T) {
	cfg := writeGenerateConfig(t, 60, 50)
	run := func(seed string) []byte {
		setGenerateFlags(t, map[string]string{"config": cfg, "stdout": "true", "seed": seed})
		var out bytes.Buffer
		if err := runGenerate(generateCmd, &out); err != nil {
			t.Fatal(err)
		}
		return out.Bytes()
	}
	if a, b := run("42"), run("42"); !bytes.Equal(a, b) {
		t.Error("--seed 42 runs differ")
	}
}

// The #16 flags reach the engine: --total-reads and --total-bases size
// streamed output, and file output honours --workers, --flow-cells and
// --output, writing a manifest.
func TestGenerate_ScaleFlags(t *testing.T) {
	t.Run("total-reads", func(t *testing.T) {
		setGenerateFlags(t, map[string]string{"config": writeGenerateConfig(t, 50, 5), "stdout": "true", "total-reads": "12", "seed": "3"})
		var out bytes.Buffer
		if err := runGenerate(generateCmd, &out); err != nil {
			t.Fatal(err)
		}
		if n := strings.Count(out.String(), "\n"); n != 12*4 {
			t.Errorf("--total-reads 12: %d lines, want 48", n)
		}
	})
	t.Run("total-bases", func(t *testing.T) {
		setGenerateFlags(t, map[string]string{"config": writeGenerateConfig(t, 50, 5), "stdout": "true", "total-bases": "1K", "seed": "3"})
		var out bytes.Buffer
		if err := runGenerate(generateCmd, &out); err != nil {
			t.Fatal(err)
		}
		if n := strings.Count(out.String(), "\n"); n != 20*4 {
			t.Errorf("--total-bases 1K with 50 bp reads: %d lines, want 80", n)
		}
	})
	t.Run("files", func(t *testing.T) {
		outDir := filepath.Join(t.TempDir(), "elsewhere")
		setGenerateFlags(t, map[string]string{
			"config": writeGenerateConfig(t, 50, 5), "total-reads": "12", "workers": "3", "flow-cells": "2", "output": outDir, "seed": "3",
		})
		if err := runGenerate(generateCmd, io.Discard); err != nil {
			t.Fatal(err)
		}
		m, err := manifest.Read(filepath.Join(outDir, manifest.FileName))
		if err != nil {
			t.Fatal(err)
		}
		if len(m.FlowCells) != 2 || m.Totals.Reads != 24 || m.Totals.Files != 6 || m.Tool.Version != Version {
			t.Errorf("manifest flow cells %+v totals %+v tool %+v", m.FlowCells, m.Totals, m.Tool)
		}
		if err := m.VerifyDir(outDir); err != nil {
			t.Error(err)
		}
		if _, err := os.Stat(filepath.Join(outDir, "flowcell_1", "CLI_S1_L001_001.fastq")); err != nil {
			t.Error(err)
		}
	})
	t.Run("bad total-bases", func(t *testing.T) {
		setGenerateFlags(t, map[string]string{"config": writeGenerateConfig(t, 50, 5), "total-bases": "12Q"})
		if err := runGenerate(generateCmd, io.Discard); err == nil || !strings.Contains(err.Error(), "--total-bases") {
			t.Errorf("bad --total-bases: err = %v", err)
		}
	})
}

// --illumina-profile reaches the engine: the profile sets the mean quality
// (the default, novaseq6000-pooled, lies between DRR276626 and
// ERR15600747); an
// unknown name fails.
func TestGenerate_IlluminaProfileFlag(t *testing.T) {
	meanQ := func(profile string) (float64, error) {
		flags := map[string]string{"config": writeGenerateConfig(t, 150, 2000), "stdout": "true", "seed": "3"}
		if profile != "" {
			flags["illumina-profile"] = profile
		}
		setGenerateFlags(t, flags)
		var out bytes.Buffer
		if err := runGenerate(generateCmd, &out); err != nil {
			return 0, err
		}
		lines := strings.Split(out.String(), "\n")
		var sum, n float64
		for i := 3; i < len(lines); i += 4 {
			for j := range len(lines[i]) {
				sum += float64(lines[i][j] - '!')
				n++
			}
		}
		return sum / n, nil
	}
	def, err := meanQ("")
	if err != nil {
		t.Fatal(err)
	}
	high, err := meanQ("novaseq6000-drr276626")
	if err != nil {
		t.Fatal(err)
	}
	low, err := meanQ("novaseq6000-err15600747")
	if err != nil {
		t.Fatal(err)
	}
	// Read 1: DRR276626 36.22, the default (pooled) 35.36, ERR15600747
	// 34.57.
	if !(high > def+0.5) || !(low < def-0.4) {
		t.Errorf("mean Q %.2f with novaseq6000-drr276626, %.2f by default, %.2f with novaseq6000-err15600747; want about 36.2, 35.4, 34.6", high, def, low)
	}
	if _, err := meanQ("novaseq6000-nosuchrun"); err == nil || !strings.Contains(err.Error(), "unknown illumina profile") {
		t.Errorf("unknown profile: err = %v", err)
	}
}

// --illumina-homopolymer reaches the engine: none changes the output (the
// effect also lowers every cycle's mean fractions by its expected
// addition), and an unknown value fails.
func TestGenerate_IlluminaHomopolymerFlag(t *testing.T) {
	run := func(v string) (string, error) {
		flags := map[string]string{"config": writeGenerateConfig(t, 150, 500), "stdout": "true", "seed": "3"}
		if v != "" {
			flags["illumina-homopolymer"] = v
		}
		setGenerateFlags(t, flags)
		var out bytes.Buffer
		err := runGenerate(generateCmd, &out)
		return out.String(), err
	}
	def, err := run("")
	if err != nil {
		t.Fatal(err)
	}
	prof, err := run("profile")
	if err != nil {
		t.Fatal(err)
	}
	none, err := run("none")
	if err != nil {
		t.Fatal(err)
	}
	if def != prof || def == none {
		t.Errorf("output by default and with profile the same: %v; with none: %v", def == prof, def == none)
	}
	if _, err := run("gc"); err == nil || !strings.Contains(err.Error(), "unknown illumina homopolymer") {
		t.Errorf("unknown value: err = %v", err)
	}
}

// File output accepts --variants (#32); a missing VCF fails before any
// output is written, and --region without --reference needs --variants.
func TestGenerate_FileModeVariantFlags(t *testing.T) {
	cfg := writeGenerateConfig(t, 50, 5)
	out := filepath.Join(filepath.Dir(cfg), "out")
	t.Run("missing VCF", func(t *testing.T) {
		setGenerateFlags(t, map[string]string{"config": cfg, "variants": filepath.Join(t.TempDir(), "missing.vcf")})
		if err := runGenerate(generateCmd, io.Discard); err == nil || !strings.Contains(err.Error(), "loading variants") {
			t.Errorf("--variants with a missing VCF: err = %v", err)
		}
		if _, err := os.Stat(out); !os.IsNotExist(err) {
			t.Errorf("output directory created despite the error: %v", err)
		}
	})
	t.Run("region without variants", func(t *testing.T) {
		setGenerateFlags(t, map[string]string{"config": cfg, "region": "chr1:1-500"})
		if err := runGenerate(generateCmd, io.Discard); err == nil || !strings.Contains(err.Error(), "--variants") {
			t.Errorf("--region without --reference or --variants: err = %v", err)
		}
	})
}

func TestGenerateCommand(t *testing.T) {
	if generateCmd == nil {
		t.Fatal("generateCmd should not be nil")
	}
	if generateCmd.Use != "generate" {
		t.Errorf("expected Use 'generate', got %q", generateCmd.Use)
	}
	if generateCmd.RunE == nil {
		t.Error("generateCmd should have a RunE function")
	}
	for _, name := range []string{"stdout", "variants", "sample-id", "config"} {
		if generateCmd.Flags().Lookup(name) == nil {
			t.Errorf("generateCmd should have --%s flag", name)
		}
	}
}

func TestGenerateCommand_InheritsModelFlags(t *testing.T) {
	for _, name := range []string{"hmm-model-path", "population", "model-dir"} {
		// Persistent flags from rootCmd appear in InheritedFlags() on child commands.
		if generateCmd.InheritedFlags().Lookup(name) == nil {
			t.Errorf("generateCmd should inherit --%s from rootCmd persistent flags", name)
		}
	}
}

func TestGenerateCommand_MissingConfig(t *testing.T) {
	// Reset the flag to empty before testing.
	if err := generateCmd.Flags().Set("config", ""); err != nil {
		t.Fatalf("reset config flag: %v", err)
	}
	err := generateCmd.RunE(generateCmd, nil)
	if err == nil {
		t.Error("expected error when --config is empty")
	}
	if !strings.Contains(err.Error(), "--config") {
		t.Errorf("error should mention --config, got: %v", err)
	}
}

// TestParseAFFromInfo verifies AF extraction from VCF INFO fields.
func TestParseAFFromInfo(t *testing.T) {
	tests := []struct {
		info    string
		defFreq float64
		want    float64
	}{
		{"AF=0.35;DP=100", 0.5, 0.35},
		{"DP=100;AF=0.1", 0.5, 0.1},
		{".", 0.5, 0.5},          // no AF field → default
		{"AF=1.5", 0.5, 0.5},     // out-of-range → default
		{"AF=0.3,0.2", 0.5, 0.3}, // multi-allelic: use first value
		{"AF=bad", 0.5, 0.5},     // unparseable → default
	}
	for _, tc := range tests {
		got := genomics.ParseAF(tc.info, tc.defFreq)
		if got != tc.want {
			t.Errorf("genomics.ParseAF(%q) = %v, want %v", tc.info, got, tc.want)
		}
	}
}

// TestLoadVariantsVCF verifies variant loading from a synthetic VCF.
func TestLoadVariantsVCF(t *testing.T) {
	vcf := makeSyntheticVCF(t, 5)
	variants, err := genomics.LoadVariantsVCF(vcf)
	if err != nil {
		t.Fatalf("loadVariantsVCF: %v", err)
	}
	if len(variants) != 5 {
		t.Errorf("expected 5 variants, got %d", len(variants))
	}
	for _, v := range variants {
		if v.Ref == "" || v.Alt == "" {
			t.Errorf("variant has empty Ref or Alt: %+v", v)
		}
		if v.Freq < 0 || v.Freq > 1 {
			t.Errorf("variant Freq %v out of [0,1]", v.Freq)
		}
	}
}

// TestLoadVariantsVCF_Empty verifies an empty VCF returns zero records without error.
func TestLoadVariantsVCF_Empty(t *testing.T) {
	vcf := makeSyntheticVCF(t, 0)
	variants, err := genomics.LoadVariantsVCF(vcf)
	if err != nil {
		t.Fatalf("unexpected error: %v", err)
	}
	if len(variants) != 0 {
		t.Errorf("expected 0 variants, got %d", len(variants))
	}
}

// TestLoadVariantsVCF_WithAF verifies that AF= in INFO is parsed correctly.
func TestLoadVariantsVCF_WithAF(t *testing.T) {
	vcfPath := makeTempVCFWithAF(t)
	variants, err := genomics.LoadVariantsVCF(vcfPath)
	if err != nil {
		t.Fatalf("loadVariantsVCF: %v", err)
	}
	if len(variants) != 2 {
		t.Fatalf("expected 2 variants, got %d", len(variants))
	}
	if variants[0].Freq != 0.35 {
		t.Errorf("variant[0].Freq = %v, want 0.35", variants[0].Freq)
	}
	if variants[1].Freq != 0.1 {
		t.Errorf("variant[1].Freq = %v, want 0.1", variants[1].Freq)
	}
}

func makeTempVCFWithAF(t *testing.T) string {
	t.Helper()
	f, err := os.CreateTemp(t.TempDir(), "af_test_*.vcf")
	if err != nil {
		t.Fatalf("create temp: %v", err)
	}
	fmt.Fprintln(f, "##fileformat=VCFv4.1")
	fmt.Fprintln(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
	fmt.Fprintln(f, "chr1\t100\t.\tA\tG\t.\t.\tAF=0.35")
	fmt.Fprintln(f, "chr1\t200\t.\tC\tT\t.\t.\tAF=0.1")
	f.Close()
	return f.Name()
}

// File output is validated when the phantom config (-p) enables validation;
// previously only the root command did this and `generate` ignored it.
func TestGenerate_ValidatesWithPhantomConfig(t *testing.T) {
	writePhantom := func(t *testing.T, validation string) string {
		t.Helper()
		p := filepath.Join(t.TempDir(), "phantom.json")
		if err := os.WriteFile(p, []byte(`{"enterprise":{"customer_id":"C"},"validation":`+validation+`}`), 0o600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	setPhantom := func(t *testing.T, path string) {
		t.Helper()
		if err := rootCmd.PersistentFlags().Set("phantom", path); err != nil {
			t.Fatal(err)
		}
		t.Cleanup(func() { _ = rootCmd.PersistentFlags().Set("phantom", "") })
	}

	setGenerateFlags(t, map[string]string{"config": writeGenerateConfig(t, 100, 200), "seed": "3"})
	setPhantom(t, writePhantom(t, `{"enable":true}`))
	var out bytes.Buffer
	if err := runGenerate(generateCmd, &out); err != nil {
		t.Fatalf("generate with default validation suite: %v\n%s", err, out.String())
	}
	if !strings.Contains(out.String(), "All 9 validation tests passed") {
		t.Errorf("validation did not run on the generated file:\n%s", out.String())
	}

	setGenerateFlags(t, map[string]string{"config": writeGenerateConfig(t, 100, 200), "seed": "3"})
	setPhantom(t, writePhantom(t, `{"enable":true,"statistical_tests":["no_such_test"]}`))
	out.Reset()
	if err := runGenerate(generateCmd, &out); err == nil || !strings.Contains(err.Error(), "failed validation") {
		t.Errorf("failing validation not reported: err=%v\n%s", err, out.String())
	}
}

// captureStdout runs fn with os.Stdout redirected to a pipe and returns what
// was written to it. fn receives the redirected os.Stdout, as runGenerate
// does when invoked by the generate command.
func captureStdout(t *testing.T, fn func(stdout io.Writer) error) ([]byte, error) {
	t.Helper()
	r, w, err := os.Pipe()
	if err != nil {
		t.Fatal(err)
	}
	orig := os.Stdout
	os.Stdout = w
	done := make(chan []byte)
	go func() {
		b, _ := io.ReadAll(r)
		done <- b
	}()
	runErr := fn(w)
	os.Stdout = orig
	w.Close()
	out := <-done
	r.Close()
	return out, runErr
}

// generate --stdout with an inaccessible hmm_model_path fails before
// writing anything: a configured model that cannot be loaded is an error,
// not a silent fallback to uniform bases, and stdout stays empty (the config
// loader's warning goes to stderr).
func TestGenerateStdout_InvalidHMMModelPathFails(t *testing.T) {
	const readLength, reads = 40, 20
	dir := t.TempDir()
	cfgPath := filepath.Join(dir, "seq.json")
	missing := filepath.Join(dir, "missing.hmm.json")
	cfg := fmt.Sprintf(`{"sample_name":"CLI","lane":1,"output_dir":%q,"read_length":%d,"reads_per_batch":%d,"total_batches":1,"base_quality":35,"quality_decay":0.1,"hmm_model_path":%q}`,
		filepath.Join(dir, "out"), readLength, reads, missing)
	if err := os.WriteFile(cfgPath, []byte(cfg), 0o600); err != nil {
		t.Fatal(err)
	}
	setGenerateFlags(t, map[string]string{"config": cfgPath, "stdout": "true", "seed": "5"})

	out, err := captureStdout(t, func(stdout io.Writer) error { return runGenerate(generateCmd, stdout) })
	if err == nil || !strings.Contains(err.Error(), missing) {
		t.Fatalf("err = %v, want a load error naming %s", err, missing)
	}
	if len(out) != 0 {
		t.Errorf("stdout has %d bytes, want none: %q", len(out), out[:min(len(out), 80)])
	}
}

// --illumina-gc-quality reaches the engine: none changes the output (reads
// of uniform bases have GC near 0.5, whose class weights differ a little
// from the homopolymer effect's), profile needs the homopolymer effect,
// and an unknown value fails.
func TestGenerate_IlluminaGCQualityFlag(t *testing.T) {
	run := func(kv ...string) (string, error) {
		flags := map[string]string{"config": writeGenerateConfig(t, 150, 500), "stdout": "true", "seed": "3"}
		for i := 0; i < len(kv); i += 2 {
			flags[kv[i]] = kv[i+1]
		}
		setGenerateFlags(t, flags)
		var out bytes.Buffer
		err := runGenerate(generateCmd, &out)
		return out.String(), err
	}
	def, err := run()
	if err != nil {
		t.Fatal(err)
	}
	prof, err := run("illumina-gc-quality", "profile")
	if err != nil {
		t.Fatal(err)
	}
	none, err := run("illumina-gc-quality", "none")
	if err != nil {
		t.Fatal(err)
	}
	if def != prof || def == none {
		t.Errorf("output by default and with profile the same: %v; with none: %v", def == prof, def == none)
	}
	if _, err := run("illumina-gc-quality", "profile", "illumina-homopolymer", "none"); err == nil || !strings.Contains(err.Error(), "needs homopolymer profile") {
		t.Errorf("GC quality without the homopolymer effect: err = %v", err)
	}
	if _, err := run("illumina-gc-quality", "high"); err == nil || !strings.Contains(err.Error(), "unknown illumina gc_quality") {
		t.Errorf("unknown value: err = %v", err)
	}
}
