//go:build !release

package cli

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/fingerprinting"
	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// Runs of a sample composition (#48) are attributed: the manifest records
// the resolved sex and copies, and verify regenerates with them. A
// manifest without them is of a release before 0.19.0, which sampled every
// contig by its length, and is regenerated so (sex none); read as female
// the same run reproduces none of its reads.
func TestVerifyRegeneration_Composition(t *testing.T) {
	t.Setenv(fingerprinting.KeyEnvVar, "")
	keyFile := regenKeyFile(t, regenKey)
	inDir := t.TempDir()
	var buf bytes.Buffer
	for i, c := range []struct {
		name string
		n    int
	}{{"chr1", 20000}, {"chrX", 20000}, {"chrY", 10000}} {
		seq := randomBases(uint64(40+i), c.n)
		buf.WriteString(">" + c.name + "\n")
		for j := 0; j < len(seq); j += 60 {
			buf.Write(seq[j:min(j+60, len(seq))])
			buf.WriteByte('\n')
		}
	}
	ref := filepath.Join(inDir, "sex.fa")
	if err := os.WriteFile(ref, buf.Bytes(), 0o600); err != nil {
		t.Fatal(err)
	}
	run := func(dataset string, sample types.SampleSpec) ([]string, string) {
		c := illuminaRun(t.TempDir())
		c.ReferencePath, c.Sample = ref, sample
		return keyedRun(t, c, keyFile, "ACME", dataset, 3)
	}
	verify := func(files []string, man string) (string, error) {
		return verifyOut(t, files[:1], VerifyOptions{KeyFile: keyFile, Manifests: []string{man}, References: []string{ref}})
	}
	for _, s := range []types.SampleSpec{{}, {Sex: types.SexMale}} {
		files, man := run("study_"+s.Sex, s)
		m, err := manifest.Read(man)
		if err != nil {
			t.Fatal(err)
		}
		if m.Config.Sample.Sex == "" || m.Config.Sample.MitoCopies == nil {
			t.Errorf("%+v: manifest records %+v", s, m.Config.Sample)
		}
		if out, err := verify(files, man); err != nil || !strings.Contains(out, "✅") || !strings.Contains(out, "200 of 200 reads (200 exact") {
			t.Errorf("%+v: %v\n%s", s, err, out)
		}
	}
	files, man := run("study_old", types.SampleSpec{Sex: types.SexNone})
	rewrite := func(sample types.SampleSpec) string {
		m, err := manifest.Read(man)
		if err != nil {
			t.Fatal(err)
		}
		m.Config.Sample = sample
		data, err := m.Marshal()
		if err != nil {
			t.Fatal(err)
		}
		p := filepath.Join(t.TempDir(), manifest.FileName)
		if err := os.WriteFile(p, data, 0o600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	old := rewrite(types.SampleSpec{})
	if data := mustReadFile(t, old); bytes.Contains(data, []byte(`"sample"`)) {
		t.Fatalf("the rewritten manifest still records a sample:\n%s", data)
	}
	if out, err := verify(files, old); err != nil || !strings.Contains(out, "200 of 200 reads (200 exact") {
		t.Errorf("manifest without a sample (before 0.19.0): %v\n%s", err, out)
	}
	// Read as a female sample's, the run's reads are other reads: none is
	// reproduced exactly (a few share a 31-mer with them on this 50 kb
	// reference).
	if out, _ := verify(files, rewrite(types.SampleSpec{Sex: types.SexFemale})); !strings.Contains(out, "(0 exact") {
		t.Errorf("a by-length run regenerated as a female sample's reproduces its reads:\n%s", out)
	}
}
