//go:build !release

package cli

import (
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/fingerprinting"
	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
)

// A run is regenerated with the models of the binary running verify, so a
// manifest written by another release or build is reported (#45).

func TestToolMismatch(t *testing.T) {
	const dev = "v0.16.1-0.20261204203507-c1a0e66dbc28"
	tool := func(v, b string) manifest.Tool { return manifest.Tool{Name: "phantom-science", Version: v, Build: b} }
	cases := []struct {
		name      string
		rec, this manifest.Tool
		want      string // "" for no mismatch
	}{
		{"same release", tool("0.16.0", "v0.16.0"), tool("0.16.0", "v0.16.0"), ""},
		{"same version, no builds", tool("0.16.0", ""), tool("0.16.0", ""), ""},
		{"older release", tool("0.15.0", ""), tool("0.16.0", "v0.16.0"), "phantom-science 0.15.0, and this is 0.16.0"},
		{"v prefix", tool("v0.16.0", ""), tool("0.16.0", "v0.16.0"), ""},
		// A build after 0.16.0 still says 0.16.0, and is not 0.16.0.
		{"0.16.0 run, later build", tool("0.16.0", ""), tool("0.16.0", dev), "phantom-science 0.16.0, and this is build " + dev},
		{"later build's run, 0.16.0", tool("0.16.0", dev), tool("0.16.0", "v0.16.0"), "phantom-science build " + dev + ", and this is build v0.16.0"},
		{"same later build", tool("0.16.0", dev), tool("0.16.0", dev), ""},
		{"dirty build", tool("0.16.0", dev), tool("0.16.0", dev+"+dirty"), "phantom-science build " + dev + ", and this is build " + dev + "+dirty"},
		// Unknown on either side: nothing to compare.
		{"dev manifest", tool("dev", ""), tool("0.16.0", "v0.16.0"), ""},
		{"this unknown", tool("0.15.0", ""), tool("", ""), ""},
		{"no build here", tool("0.16.0", dev), tool("0.16.0", ""), ""},
	}
	for _, tc := range cases {
		if got := toolMismatch(tc.rec, tc.this); got != tc.want {
			t.Errorf("%s: toolMismatch = %q, want %q", tc.name, got, tc.want)
		}
	}

	for rec, want := range map[manifest.Tool]string{
		tool("0.15.0", ""):           "CGO_ENABLED=0 go install github.com/scttfrdmn/phantom-science@v0.15.0",
		tool("0.16.0", dev):          "CGO_ENABLED=0 go install github.com/scttfrdmn/phantom-science@" + dev,
		tool("0.16.0", dev+"+dirty"): "it was built as " + dev + " with uncommitted changes, which no install reproduces",
	} {
		if got := installHint(rec); got != want {
			t.Errorf("installHint(%+v) = %q, want %q", rec, got, want)
		}
	}
}

// A manifest of another release is warned about once; its files are still
// attributed when they match, and a file that matches nothing names the
// release to verify with.
func TestVerifyRegeneration_OtherRelease(t *testing.T) {
	t.Setenv(fingerprinting.KeyEnvVar, "")
	keyFile := regenKeyFile(t, regenKey)
	dir := t.TempDir()
	files, man := keyedRun(t, illuminaRun(filepath.Join(dir, "run")), keyFile, "ACME", "study_1", 3)
	m, err := manifest.Read(man)
	if err != nil {
		t.Fatal(err)
	}
	m.Tool = manifest.Tool{Name: "phantom-science", Version: "0.15.0"}
	data, err := m.Marshal()
	if err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(man, data, 0o600); err != nil {
		t.Fatal(err)
	}
	unrelated := generateFASTQ(t, illuminaRun(t.TempDir()))[0]
	this := manifest.Tool{Name: "phantom-science", Version: "0.16.0", Build: "v0.16.0"}
	const install = "CGO_ENABLED=0 go install github.com/scttfrdmn/phantom-science@v0.15.0"

	out, err := verifyOut(t, files[:1], VerifyOptions{KeyFile: keyFile, Manifests: []string{man}, Tool: this})
	if err != nil || !strings.Contains(out, "✅") {
		t.Fatalf("a matching file of another release is not attributed: %v\n%s", err, out)
	}
	if strings.Count(out, "⚠️") != 1 || !strings.Contains(out, man+" was written by phantom-science 0.15.0, and this is 0.16.0") || !strings.Contains(out, install) {
		t.Errorf("want one warning naming both releases and the install:\n%s", out)
	}

	out, err = verifyOut(t, []string{unrelated}, VerifyOptions{KeyFile: keyFile, Manifests: []string{man}, Tool: this})
	if err == nil || !strings.Contains(out, "❌") {
		t.Fatalf("an unrelated file matched: %v\n%s", err, out)
	}
	if !strings.Contains(out, "    "+man+" was written by phantom-science 0.15.0, and this is 0.16.0: verify with that release ("+install+")") {
		t.Errorf("the verdict does not name the release to verify with:\n%s", out)
	}

	// Candidates built on the manifest share its warning.
	cands := filepath.Join(dir, "candidates.tsv")
	if err := os.WriteFile(cands, []byte("BETA\tstudy_1\t3\nACME\tstudy_1\t3\n"), 0o600); err != nil {
		t.Fatal(err)
	}
	out, err = verifyOut(t, files[:1], VerifyOptions{KeyFile: keyFile, Manifests: []string{man}, Candidates: cands, Tool: this})
	if err != nil || strings.Count(out, "⚠️") != 1 {
		t.Errorf("candidates: want one warning: %v\n%s", err, out)
	}

	// The same release, or an unknown one, is not reported.
	for _, tool := range []manifest.Tool{{Name: "phantom-science", Version: "0.15.0"}, {}} {
		out, err := verifyOut(t, []string{unrelated}, VerifyOptions{KeyFile: keyFile, Manifests: []string{man}, Tool: tool})
		if err == nil || strings.Contains(out, "⚠️") || strings.Contains(out, "was written by") {
			t.Errorf("tool %+v: %v\n%s", tool, err, out)
		}
	}
}
