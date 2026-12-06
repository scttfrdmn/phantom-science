//go:build !release

package genomics

import (
	"bytes"
	"math/rand/v2"
	"os"
	"path/filepath"
	"regexp"
	"testing"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// writeGCReference writes a reference of blocks of 3000 random bases,
// alternately of GC 0.45 and 0.78.
func writeGCReference(t *testing.T) string {
	t.Helper()
	r := rand.New(rand.NewPCG(10, 11))
	seq := make([]byte, 120000)
	for i := range seq {
		gc := 0.45
		if i/3000%2 == 1 {
			gc = 0.78
		}
		if r.Float64() < gc {
			seq[i] = "GC"[r.IntN(2)]
		} else {
			seq[i] = "AT"[r.IntN(2)]
		}
	}
	var buf bytes.Buffer
	buf.WriteString(">chr1 gc\n")
	for i := 0; i < len(seq); i += 60 {
		buf.Write(seq[i:min(i+60, len(seq))])
		buf.WriteByte('\n')
	}
	path := filepath.Join(t.TempDir(), "gc.fa")
	if err := os.WriteFile(path, buf.Bytes(), 0o600); err != nil {
		t.Fatal(err)
	}
	return path
}

var atRun8 = regexp.MustCompile("A{8,}|T{8,}")

// gcLowCalls returns the mean calls below Q37 of the reads without a run of
// A or T of 8 or more of GC 0.70 or more and of GC 0.40 to 0.50 (true
// bases: errors off).
func gcLowCalls(reads []fastqRec) (rich, mid float64) {
	var nr, lr, nm, lm float64
	for _, rd := range reads {
		if atRun8.MatchString(rd.seq) {
			continue
		}
		gc := 0
		for _, b := range rd.seq {
			if b == 'G' || b == 'C' {
				gc++
			}
		}
		f := float64(gc) / float64(len(rd.seq))
		low := float64(len(rd.qual) - bytes.Count([]byte(rd.qual), []byte("F")))
		switch {
		case f >= 0.70:
			nr, lr = nr+1, lr+low
		case f >= 0.40 && f < 0.50:
			nm, lm = nm+1, lm+low
		}
	}
	return lr / nr, lm / nm
}

// With a profile's GC quality effect (#36) GC-rich reads without a run of
// A or T (GC 0.70 or more) get 1.5 times or more as many low calls as
// reads of GC 0.40 to 0.50 (2.3 and 1.9 with DRR276626's profile, whose
// run's reads of GC 0.70 to 0.75 have 1.65 and 1.57 times as many, and of
// 0.75 or more 2.5 and 2.0 times); with illumina.gc_quality none (and with
// homopolymer none, which takes it too) they get fewer (0.8: the classes'
// context factors make them better). Paired output with the effect is the
// same for 1 and 8 workers, and GenerateFASTQFile writes Generate's files.
func TestGCQuality_GCRichReadsPoorer(t *testing.T) {
	ref := writeGCReference(t)
	config := func(gq, hp string) types.SequencerConfig {
		c := binnedConfig(t.TempDir())
		c.ReadLength, c.ReadsPerBatch, c.TotalBatches = 151, 3000, 2
		c.ReferencePath = ref
		c.Illumina.Errors = types.IlluminaErrorsNone
		c.Illumina.Profile, c.Illumina.GCQuality, c.Illumina.Homopolymer = "novaseq6000-drr276626", gq, hp
		c.Illumina.ReadThrough, c.Illumina.Read2Failures = types.IlluminaReadThroughNone, types.IlluminaReadThroughNone
		return c
	}
	for _, mate := range []int{0, 1} {
		ratio := map[string]float64{}
		for name, c := range map[string]types.SequencerConfig{
			"profile": config("", ""), "none": config(types.IlluminaGCQualityNone, ""),
			"homopolymer none": config("", types.IlluminaHomopolymerNone),
		} {
			r := [2][]fastqRec{}
			r[0], r[1] = mateFiles(t, c)
			rich, mid := gcLowCalls(r[mate])
			ratio[name] = rich / mid
			t.Logf("read %d, GC quality %s: GC-rich reads %.2f low calls, GC 0.40-0.50 %.2f (ratio %.2f)", mate+1, name, rich, mid, rich/mid)
		}
		if ratio["profile"] < 1.5 {
			t.Errorf("read %d: GC-rich reads %.2f times as poor with the effect", mate+1, ratio["profile"])
		}
		for _, name := range []string{"none", "homopolymer none"} {
			if ratio[name] > 0.95 {
				t.Errorf("read %d: GC-rich reads %.2f times as poor with GC quality %s", mate+1, ratio[name], name)
			}
		}
	}

	c := config("", "")
	c.ReadsPerBatch, c.TotalBatches = 300, 4
	c.Workers = 1
	one, _ := runTree(t, c)
	c.OutputDir, c.Workers = t.TempDir(), 8
	eight, _ := runTree(t, c)
	for name, data := range one {
		if !bytes.Equal(data, eight[name]) {
			t.Errorf("%s differs between 1 and 8 workers", name)
		}
	}
	c.Workers, c.OutputDir = 0, t.TempDir()
	files, e := runTree(t, c)
	for mate := 1; mate <= 2; mate++ {
		tui := NewEngine(c)
		path := filepath.Join(c.OutputDir, "tui.fastq")
		if err := tui.GenerateFASTQFile(path, 2, mate); err != nil {
			t.Fatal(err)
		}
		tui.Close()
		if got := mustRead(t, path); !bytes.Equal(got, files[filepath.Base(e.outputPath(2, mate))]) {
			t.Errorf("GenerateFASTQFile(batch 2, mate %d) differs from Generate's", mate)
		}
	}
}
