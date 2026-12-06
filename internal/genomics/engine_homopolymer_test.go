//go:build !release

package genomics

import (
	"bytes"
	"math/rand/v2"
	"os"
	"path/filepath"
	"testing"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// writeRunReference writes a reference of random bases with a run of 20 A
// every 150 bases.
func writeRunReference(t *testing.T) string {
	t.Helper()
	r := rand.New(rand.NewPCG(8, 9))
	seq := make([]byte, 60000)
	for i := range seq {
		seq[i] = "ACGT"[r.IntN(4)]
		if i%150 < 20 {
			seq[i] = 'A'
		}
	}
	var buf bytes.Buffer
	buf.WriteString(">chr1 runs\n")
	for i := 0; i < len(seq); i += 60 {
		buf.Write(seq[i:min(i+60, len(seq))])
		buf.WriteByte('\n')
	}
	path := filepath.Join(t.TempDir(), "runs.fa")
	if err := os.WriteFile(path, buf.Bytes(), 0o600); err != nil {
		t.Fatal(err)
	}
	return path
}

// afterRun returns the fraction of Q11 calls at the cycles 11 to 40 after
// the end of a run of 16 or more A or T (true bases: errors off) in the
// reads, and of those at the same cycles of reads without such a run.
func afterRun(reads []fastqRec) (after, without float64) {
	var na, la, nw, lw [200]float64
	for _, rd := range reads {
		end := -1
		for i := 0; i < len(rd.seq); {
			j := i + 1
			for j < len(rd.seq) && rd.seq[j] == rd.seq[i] {
				j++
			}
			if (rd.seq[i] == 'A' || rd.seq[i] == 'T') && j-i >= 16 {
				end = j
			}
			i = j
		}
		for c := range len(rd.qual) {
			low := float64(b2f(rd.qual[c] == ','))
			switch {
			case end < 0:
				nw[c], lw[c] = nw[c]+1, lw[c]+low
			case c-end+1 >= 11 && c-end+1 <= 40:
				na[c], la[c] = na[c]+1, la[c]+low
			}
		}
	}
	// the reads without a run weighted as those after one, by cycle
	var n, a, w float64
	for c := range na {
		if na[c] > 0 && nw[c] > 0 {
			n += na[c]
			a += la[c]
			w += na[c] * lw[c] / nw[c]
		}
	}
	return a / n, w / n
}

func b2f(b bool) float64 {
	if b {
		return 1
	}
	return 0
}

// With a profile's homopolymer effect (#36) the cycles after a long run of
// A or T get more low calls than those of reads without one (0.3 to 0.4
// more Q11 after 20 A in every profile's run); with illumina.homopolymer
// none they get the same. Paired output with the effect is the same for 1
// and 8 workers, and GenerateFASTQFile writes Generate's files.
func TestHomopolymer_LowCallsAfterRuns(t *testing.T) {
	ref := writeRunReference(t)
	config := func(hp string) types.SequencerConfig {
		c := binnedConfig(t.TempDir())
		c.ReadLength, c.ReadsPerBatch, c.TotalBatches = 151, 2000, 2
		c.ReferencePath = ref
		c.Illumina.Errors = types.IlluminaErrorsNone
		c.Illumina.Profile, c.Illumina.Homopolymer = "novaseq6000-drr394916", hp
		c.Illumina.ReadThrough, c.Illumina.Read2Failures = types.IlluminaReadThroughNone, types.IlluminaReadThroughNone
		return c
	}
	for _, mate := range []int{0, 1} {
		r := [2][]fastqRec{}
		r[0], r[1] = mateFiles(t, config(types.IlluminaHomopolymerNone))
		a0, w0 := afterRun(r[mate])
		r[0], r[1] = mateFiles(t, config(types.IlluminaHomopolymerProfile))
		a1, w1 := afterRun(r[mate])
		t.Logf("read %d: Q11 after a run %.3f, without one %.3f; without the effect %.3f, %.3f", mate+1, a1, w1, a0, w0)
		if d := a1 - w1; d < 0.25 {
			t.Errorf("read %d: Q11 after a run %.3f above reads without one, with the effect", mate+1, d)
		}
		if d := a0 - w0; d > 0.05 || d < -0.05 {
			t.Errorf("read %d: Q11 after a run %.3f above reads without one, without the effect", mate+1, d)
		}
	}

	c := config(types.IlluminaHomopolymerProfile)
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
