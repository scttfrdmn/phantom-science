//go:build !release

package genomics

import (
	"bytes"
	"math"
	"path/filepath"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// channelD is the log ratio of a read's calls at Q11 and Q25 on C to those
// on A, each over the read's count of the base (half a count added).
func channelD(seq, qual string) float64 {
	var n, low [4]float64
	for i := range len(seq) {
		b := strings.IndexByte("ACGT", seq[i])
		if b < 0 {
			continue
		}
		n[b]++
		if q := qual[i] - '!'; q == 11 || q == 25 {
			low[b]++
		}
	}
	tot, l := n[0]+n[1]+n[2]+n[3], low[0]+low[1]+low[2]+low[3]
	e := func(b int) float64 { return n[b]*l/tot + 0.5 }
	return math.Log((low[1]+0.5)/e(1)) - math.Log((low[0]+0.5)/e(0))
}

// With a profile's channel effects (#36) each read's low calls lean to C
// or away from it more than counting allows, and the two reads of a pair
// lean alike; with illumina.channels none they do not.
func TestChannels_ReadsAndMatesLean(t *testing.T) {
	stats := func(channels string) (spread, corr float64) {
		c := binnedConfig(t.TempDir())
		c.ReadLength, c.ReadsPerBatch, c.TotalBatches = 151, 3000, 2
		c.Illumina.Profile, c.Illumina.Channels = "novaseq6000-drr394916", channels
		r1, r2 := mateFiles(t, c)
		var sx, sy, sxx, syy, sxy float64
		for i := range r1 {
			x, y := channelD(r1[i].seq, r1[i].qual), channelD(r2[i].seq, r2[i].qual)
			sx, sy, sxx, syy, sxy = sx+x, sy+y, sxx+x*x, syy+y*y, sxy+x*y
		}
		n := float64(len(r1))
		vx, vy := sxx-sx*sx/n, syy-sy*sy/n
		return (vx + vy) / (2 * (n - 1)), (sxy - sx*sy/n) / math.Sqrt(vx*vy)
	}
	s0, c0 := stats(types.IlluminaChannelsNone)
	s1, c1 := stats(types.IlluminaChannelsProfile)
	t.Logf("variance of reads' C lean %.3f with channels, %.3f without; mates' correlation %.3f, %.3f", s1, s0, c1, c0)
	if s1 < 1.2*s0 {
		t.Errorf("variance of reads' C lean %.3f with channels, %.3f without", s1, s0)
	}
	// Without channels the mates' coupled classes alone correlate them a
	// little (the classes' contexts differ). 6000 pairs: the standard
	// error of the difference is about 0.02; the profile's run's mates
	// correlate 0.15 within classes.
	if c1-c0 < 0.06 || math.Abs(c0) > 0.1 {
		t.Errorf("mates' correlation of their C lean %.3f with channels, %.3f without", c1, c0)
	}
}

// With channel effects paired output is the same for 1 and 8 workers, and
// GenerateFASTQFile writes Generate's files.
func TestChannels_WorkersAndGenerateFASTQFileIdentical(t *testing.T) {
	c := refConfig(t, writeTestReference(t))
	c.Illumina.Errors = ""
	c.Illumina.Profile, c.Illumina.Channels = "novaseq6000-drr394916", types.IlluminaChannelsProfile
	c.ReadsPerBatch, c.TotalBatches = 300, 4
	c.Workers = 1
	one, _ := runTree(t, c)
	c.OutputDir, c.Workers = t.TempDir(), 8
	eight, _ := runTree(t, c)
	if len(one) != len(eight) {
		t.Fatalf("%d files with 1 worker, %d with 8", len(one), len(eight))
	}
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
		if err := tui.GenerateFASTQFile(path, 3, mate); err != nil {
			t.Fatal(err)
		}
		tui.Close()
		if got := mustRead(t, path); !bytes.Equal(got, files[filepath.Base(e.outputPath(3, mate))]) {
			t.Errorf("GenerateFASTQFile(batch 3, mate %d) differs from Generate's", mate)
		}
	}
	c.Illumina.Channels, c.OutputDir = types.IlluminaChannelsNone, t.TempDir()
	none, _ := runTree(t, c)
	if bytes.Equal(none[filepath.Base(e.outputPath(1, 2))], files[filepath.Base(e.outputPath(1, 2))]) {
		t.Error("the same read 2 with and without channel effects")
	}
}
