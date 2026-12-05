//go:build !release

package genomics

// Tests of adapter read-through and read-2 failures (illumina.read_through,
// illumina.read2_failures, #36).

import (
	"bytes"
	"math"
	"math/rand/v2"
	"path/filepath"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/scttfrdmn/phantom-science/internal/genomics/seqread"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// throughProfile is the fitted profile with the most short pairs.
func throughProfile(t *testing.T) *illumina.Profile {
	t.Helper()
	var best *illumina.Profile
	for _, p := range illumina.Profiles() {
		if p.ReadThrough.Enabled() && p.Read2Failure.Enabled() && (best == nil || p.ReadThrough.Short > best.ReadThrough.Short) {
			best = p
		}
	}
	if best == nil {
		t.Fatal("no profile has a read-through and read-2 failures")
	}
	return best
}

// belowShare is the share of pairs of reads of n bases the read-through
// makes short: Short times the insert weights below n.
func belowShare(rt illumina.ReadThrough, n int) float64 {
	w := 0.0
	for f := illumina.MinThroughInsert; f < min(n, len(rt.Inserts)); f++ {
		w += rt.Inserts[f]
	}
	return rt.Short * w
}

// With a profile named, pairs are short at the profile's rate (Short times
// the weight of inserts below the read length). A short pair's read 1 is
// the insert then read 1's read-through, read 2 the insert reverse
// complemented then read 2's: the mates' first F bases are the fragment's
// two ends, and the bases after them mostly the read-through's. With
// read_through none no pair is short.
func TestReadThrough_ShortPairs(t *testing.T) {
	prof := throughProfile(t)
	for _, readLen := range []int{150, 100} {
		c := binnedConfig(t.TempDir())
		c.ReadLength = readLen
		c.Illumina = types.IlluminaSpec{Profile: prof.Name, Errors: types.IlluminaErrorsNone}
		e := NewEngine(c)
		p, err := e.newPipeline(GenerateOpts{}, nil)
		if err != nil {
			t.Fatal(err)
		}
		r := rand.New(rand.NewPCG(36, 6)) // #nosec G404 -- test data
		const pairs = 100000
		short, agree, checked := 0, 0, 0
		for range pairs {
			var rec seqread.Record
			frag, _, err := p.fragment(r, readLen, &rec)
			if err != nil {
				t.Fatal(err)
			}
			f := len(frag)
			if f >= readLen {
				continue
			}
			short++
			for mate := 1; mate <= 2; mate++ {
				seq, qual, edits := p.mate(r, frag, readLen, mate, illumina.ReadDraw{Class: -1})
				if len(seq) != readLen || len(qual) != readLen || edits != nil {
					t.Fatalf("short mate %d: %d bases, %d qualities, edits %v", mate, len(seq), len(qual), edits)
				}
				ins := frag
				if mate == 2 {
					ins = seqread.ReverseComplement(frag)
				}
				if !bytes.Equal(seq[:f], ins) {
					t.Fatalf("mate %d of an insert of %d does not start with it:\n%s\n%s", mate, f, seq[:f], ins)
				}
				for j := 0; j < min(16, readLen-f); j++ {
					checked++
					if seq[f+j] == prof.ReadThrough.Base(mate, j) {
						agree++
					}
				}
				for _, q := range qual {
					if !bytes.Contains(prof.Bins(), []byte{q}) {
						t.Fatalf("quality %d is not a bin of %s", q, prof.Name)
					}
				}
			}
		}
		want := belowShare(prof.ReadThrough, readLen) * pairs
		if sd := math.Sqrt(want); math.Abs(float64(short)-want) > 5*sd {
			t.Errorf("%s, reads of %d: %d short pairs of %d, want %.0f ± %.0f", prof.Name, readLen, short, pairs, want, 5*sd)
		}
		if a := float64(agree) / float64(checked); a < 0.8 {
			t.Errorf("%s: %.2f of the first 16 read-through calls are the read-through's bases", prof.Name, a)
		}
		e.Close()

		c.Illumina.ReadThrough = types.IlluminaReadThroughNone
		e = NewEngine(c)
		if p, err = e.newPipeline(GenerateOpts{}, nil); err != nil {
			t.Fatal(err)
		}
		for range 20000 {
			var rec seqread.Record
			if frag, _, _ := p.fragment(r, readLen, &rec); len(frag) < readLen {
				t.Fatalf("read_through none: an insert of %d for reads of %d", len(frag), readLen)
			}
		}
		e.Close()
	}
}

// End to end: a named profile writes short pairs and failed reads 2 at its
// rates, the same for any number of workers, and Regenerate reproduces
// them. Without a profile (and with both set to none) there are none.
func TestReadThrough_Output(t *testing.T) {
	prof := throughProfile(t)
	c := binnedConfig(t.TempDir())
	c.ReadsPerBatch, c.TotalBatches = 10000, 2
	c.Illumina = types.IlluminaSpec{Profile: prof.Name}
	count := func(c types.SequencerConfig) (tree map[string][]byte, e *Engine, short, failed int) {
		c.OutputDir = t.TempDir()
		tree, e = runTree(t, c)
		r1, r2 := mateFiles(t, c)
		start := []byte(prof.ReadThrough.Mates[0].Bases[:12])
		for i := range r1 {
			// A read-through start in read 1 marks a short pair (12 bases of
			// it occur by chance in about 1 of 10^5 reads).
			if strings.Contains(r1[i].seq, string(start)) {
				short++
			}
			if float64(strings.Count(r2[i].seq, "G")) >= 0.8*float64(len(r2[i].seq)) {
				failed++
			}
		}
		return tree, e, short, failed
	}
	n := float64(c.ReadsPerBatch * c.TotalBatches)
	tree, e, short, failed := count(c)
	// A short pair's read 1 holds the start when its insert leaves 12
	// read-through cycles; the rest fall within a few percent.
	wantShort := belowShare(prof.ReadThrough, c.ReadLength-12) * n
	if math.Abs(float64(short)-wantShort) > 5*math.Sqrt(wantShort)+0.1*wantShort {
		t.Errorf("%d pairs with the read-through start, want about %.0f", short, wantShort)
	}
	wantFailed := prof.Read2Failure.Share * n
	if math.Abs(float64(failed)-wantFailed) > 5*math.Sqrt(wantFailed)+0.05*wantFailed {
		t.Errorf("%d reads 2 of 80 %% G, want about %.0f", failed, wantFailed)
	}
	t.Logf("%s: %d short pairs (want ~%.0f), %d failed reads 2 (want ~%.0f) of %.0f", prof.Name, short, wantShort, failed, wantFailed, n)

	for name, edit := range map[string]func(*types.SequencerConfig){
		"no profile": func(c *types.SequencerConfig) { c.Illumina.Profile = "" },
		"none": func(c *types.SequencerConfig) {
			c.Illumina.ReadThrough, c.Illumina.Read2Failures = types.IlluminaReadThroughNone, types.IlluminaReadThroughNone
		},
	} {
		cc := c
		edit(&cc)
		if _, _, s, f := count(cc); s > 2 || f > 2 {
			t.Errorf("%s: %d short pairs, %d failed reads 2", name, s, f)
		}
	}

	c8 := c
	c8.Workers = 8
	eight, _, _, _ := count(c8)
	for name, data := range tree {
		if !bytes.Equal(data, eight[name]) {
			t.Errorf("%s differs between 1 and 8 workers", name)
		}
	}

	m := e.Manifest()
	var files []RunFile
	var want []string
	k := 0
	for _, o := range m.Outputs {
		if o.Role != manifest.RoleFASTQ {
			continue
		}
		for _, r := range parseFASTQ(t, string(tree[filepath.Base(o.Path)])) {
			want = append(want, r.seq)
		}
		files = append(files, RunFile{FlowCell: 1, Batch: k/2 + 1, Mate: k%2 + 1, Reads: int(o.Reads)})
		k++
	}
	cfg := m.Config
	cfg.Seed = m.Seed
	var regen []string
	if _, err := NewEngineLog(cfg, nil).Regenerate(RegenOptions{Files: files}, func(_ RunFile, seq []byte) error {
		regen = append(regen, string(seq))
		return nil
	}); err != nil {
		t.Fatal(err)
	}
	if strings.Join(regen, "\n") != strings.Join(want, "\n") {
		t.Errorf("Regenerate: %d reads, not the run's %d", len(regen), len(want))
	}
}
