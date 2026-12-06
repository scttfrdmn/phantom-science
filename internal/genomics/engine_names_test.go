//go:build !release

package genomics

// Illumina read names (#46): run identity from the configuration or the
// seed, the lane (default 1) and a well of its own for every read (pair).

import (
	"path/filepath"
	"regexp"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
)

// nameFields returns the seven fields of r's read name.
func nameFields(t *testing.T, r fastqRec) []string {
	t.Helper()
	f := strings.Split(readName(r), ":")
	if len(f) != 7 {
		t.Fatalf("read name %q has %d fields", readName(r), len(f))
	}
	return f
}

// A run that sets no identity: a NovaSeq 6000 instrument, run number and S4
// flow cell from the seed, lane 1 (file names L001), and reads from tile
// 1101 on.
func TestNames_Defaults(t *testing.T) {
	c := binnedConfig(t.TempDir())
	c.Lane, c.ReadsPerBatch, c.TotalBatches = 0, 500, 2
	files := fileOutputs(t, c)
	for _, want := range []string{"Gold_S1_L001_R1_001.fastq", "Gold_S1_L001_R2_002.fastq"} {
		if _, ok := files[want]; !ok {
			t.Fatalf("no %s in %v", want, sortedKeys(files))
		}
	}
	r1, r2 := mateFiles(t, c)
	first := nameFields(t, r1[0])
	inst, flowCell := regexp.MustCompile(`^A0(0[1-9]\d\d|1\d{3})$`), regexp.MustCompile(`^H[A-Z0-9]{4}DSX[XY2357]$`)
	if !inst.MatchString(first[0]) || !flowCell.MatchString(first[2]) || first[3] != "1" || first[4] != "1101" {
		t.Errorf("first read %s: want instrument A0nnnn, an S4 flow cell, lane 1, tile 1101", readName(r1[0]))
	}
	for i := range r1 {
		if f := nameFields(t, r1[i]); f[0] != first[0] || f[1] != first[1] || f[2] != first[2] {
			t.Fatalf("read %s: another run identity than %s", readName(r1[i]), readName(r1[0]))
		}
		if readName(r1[i]) != readName(r2[i]) {
			t.Fatalf("pair %d: R1 %s, R2 %s", i+1, readName(r1[i]), readName(r2[i]))
		}
	}
	checkNames(t, r1)
	// Another seed, another run.
	c2 := c
	c2.Seed++
	o1, _ := mateFiles(t, c2)
	if f := nameFields(t, o1[0]); f[0] == first[0] && f[2] == first[2] {
		t.Errorf("seeds %d and %d: both %s", c.Seed, c2.Seed, readName(r1[0]))
	}
	if c.Lane = -1; NewEngine(c).Generate() == nil {
		t.Error("lane -1 accepted")
	}
}

// Configured identity is used as given: instrument_id, flowcell_id, a run
// folder run_id (its run number, and its instrument and flow cell when those
// are unset), lane and flow_cell_type's tiles.
func TestNames_Configured(t *testing.T) {
	c := binnedConfig(t.TempDir())
	c.ReadsPerBatch, c.TotalBatches = 300, 1
	c.InstrumentID, c.FlowCellID, c.FlowCellType, c.Lane = "A00777", "HQWERDRX2", "SP", 2
	r1, _ := mateFiles(t, c)
	if f := nameFields(t, r1[0]); f[0] != "A00777" || f[2] != "HQWERDRX2" || f[3] != "2" || f[4] != "2101" {
		t.Errorf("read %s: want A00777, HQWERDRX2, lane 2, tile 2101 (SP: bottom surface)", readName(r1[0]))
	}
	c.InstrumentID, c.FlowCellID, c.RunID = "", "", "240101_A00123_0042_BH5TNVDRXY"
	r1, _ = mateFiles(t, c)
	if f := nameFields(t, r1[0]); f[0] != "A00123" || f[1] != "42" || f[2] != "H5TNVDRXY" {
		t.Errorf("read %s: want the run folder's A00123, run 42, H5TNVDRXY", readName(r1[0]))
	}
	c.InstrumentID = "A01000"
	r1, _ = mateFiles(t, c)
	if f := nameFields(t, r1[0]); f[0] != "A01000" || f[1] != "42" {
		t.Errorf("read %s: instrument_id over the run folder's", readName(r1[0]))
	}
}

// Flow cells of one run share the instrument and differ in run number and
// flow cell; each starts at tile 1101.
func TestNames_FlowCells(t *testing.T) {
	c := binnedConfig(t.TempDir())
	c.FlowCells, c.TotalReads, c.ReadsPerBatch = 3, 40, 20
	tree, _ := runTree(t, c)
	seen := map[string]bool{}
	var inst string
	for name, recs := range fastqTree(t, tree) {
		if !strings.Contains(name, "_R1_001") {
			continue
		}
		f := nameFields(t, recs[0])
		if inst != "" && f[0] != inst {
			t.Errorf("%s: instrument %s, another flow cell's %s", name, f[0], inst)
		}
		inst = f[0]
		seen[f[1]+":"+f[2]] = true
		if f[4] != "1101" {
			t.Errorf("%s: first read %s, want tile 1101", name, readName(recs[0]))
		}
	}
	if len(seen) != 3 {
		t.Errorf("run numbers and flow cells %v, want 3 different", seen)
	}
}

// Names are those of the read's place in the flow cell's output, whichever
// way it is written: stream, files, or one file regenerated alone.
func TestNames_SameEverywhere(t *testing.T) {
	c := binnedConfig(t.TempDir())
	c.ReadsPerBatch, c.TotalBatches = 50, 3
	var stream []fastqRec
	for i, r := range parseFASTQ(t, string(streamOutput(t, c, GenerateOpts{}))) {
		if i%2 == 0 {
			stream = append(stream, r)
		}
	}
	r1, _ := mateFiles(t, c)
	if len(stream) != len(r1) {
		t.Fatalf("%d streamed pairs, %d in files", len(stream), len(r1))
	}
	for i := range r1 {
		if readName(stream[i]) != readName(r1[i]) {
			t.Fatalf("pair %d: stream %s, file %s", i+1, readName(stream[i]), readName(r1[i]))
		}
	}
	e := NewEngine(c)
	defer e.Close()
	path := filepath.Join(c.OutputDir, "b3.fastq")
	if err := e.GenerateFASTQFile(path, 3, 1); err != nil {
		t.Fatal(err)
	}
	b3 := parseFASTQ(t, string(mustRead(t, path)))
	for i, r := range b3 {
		if readName(r) != readName(r1[100+i]) {
			t.Fatalf("batch 3 read %d alone %s, in the run %s", i+1, readName(r), readName(r1[100+i]))
		}
	}
}

// A small run fills a tile at the sparsest measured density; a large one
// spreads over the lane.
func TestNames_Density(t *testing.T) {
	c := binnedConfig(t.TempDir())
	e := NewEngine(c)
	defer e.Close()
	if n := e.illuminaNames().PerTile(); n != illumina.MinReadsPerTile {
		t.Errorf("%d pairs: %d per tile", e.plannedReads(), n)
	}
	c.TotalBases, c.TotalBatches = 88_100_000_000, 0 // 30x of GRCh38 primary at 2x150
	e2 := NewEngine(c)
	defer e2.Close()
	if p := e2.plannedReads(); p != (88_100_000_000+299)/300 {
		t.Errorf("planned %d pairs, want %d", p, (88_100_000_000+299)/300)
	}
	if n := e2.illuminaNames().PerTile(); n < 300_000 || n > 320_000 {
		t.Errorf("30x on one S4 lane: %d pairs per tile, want about 314,000", n)
	}
}
