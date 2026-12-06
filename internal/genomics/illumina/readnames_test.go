//go:build !release

package illumina

import (
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
	"testing"
)

// namesRoot holds scripts/acceptance/illumina_names.sh's tables: the read
// names of five NovaSeq 6000 runs (#46).
var namesRoot = filepath.Join(resultsRoot, "names")

// The NovaSeq 6000 system guide's tile counts: S1 624, S2 1408 and S4 3744
// tiles per flow cell (lanes × surfaces × swaths × tiles per swath); SP
// is imaged on the bottom surface only (tiles 2101 to 2278).
func TestFlowCell_Tiles(t *testing.T) {
	for _, tc := range []struct {
		typ         string
		perCell     int
		first, last int
	}{{"SP", 312, 2101, 2278}, {"S1", 624, 1101, 2278}, {"S2", 1408, 1101, 2488}, {"s4", 3744, 1101, 2678}, {"", 3744, 1101, 2678}, {"P3", 3744, 1101, 2678}} {
		f := FlowCellOf(tc.typ)
		tiles := f.Tiles()
		if len(tiles)*f.Lanes != tc.perCell || tiles[0] != tc.first || tiles[len(tiles)-1] != tc.last {
			t.Errorf("%q: %d tiles per lane (%d to %d) on %d lanes, want %d per flow cell, %d to %d",
				tc.typ, len(tiles), tiles[0], tiles[len(tiles)-1], f.Lanes, tc.perCell, tc.first, tc.last)
		}
		for i := 1; i < len(tiles); i++ {
			if tiles[i] <= tiles[i-1] {
				t.Fatalf("%q: tiles %d then %d", tc.typ, tiles[i-1], tiles[i])
			}
		}
	}
}

// Every well is a distinct position of the lattice, in row then x order,
// with odd index sum.
func TestWell_Lattice(t *testing.T) {
	xi, yj := map[int]int{}, map[int]int{}
	for i, x := range wellX {
		xi[x] = i
	}
	for j, y := range wellY {
		yj[y] = j
	}
	px, py := -1, -1
	for w := range int64(WellsPerTile) {
		x, y := Well(w)
		i, okx := xi[x]
		j, oky := yj[y]
		if !okx || !oky || (i+j)%2 != 1 {
			t.Fatalf("well %d at (%d, %d): not on the lattice with odd index sum", w, x, y)
		}
		if !(y > py || y == py && x > px) {
			t.Fatalf("well %d at (%d, %d) after (%d, %d)", w, x, y, px, py)
		}
		px, py = x, y
	}
	if WellsPerTile != 4076928 || wellX[0] != 1009 || wellX[len(wellX)-1] != 32994 || wellY[0] != 1000 || wellY[len(wellY)-1] != 37059 {
		t.Errorf("%d wells, x %d..%d, y %d..%d", WellsPerTile, wellX[0], wellX[len(wellX)-1], wellY[0], wellY[len(wellY)-1])
	}
}

// The lattice is the measured runs' (profile_names.go is fit_names.py's
// output): every x and y of every run is a lattice position, the union
// covers it, and every read's well has an odd index sum.
func TestCalibration_NamesLattice(t *testing.T) {
	defer func(d string) { resultsDir = d }(resultsDir)
	resultsDir = namesRoot
	runs := readTSV(t, "names_runs.tsv")
	if len(runs) != 5 {
		t.Fatalf("%d runs in names_runs.tsv, want 5", len(runs))
	}
	lx, ly := map[int]bool{}, map[int]bool{}
	for _, x := range wellX {
		lx[x] = true
	}
	for _, y := range wellY {
		ly[y] = true
	}
	ux, uy := map[int]bool{}, map[int]bool{}
	for _, r := range runs {
		run := r["run"]
		if num(t, r["odd_lattice_share"]) != 1 || num(t, r["repeated_share"]) != 0 {
			t.Errorf("%s: odd lattice share %s, repeated names %s", run, r["odd_lattice_share"], r["repeated_share"])
		}
		for axis, lat := range map[string]map[int]bool{"x": lx, "y": ly} {
			resultsDir = filepath.Join(namesRoot, "sets", run)
			for _, row := range readTSV(t, "names_"+axis+".tsv") {
				v, _ := strconv.Atoi(row[axis])
				if !lat[v] {
					t.Errorf("%s: %s = %d is not a lattice position", run, axis, v)
				}
				if axis == "x" {
					ux[v] = true
				} else {
					uy[v] = true
				}
			}
			resultsDir = namesRoot
		}
		if !defaultFlowCellID.MatchString(r["flowcell"]) || !defaultInstrument.MatchString(r["instrument"]) {
			t.Errorf("%s: instrument %s, flow cell %s: not of the defaults' form", run, r["instrument"], r["flowcell"])
		}
		if n := num(t, r["run_number"]); n < 1 || n > 999 {
			t.Errorf("%s: run number %v outside the defaults' 1 to 999", run, n)
		}
	}
	if len(ux) != len(wellX) || len(uy) != len(wellY) {
		t.Errorf("the runs cover %d of %d x and %d of %d y", len(ux), len(wellX), len(uy), len(wellY))
	}
	// Reads per tile: the sparsest full tiles (ERR15600747) set the floor.
	for _, r := range runs {
		if r["full_tile_reads_min"] != "" && num(t, r["full_tile_reads_min"]) < MinReadsPerTile*0.98 {
			t.Errorf("%s: full tiles of %s reads, below MinReadsPerTile %d", r["run"], r["full_tile_reads_min"], MinReadsPerTile)
		}
	}
}

var (
	defaultInstrument = regexp.MustCompile(`^A0(0[1-9]\d\d|1\d{3})$`)
	defaultFlowCellID = regexp.MustCompile(`^H[A-Z0-9]{4}D[RMS]X[XY2357]$`)
)

// Generated names are unique, in tile, row and x order, on the lattice,
// MinReadsPerTile to a tile for a small run and spread over the lane's
// tiles for a large one, and continue on the next lane past its tiles.
func TestNames_Placement(t *testing.T) {
	fc := FlowCellOf("S4")
	tiles := fc.Tiles()
	for _, tc := range []struct {
		reads   int64
		perTile int64
	}{{1000, MinReadsPerTile}, {200000, MinReadsPerTile}, {300_000_000, (300_000_000 + int64(len(tiles)) - 1) / int64(len(tiles))}, {9e9, fc.maxReadsPerTile()}} {
		n := NewNames("A00123", 7, "HABCDDSXX", 2, fc, tc.reads, 42)
		if n.PerTile() != tc.perTile {
			t.Errorf("%d reads: %d per tile, want %d", tc.reads, n.PerTile(), tc.perTile)
		}
	}
	n := NewNames("A00123", 7, "HABCDDSXX", 2, fc, 200000, 42)
	seen := map[string]bool{}
	var prev [4]int
	tilesUsed := map[int]bool{}
	for g := range int64(200000) {
		name := n.Name(g)
		if seen[name] {
			t.Fatalf("read %d: name %s repeated", g, name)
		}
		seen[name] = true
		f := strings.Split(name, ":")
		if len(f) != 7 || f[0] != "A00123" || f[1] != "7" || f[2] != "HABCDDSXX" || f[3] != "2" {
			t.Fatalf("read %d: name %s", g, name)
		}
		var k [4]int
		for i, j := range []int{3, 4, 6, 5} {
			k[i], _ = strconv.Atoi(f[j])
		}
		if g > 0 && !less4(prev, k) {
			t.Fatalf("read %d: %s not after %v", g, name, prev)
		}
		prev = k
		tilesUsed[k[1]] = true
	}
	if len(tilesUsed) != 6 || !tilesUsed[1101] || !tilesUsed[1106] {
		t.Errorf("200,000 reads in tiles %v, want 1101 to 1106", tilesUsed)
	}
	// Past the lane's tiles: the next lane.
	last := NewNames("A00123", 7, "HABCDDSXX", 2, fc, 1000, 42)
	if f := strings.Split(last.Name(int64(len(tiles))*MinReadsPerTile), ":"); f[3] != "3" || f[4] != "1101" {
		t.Errorf("read past lane 2's tiles: %v, want lane 3 tile 1101", f)
	}
	// The positions depend on the key, the identity not.
	if NewNames("A00123", 7, "HABCDDSXX", 2, fc, 200000, 43).Name(5) == n.Name(5) {
		t.Error("another key gives the same position")
	}
}

func less4(a, b [4]int) bool {
	for i := range a {
		if a[i] != b[i] {
			return a[i] < b[i]
		}
	}
	return false
}

// The defaults have the form of the measured runs' identities, and differ
// between seeds.
func TestNames_Defaults(t *testing.T) {
	instruments, cells := map[string]bool{}, map[string]bool{}
	for seed := range uint64(2000) {
		inst := DefaultInstrument(seed)
		for _, typ := range []string{"SP", "S2", "S4"} {
			run, cell := DefaultRun(seed, FlowCellOf(typ))
			code := FlowCellOf(typ).Code
			if !defaultFlowCellID.MatchString(cell) || cell[6] != code || run < 1 || run > 999 {
				t.Fatalf("seed %d, %s: run %d, flow cell %s", seed, typ, run, cell)
			}
			cells[cell] = true
		}
		if !defaultInstrument.MatchString(inst) {
			t.Fatalf("seed %d: instrument %s", seed, inst)
		}
		instruments[inst] = true
	}
	if len(instruments) < 1000 || len(cells) < 5990 {
		t.Errorf("%d instruments and %d flow cells from 2000 seeds", len(instruments), len(cells))
	}
}

func TestParseRunFolder(t *testing.T) {
	for _, tc := range []struct {
		id, inst, cell string
		run            int
		ok             bool
	}{
		{"240101_A00123_0001_BH5TNVDRXY", "A00123", "H5TNVDRXY", 1, true},
		{"240101_M00123_0001_000000000-XXXXX", "M00123", "000000000-XXXXX", 1, true},
		{"240101_VH00123_0042_AHXXXXXXXXXXXX", "VH00123", "HXXXXXXXXXXXX", 42, true},
		{"run-7", "", "", 0, false},
		{"", "", "", 0, false},
	} {
		inst, run, cell, ok := ParseRunFolder(tc.id)
		if inst != tc.inst || run != tc.run || cell != tc.cell || ok != tc.ok {
			t.Errorf("%q: %q %d %q %v", tc.id, inst, run, cell, ok)
		}
	}
}
