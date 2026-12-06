package illumina

import (
	"fmt"
	"regexp"
	"strconv"
	"strings"
)

// Read names (#46). Illumina 1.8+ names a read
// <instrument>:<run number>:<flow cell>:<lane>:<tile>:<x>:<y>, with x and y
// the cluster's position in the tile. Tools read run identity from it
// (read groups take the flow cell and lane from the first read) and
// optical duplicates from tile, x and y.
//
// The layout is NovaSeq 6000's, as the qualities are
// (scripts/acceptance/illumina_names.sh; results/names, measured on the
// first 200,000 reads of five NovaSeq 6000 runs, DRR394916's names not
// kept by its submitter). Patterned flow cells put clusters in wells on a
// hexagonal lattice, the same in every run and tile: 3,539 x positions
// from 1009 to 32994 (steps of 9 or 10) and 2,304 y positions from 1000 to
// 37059 (steps of 15 or 16), the union of the runs' (profile_names.go),
// with the x index i and the y index j of every read's well summing to an
// odd number: 4,076,928 wells per tile. Reads come in tile order, and
// within a tile by row (y), then x. A sample's reads per tile depend on
// its share of the lane: 38,596 to 39,346 in ERR15600747's full tiles,
// 152,440 in DRR276626's first tile, more than 200,000 in DRR260182's and
// two others'.

// WellsPerTile is the number of wells of a tile: two rows hold wellNX (an
// even row those of odd i, an odd row those of even i).
const WellsPerTile = wellNY / 2 * wellNX

// wellX and wellY are the lattice's x and y positions.
var wellX, wellY = lattice(wellXFirst, wellXStep, wellXSteps), lattice(wellYFirst, wellYStep, wellYSteps)

// lattice returns first and the positions after it, each step's excess
// over step a digit of steps.
func lattice(first, step int, steps string) []int {
	v := make([]int, 1, len(steps)+1)
	v[0] = first
	for i := range len(steps) {
		v = append(v, v[i]+step+int(steps[i]-'0'))
	}
	return v
}

// MinReadsPerTile is the fewest reads a run places in a tile: the
// sparsest measured sample's (ERR15600747, a 39th of an SP lane).
const MinReadsPerTile = 39000

// FlowCell is a NovaSeq 6000 flow-cell type: its lanes, imaged surfaces,
// swaths per lane and tiles per swath (NovaSeq 6000 Sequencing System
// Guide, 1000000019358, "Flow cell tiles"; SP is imaged on the bottom
// surface only), the letter its IDs carry (H????D<code>X?), and its rated
// output, which bounds the reads of a tile.
type FlowCell struct {
	Type          string
	Lanes         int
	Surfaces      []int // 1 top, 2 bottom, in imaging order
	Swaths        int
	TilesPerSwath int
	Code          byte
	Reads         int64 // rated reads passing filter per flow cell
}

// flowCells are the NovaSeq 6000 flow-cell types. Reads: Illumina's
// specification of reads passing filter per flow cell (v1.5 reagents,
// upper end): SP 800 M, S1 1.6 B, S2 4.1 B, S4 10 B.
var flowCells = []FlowCell{
	{Type: "SP", Lanes: 2, Surfaces: []int{2}, Swaths: 2, TilesPerSwath: 78, Code: 'R', Reads: 800e6},
	{Type: "S1", Lanes: 2, Surfaces: []int{1, 2}, Swaths: 2, TilesPerSwath: 78, Code: 'R', Reads: 1.6e9},
	{Type: "S2", Lanes: 2, Surfaces: []int{1, 2}, Swaths: 4, TilesPerSwath: 88, Code: 'M', Reads: 4.1e9},
	{Type: "S4", Lanes: 4, Surfaces: []int{1, 2}, Swaths: 6, TilesPerSwath: 78, Code: 'S', Reads: 10e9},
}

// DefaultFlowCell is the flow-cell type of a run that names none (or one
// that is not a NovaSeq 6000 type).
const DefaultFlowCell = "S4"

// FlowCellOf returns the NovaSeq 6000 flow-cell type named typ (case and
// surrounding space ignored), or DefaultFlowCell's when typ names none.
func FlowCellOf(typ string) FlowCell {
	t := strings.ToUpper(strings.TrimSpace(typ))
	for _, f := range flowCells {
		if f.Type == t {
			return f
		}
	}
	return FlowCellOf(DefaultFlowCell)
}

// Tiles returns the tile numbers of one lane, in imaging order: surface,
// swath, tile (1101, 1102, ... 1178, 1201, ...).
func (f FlowCell) Tiles() []int {
	var t []int
	for _, s := range f.Surfaces {
		for w := 1; w <= f.Swaths; w++ {
			for i := 1; i <= f.TilesPerSwath; i++ {
				t = append(t, s*1000+w*100+i)
			}
		}
	}
	return t
}

// maxReadsPerTile returns the reads of a tile at the flow cell's rated
// output.
func (f FlowCell) maxReadsPerTile() int64 {
	return f.Reads / int64(f.Lanes*len(f.Surfaces)*f.Swaths*f.TilesPerSwath)
}

// Well returns the position (x, y) of well w (0 <= w < WellsPerTile) of a
// tile, wells numbered by row, then x.
func Well(w int64) (x, y int) {
	pair, r := w/wellNX, int(w%wellNX)
	j, i := 2*int(pair), 2*r+1
	if r >= wellNX/2 {
		j, i = j+1, 2*(r-wellNX/2)
	}
	return wellX[i], wellY[j]
}

// Names names the reads of one run: it places read (pair) g, in output
// order, in a well of its own, perTile reads to a tile, each in a span of
// WellsPerTile/perTile wells at a position drawn from (key, g). Names are
// therefore unique, in tile, row and x order, and need no draw from the
// read's streams. A run with more reads than its lane's tiles hold at
// perTile continues on the next lanes.
type Names struct {
	instrument, flowCell string
	run, lane            int
	tiles                []int
	perTile              int64
	key                  uint64
}

// NewNames returns the names of a run of about reads reads (pairs) on lane
// lane of flow cell id (of type fc), run number run of instrument. Its
// reads spread over the lane's tiles, at no fewer than MinReadsPerTile and
// no more than the flow cell's rated output per tile. key seeds the
// positions.
func NewNames(instrument string, run int, id string, lane int, fc FlowCell, reads int64, key uint64) *Names {
	tiles := fc.Tiles()
	per := (reads + int64(len(tiles)) - 1) / int64(len(tiles))
	per = min(max(per, MinReadsPerTile), fc.maxReadsPerTile())
	return &Names{instrument: instrument, flowCell: id, run: run, lane: lane, tiles: tiles, perTile: per, key: key}
}

// Name returns the name of read (pair) g (0-based, in output order).
func (n *Names) Name(g int64) string {
	t, k := g/n.perTile, g%n.perTile
	lane := n.lane + int(t/int64(len(n.tiles)))
	tile := n.tiles[t%int64(len(n.tiles))]
	lo, hi := k*WellsPerTile/n.perTile, (k+1)*WellsPerTile/n.perTile
	w := lo + int64(unit(splitmix64(n.key^uint64(g)*0x9e3779b97f4a7c15))*float64(hi-lo)) // #nosec G115 -- g >= 0
	x, y := Well(min(w, hi-1))
	b := make([]byte, 0, len(n.instrument)+len(n.flowCell)+32)
	b = append(b, n.instrument...)
	b = append(b, ':')
	b = strconv.AppendInt(b, int64(n.run), 10)
	b = append(b, ':')
	b = append(b, n.flowCell...)
	for _, v := range [...]int{lane, tile, x, y} {
		b = append(b, ':')
		b = strconv.AppendInt(b, int64(v), 10)
	}
	return string(b)
}

// PerTile returns the reads placed in each tile.
func (n *Names) PerTile() int64 { return n.perTile }

// unit returns u's top 53 bits as a float64 in [0, 1).
func unit(u uint64) float64 { return float64(float64(u>>11) / (1 << 53)) }

// splitmix64 is SplitMix64's output function.
func splitmix64(x uint64) uint64 {
	x += 0x9e3779b97f4a7c15
	x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9
	x = (x ^ (x >> 27)) * 0x94d049bb133111eb
	return x ^ (x >> 31)
}

// Run identity defaults, derived from seeds so that a run is reproducible:
// a NovaSeq 6000 instrument A0nnnn (A00100 to A01999: the measured runs'
// are A00433 to A00949), a run number 1 to 999 (28 to 815), and a flow-cell
// ID H, four of A-Z and 0-9, D, the type's letter, X and one of X, Y, 2, 3,
// 5 and 7 (HCC33DSXX, HGT2NDSXY, HGT7YDSXY, H222YDRX2, HM22JDSX7).

// DefaultInstrument returns the instrument of seed.
func DefaultInstrument(seed uint64) string {
	return fmt.Sprintf("A0%04d", 100+splitmix64(seed^instrumentTag)%1900)
}

// DefaultRun returns the run number and flow-cell ID of seed on a flow
// cell of type fc.
func DefaultRun(seed uint64, fc FlowCell) (run int, flowCell string) {
	const alnum = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789"
	const last = "XY2357"
	u := splitmix64(seed ^ runTag)
	run = 1 + int(u%999)
	u = splitmix64(u)
	b := []byte{'H', 0, 0, 0, 0, 'D', fc.Code, 'X', last[u%uint64(len(last))]}
	for i := 1; i <= 4; i++ {
		u = splitmix64(u)
		b[i] = alnum[u%uint64(len(alnum))]
	}
	return run, string(b)
}

// Seed tags of the run identity defaults.
const (
	instrumentTag uint64 = 0x696e737472756d65 // "instrume"
	runTag        uint64 = 0x696c6c756d72756e // "illumrun"
)

// runFolder matches an Illumina run folder name, YYMMDD_<instrument>_<run
// number>_<flow cell>, the flow cell prefixed with the side (A or B) on
// instruments that hold two.
var runFolder = regexp.MustCompile(`^\d{6}_([A-Za-z0-9]+)_(\d{1,5})_([AB]?)([A-Za-z0-9-]+)$`)

// ParseRunFolder returns the instrument, run number and flow-cell ID of the
// run folder name id, or ok false when id is not one.
func ParseRunFolder(id string) (instrument string, run int, flowCell string, ok bool) {
	m := runFolder.FindStringSubmatch(id)
	if m == nil {
		return "", 0, "", false
	}
	run, err := strconv.Atoi(m[2])
	if err != nil {
		return "", 0, "", false
	}
	return m[1], run, m[4], true
}
