//go:build !release

package genomics

// Golden/structure tests that pin the shape of Illumina output: file names,
// record counts, header formats, read and quality lengths, the quality string
// of the linear-decay model, and the RG tag. They were written before the
// read pipeline refactor so the refactor provably preserves the output
// (only the randomness source changes).

import (
	"bytes"
	"os"
	"path/filepath"
	"regexp"
	"sort"
	"strconv"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// illuminaHeader matches
// @<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y> <mate>:N:0:1[\tRG:Z:<id>]
var illuminaHeader = regexp.MustCompile(`^@([A-Za-z0-9]+):(\d+):([A-Za-z0-9-]+):(\d+):([12][1-6]\d\d):(\d+):(\d+) ([12]):N:0:1(\tRG:Z:(\S+))?$`)

// wellKey is a read name's position: lane, tile, y, x.
type wellKey [4]int

// headerWell returns the position in header's read name.
func headerWell(t *testing.T, header string) wellKey {
	t.Helper()
	m := illuminaHeader.FindStringSubmatch(header)
	if m == nil {
		t.Fatalf("header %q does not match the Illumina format", header)
	}
	var k wellKey
	for i, g := range []int{4, 5, 7, 6} {
		k[i], _ = strconv.Atoi(m[g])
	}
	return k
}

// checkNames checks that the reads of one mate, in output order, have
// unique names in lane, tile, row (y) and x order, as a real run's.
func checkNames(t *testing.T, recs []fastqRec) {
	t.Helper()
	var prev wellKey
	for i, r := range recs {
		k := headerWell(t, r.header)
		if i > 0 && !lessWell(prev, k) {
			t.Fatalf("read %d %q is not after the read before (%v)", i+1, r.header, prev)
		}
		prev = k
	}
}

func lessWell(a, b wellKey) bool {
	for i := range a {
		if a[i] != b[i] {
			return a[i] < b[i]
		}
	}
	return false
}

var acgt = regexp.MustCompile(`^[ACGT]+$`)

// goldenConfig is a small Illumina run with the linear quality model and no
// sequencing errors (#27 made binned qualities and errors the default), so
// the golden tests can pin exact qualities and error-free bases. The binned
// default has its own tests (engine_illumina_test.go).
func goldenConfig(dir string) types.SequencerConfig {
	return types.SequencerConfig{
		Illumina:      types.IlluminaSpec{QualityModel: types.IlluminaQualityLinear},
		SampleName:    "Gold",
		Lane:          3,
		OutputDir:     dir,
		ReadLength:    60,
		ReadsPerBatch: 7,
		TotalBatches:  2,
		BaseQuality:   38,
		QualityDecay:  0.25,
	}
}

// decayQuality is the expected ASCII quality string of the linear-decay model.
func decayQuality(c types.SequencerConfig) string {
	const chars = "!\"#$%&'()*+,-./0123456789:;<=>?@ABCDEFGHIJ"
	var b strings.Builder
	for i := 0; i < c.ReadLength; i++ {
		q := c.BaseQuality - int(float64(i)*c.QualityDecay)
		if q < 2 {
			q = 2
		}
		if q > len(chars)-1 {
			q = len(chars) - 1
		}
		b.WriteByte(chars[q])
	}
	return b.String()
}

type fastqRec struct{ header, seq, plus, qual string }

func parseFASTQ(t *testing.T, data string) []fastqRec {
	t.Helper()
	lines := strings.Split(strings.TrimSuffix(data, "\n"), "\n")
	if len(lines)%4 != 0 {
		t.Fatalf("FASTQ has %d lines, not a multiple of 4", len(lines))
	}
	var recs []fastqRec
	for i := 0; i < len(lines); i += 4 {
		recs = append(recs, fastqRec{lines[i], lines[i+1], lines[i+2], lines[i+3]})
	}
	return recs
}

func checkRecord(t *testing.T, c types.SequencerConfig, r fastqRec, mate int, rg string) {
	t.Helper()
	m := illuminaHeader.FindStringSubmatch(r.header)
	if m == nil {
		t.Fatalf("header %q does not match the Illumina format", r.header)
	}
	if m[4] != strconv.Itoa(max(c.Lane, 1)) || m[8] != strconv.Itoa(mate) {
		t.Errorf("header %q: want lane %d mate %d", r.header, max(c.Lane, 1), mate)
	}
	if m[10] != rg {
		t.Errorf("header %q: RG = %q, want %q", r.header, m[10], rg)
	}
	if len(r.seq) != c.ReadLength || !acgt.MatchString(r.seq) {
		t.Errorf("sequence %q: want %d ACGT bases", r.seq, c.ReadLength)
	}
	if r.plus != "+" {
		t.Errorf("separator %q, want +", r.plus)
	}
	if want := decayQuality(c); r.qual != want {
		t.Errorf("quality %q, want %q", r.qual, want)
	}
}

func TestGolden_FileOutputSingleEnd(t *testing.T) {
	c := goldenConfig(t.TempDir())
	e := NewEngine(c)
	defer e.Close()
	if err := e.Generate(); err != nil {
		t.Fatal(err)
	}
	var names []string
	entries, _ := os.ReadDir(c.OutputDir)
	for _, de := range entries {
		names = append(names, de.Name())
	}
	sort.Strings(names)
	want := []string{"Gold_S1_L003_001.fastq", "Gold_S1_L003_002.fastq"}
	if strings.Join(names, ",") != strings.Join(append(want, "phantom-manifest.json"), ",") { // the run manifest (#16)
		t.Fatalf("files %v, want %v", names, want)
	}
	if got := e.GeneratedFiles(); len(got) != 2 || filepath.Base(got[0]) != want[0] || filepath.Base(got[1]) != want[1] {
		t.Errorf("GeneratedFiles = %v", got)
	}
	var all []fastqRec
	for _, name := range want {
		data, err := os.ReadFile(filepath.Join(c.OutputDir, name))
		if err != nil {
			t.Fatal(err)
		}
		recs := parseFASTQ(t, string(data))
		if len(recs) != c.ReadsPerBatch {
			t.Fatalf("%s: %d records, want %d", name, len(recs), c.ReadsPerBatch)
		}
		for _, r := range recs {
			checkRecord(t, c, r, 1, "")
		}
		all = append(all, recs...)
	}
	checkNames(t, all) // the second file's reads follow the first's
}

func TestGolden_FileOutputPairedEnd(t *testing.T) {
	c := goldenConfig(t.TempDir())
	c.PairedEnd = true
	c.TotalBatches = 1
	e := NewEngine(c)
	defer e.Close()
	if err := e.Generate(); err != nil {
		t.Fatal(err)
	}
	var mates [2][]fastqRec
	for mate, name := range map[int]string{1: "Gold_S1_L003_R1_001.fastq", 2: "Gold_S1_L003_R2_001.fastq"} {
		data, err := os.ReadFile(filepath.Join(c.OutputDir, name))
		if err != nil {
			t.Fatal(err)
		}
		recs := parseFASTQ(t, string(data))
		if len(recs) != c.ReadsPerBatch {
			t.Fatalf("%s: %d records", name, len(recs))
		}
		for _, r := range recs {
			checkRecord(t, c, r, mate, "")
		}
		mates[mate-1] = recs
	}
	checkNames(t, mates[0])
	for i := range mates[0] {
		if readName(mates[0][i]) != readName(mates[1][i]) {
			t.Errorf("pair %d: R1 %s, R2 %s", i+1, readName(mates[0][i]), readName(mates[1][i]))
		}
	}
}

func TestGolden_GenerateFASTQFile(t *testing.T) {
	c := goldenConfig(t.TempDir())
	e := NewEngine(c)
	defer e.Close()
	path := filepath.Join(c.OutputDir, "custom.fastq")
	if err := e.GenerateFASTQFile(path, 5, 2); err != nil {
		t.Fatal(err)
	}
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	recs := parseFASTQ(t, string(data))
	if len(recs) != c.ReadsPerBatch {
		t.Fatalf("%d records", len(recs))
	}
	for _, r := range recs {
		checkRecord(t, c, r, 2, "")
	}
	checkNames(t, recs)
}

func TestGolden_WriterInterleavedPairedWithRG(t *testing.T) {
	c := goldenConfig(t.TempDir())
	c.PairedEnd = true
	e := NewEngine(c)
	defer e.Close()
	var buf bytes.Buffer
	if err := e.GenerateToWriter(&buf, GenerateOpts{SampleID: "tumor"}); err != nil {
		t.Fatal(err)
	}
	recs := parseFASTQ(t, buf.String())
	if len(recs) != c.TotalBatches*c.ReadsPerBatch*2 {
		t.Fatalf("%d records", len(recs))
	}
	var r1 []fastqRec
	for i := 0; i < len(recs); i += 2 {
		checkRecord(t, c, recs[i], 1, "tumor")
		checkRecord(t, c, recs[i+1], 2, "tumor")
		if readName(recs[i]) != readName(recs[i+1]) {
			t.Errorf("pair %d: R1 %s, R2 %s", i/2+1, readName(recs[i]), readName(recs[i+1]))
		}
		r1 = append(r1, recs[i])
	}
	checkNames(t, r1)
}

// Region reads are named like any other (#46: names that encoded the start
// repeated whenever two reads shared one), and their starts are in the
// truth table.
func TestGolden_WriterRegionTruth(t *testing.T) {
	c := goldenConfig(t.TempDir())
	c.ReadsPerBatch = 2000
	c.TotalBatches = 1
	e := NewEngine(c)
	defer e.Close()
	region := &GenomicRegion{Chromosome: "chr7", Start: 123_400_000, End: 123_400_500}
	var buf, truth bytes.Buffer
	if err := e.GenerateToWriter(&buf, GenerateOpts{RefRegion: region, Truth: &truth}); err != nil {
		t.Fatal(err)
	}
	recs := parseFASTQ(t, buf.String())
	rows := parseTruth(t, truth.Bytes())
	if len(recs) != c.ReadsPerBatch || len(rows) != len(recs) {
		t.Fatalf("%d records, %d truth rows", len(recs), len(rows))
	}
	starts := map[int64]int{}
	for i, r := range recs {
		checkRecord(t, c, r, 1, "")
		row := rows[i]
		if row.name != readName(r) || row.chrom != "chr7" || row.minus || row.length != c.ReadLength {
			t.Fatalf("read %s: truth row %+v", readName(r), row)
		}
		if row.start < region.Start || row.start >= region.End-int64(c.ReadLength) {
			t.Errorf("read start %d outside [%d,%d)", row.start, region.Start, region.End-int64(c.ReadLength))
		}
		starts[row.start]++
	}
	checkNames(t, recs)
	if len(starts) >= len(recs) {
		t.Fatalf("%d starts for %d reads: the test needs reads that share a start", len(starts), len(recs))
	}
}

func TestGolden_WriterRegionTooSmall(t *testing.T) {
	c := goldenConfig(t.TempDir())
	e := NewEngine(c)
	defer e.Close()
	err := e.GenerateToWriter(&bytes.Buffer{}, GenerateOpts{RefRegion: &GenomicRegion{Chromosome: "chr1", Start: 0, End: 60}})
	if err == nil || !strings.Contains(err.Error(), "too small") {
		t.Errorf("want region too small error, got %v", err)
	}
}
