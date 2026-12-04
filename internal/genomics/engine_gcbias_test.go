//go:build !release

package genomics

// Tests of the library GC bias (illumina.gc_bias, #36).

import (
	"bytes"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/internal/genomics/illumina"
	"github.com/scttfrdmn/phantom-science/internal/genomics/manifest"
	"github.com/scttfrdmn/phantom-science/internal/genomics/seqread"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// gcReference writes a reference of two contigs of equal length, chrL of
// about 25 % GC and chrH of about 60 %, and returns its path and contigs.
func gcReference(t *testing.T) (string, map[string]string) {
	t.Helper()
	r := rand.New(rand.NewPCG(36, 4)) // #nosec G404 -- test data
	contig := func(gc float64) string {
		b := make([]byte, 30000)
		for i := range b {
			switch u := r.Float64(); {
			case u < gc/2:
				b[i] = 'G'
			case u < gc:
				b[i] = 'C'
			case u < (1+gc)/2:
				b[i] = 'A'
			default:
				b[i] = 'T'
			}
		}
		return string(b)
	}
	seqs := map[string]string{"chrL": contig(0.25), "chrH": contig(0.60)}
	var buf strings.Builder
	for _, name := range []string{"chrL", "chrH"} {
		buf.WriteString(">" + name + "\n")
		s := seqs[name]
		for i := 0; i < len(s); i += 60 {
			buf.WriteString(s[i:min(i+60, len(s))] + "\n")
		}
	}
	path := filepath.Join(t.TempDir(), "gc.fa")
	if err := os.WriteFile(path, []byte(buf.String()), 0o600); err != nil {
		t.Fatal(err)
	}
	return path, seqs
}

// gcBiasProfile is the profile the engine tests use: the fitted profile
// whose bias separates the two contigs of gcReference most.
func gcBiasProfile(t *testing.T, seqs map[string]string, n int) (*illumina.Profile, float64) {
	t.Helper()
	var best *illumina.Profile
	bestShare := 0.5
	for _, p := range illumina.Profiles() {
		if !p.GCBias.Enabled() {
			continue
		}
		if share := expectedShare(p.GCBias, seqs, n); best == nil || math.Abs(share-0.5) > math.Abs(bestShare-0.5) {
			best, bestShare = p, share
		}
	}
	if best == nil {
		t.Fatal("no profile has a GC bias")
	}
	return best, bestShare
}

// expectedShare is the share of chrH among kept fragments of n bases: every
// window of either contig is drawn equally often (equal lengths) and kept
// with the bias at its GC.
func expectedShare(b illumina.GCBias, seqs map[string]string, n int) float64 {
	sum := map[string]float64{}
	for name, s := range seqs {
		for i := 0; i+n <= len(s); i++ {
			k, _ := illumina.GCPercent([]byte(s[i : i+n]))
			sum[name] += b.Keep[k]
		}
	}
	return sum["chrH"] / (sum["chrH"] + sum["chrL"])
}

// Fragments sampled from a reference are kept by their GC (#36): with a
// profile named, the share of fragments from the GC-rich contig is the one
// the profile's bias gives (the windows of each contig weighted by Keep at
// their GC), and with gc_bias none it is a half; fragment lengths stay
// those of the insert-size distribution; the output is the same for any
// number of workers; and Regenerate reproduces the run from its manifest.
func TestGCBias_FragmentsKeptByGC(t *testing.T) {
	path, seqs := gcReference(t)
	const insert = 300
	prof, want := gcBiasProfile(t, seqs, insert)
	c := binnedConfig(t.TempDir())
	c.ReadLength, c.ReadsPerBatch, c.TotalBatches = 100, 3000, 2
	c.Illumina = types.IlluminaSpec{Profile: prof.Name, Errors: types.IlluminaErrorsNone,
		InsertSize: types.InsertSizeSpec{Dist: types.InsertSizeNormal, Mean: insert, SD: 1, Min: insert, Max: insert}}
	c.ReferencePath = path

	share := func(c types.SequencerConfig) (map[string][]byte, *Engine, float64, int) {
		c.OutputDir = t.TempDir()
		tree, e := runTree(t, c)
		high, n := 0, 0
		for name, data := range tree {
			if !strings.HasSuffix(name, ".truth.tsv") {
				continue
			}
			for _, row := range parseTruth(t, data) {
				if row.length != insert {
					t.Fatalf("fragment of %d bases, not the insert size %d", row.length, insert)
				}
				n++
				if row.chrom == "chrH" {
					high++
				}
			}
		}
		if n != c.ReadsPerBatch*c.TotalBatches {
			t.Fatalf("%d fragments in the truth tables, want %d", n, c.ReadsPerBatch*c.TotalBatches)
		}
		return tree, e, float64(high) / float64(n), n
	}
	tree, e, got, n := share(c)
	sd := math.Sqrt(want * (1 - want) / float64(n))
	if math.Abs(want-0.5) < 5*sd {
		t.Fatalf("%s: the bias gives chrH a share of %.3f, too close to 0.5 to test with %d fragments", prof.Name, want, n)
	}
	t.Logf("%s: chrH has %.4f of %d fragments, the bias gives %.4f ± %.4f", prof.Name, got, n, want, sd)
	if math.Abs(got-want) > 5*sd {
		t.Errorf("%s: chrH has %.4f of the fragments, want %.4f ± %.4f", prof.Name, got, want, sd)
	}
	none := c
	none.Illumina.GCBias = types.IlluminaGCBiasNone
	if _, _, g, _ := share(none); math.Abs(g-0.5) > 5*math.Sqrt(0.25/float64(n)) {
		t.Errorf("gc_bias none: chrH has %.4f of the fragments, want 0.5", g)
	}

	c8 := c
	c8.Workers = 8
	eight, _, _, _ := share(c8)
	for name, data := range tree {
		if !bytes.Equal(data, eight[name]) {
			t.Errorf("%s differs between 1 and 8 workers", name)
		}
	}

	m := e.Manifest()
	if m.Config.Illumina.Profile != prof.Name {
		t.Fatalf("manifest profile %q", m.Config.Illumina.Profile)
	}
	var files []RunFile
	var want2 []string
	k := 0
	for _, o := range m.Outputs {
		if o.Role != manifest.RoleFASTQ {
			continue
		}
		for _, r := range parseFASTQ(t, string(tree[filepath.Base(o.Path)])) {
			want2 = append(want2, r.seq)
		}
		files = append(files, RunFile{FlowCell: 1, Batch: k/2 + 1, Mate: k%2 + 1, Reads: int(o.Reads)})
		k++
	}
	cfg := m.Config
	cfg.Seed, cfg.ReferencePath = m.Seed, path
	var regen []string
	if _, err := NewEngineLog(cfg, nil).Regenerate(RegenOptions{Files: files, Reference: m.Reference}, func(_ RunFile, seq []byte) error {
		regen = append(regen, string(seq))
		return nil
	}); err != nil {
		t.Fatal(err)
	}
	if strings.Join(regen, "\n") != strings.Join(want2, "\n") {
		t.Errorf("Regenerate: %d reads, not the run's %d", len(regen), len(want2))
	}
}

// A fragment the bias does not keep is replaced by another of the same
// length from the same stream: every draw for one fragment has its insert
// size, the fragment returned is the last one drawn, and a fragment kept
// with probability MinGCKeep is returned at about that rate.
func TestGCBias_RedrawsKeepTheLength(t *testing.T) {
	c := binnedConfig(t.TempDir())
	c.Illumina.InsertSize = types.InsertSizeSpec{Mean: 300, SD: 40}
	e := NewEngine(c)
	defer e.Close()
	var calls []int
	var last []byte
	e.fragments = func(_ *rand.Rand, n int) (string, int64, bool, []byte, error) {
		base := byte('G')
		if len(calls)%2 == 0 {
			base = 'A' // GC 0, kept with MinGCKeep
		}
		calls = append(calls, n)
		last = bytes.Repeat([]byte{base}, n)
		return "chrT", 0, false, bytes.Clone(last), nil
	}
	p, err := e.newPipeline(GenerateOpts{}, nil)
	if err != nil {
		t.Fatal(err)
	}
	keep := make([]float64, illumina.GCPercents)
	for i := range keep {
		keep[i] = 1
	}
	keep[0] = illumina.MinGCKeep
	p.gcBias = &illumina.GCBias{Keep: keep}
	r := rand.New(rand.NewPCG(36, 5)) // #nosec G404 -- test data
	const frags = 20000
	keptA := 0
	for i := 0; i < frags; i++ {
		var rec seqread.Record
		calls = calls[:0] // each fragment's first draw is of GC 0, the next of GC 100
		frag, _, err := p.fragment(r, c.ReadLength, &rec)
		if err != nil {
			t.Fatal(err)
		}
		for _, n := range calls {
			if n != calls[0] || n != len(frag) {
				t.Fatalf("fragment %d: draws of %v bases for a fragment of %d", i, calls, len(frag))
			}
		}
		if !bytes.Equal(frag, last) {
			t.Fatalf("fragment %d is not the last one drawn", i)
		}
		if frag[0] == 'A' {
			keptA++
		} else if len(calls) != 2 {
			t.Fatalf("fragment %d: %d draws, want 2", i, len(calls))
		}
	}
	p0 := illumina.MinGCKeep
	if sd := math.Sqrt(frags * p0 * (1 - p0)); math.Abs(float64(keptA)-frags*p0) > 5*sd {
		t.Errorf("%d of %d GC-0 fragments kept, want %g", keptA, frags, p0)
	}
}

// gc_bias resolves like the insert size: empty, the profile's bias when a
// profile is named and none otherwise; "profile" the profile's (the
// default profile's without one; novaseq6000-pooled has none); "none"
// none. Only paired-end fragments from a reference with binned qualities
// are biased, and an unknown value, or "profile" with the linear model, is
// rejected.
func TestGCBias_Resolution(t *testing.T) {
	def, err := illumina.LookupProfile("")
	if err != nil {
		t.Fatal(err)
	}
	named, err := illumina.LookupProfile("novaseq6000-drr394916")
	if err != nil {
		t.Fatal(err)
	}
	if def.GCBias.Enabled() || !named.GCBias.Enabled() {
		t.Fatalf("GC bias: %s %v, %s %v; want none and one", def.Name, def.GCBias.Enabled(), named.Name, named.GCBias.Enabled())
	}
	sampler := func(*rand.Rand, int) (string, int64, bool, []byte, error) { return "", 0, false, nil, nil }
	for _, tc := range []struct {
		name    string
		spec    types.IlluminaSpec
		single  bool
		noRef   bool
		want    *illumina.GCBias
		wantErr string
	}{
		{name: "no profile", spec: types.IlluminaSpec{}},
		{name: "profile named", spec: types.IlluminaSpec{Profile: named.Name}, want: &named.GCBias},
		{name: "profile named, none", spec: types.IlluminaSpec{Profile: named.Name, GCBias: "none"}},
		{name: "named, profile", spec: types.IlluminaSpec{Profile: named.Name, GCBias: "profile"}, want: &named.GCBias},
		{name: "no profile, profile (the default has none)", spec: types.IlluminaSpec{GCBias: "profile"}},
		{name: "default named", spec: types.IlluminaSpec{Profile: def.Name}},
		{name: "single-end", spec: types.IlluminaSpec{Profile: named.Name}, single: true},
		{name: "no reference", spec: types.IlluminaSpec{Profile: named.Name}, noRef: true},
		{name: "unknown", spec: types.IlluminaSpec{GCBias: "pcr"}, wantErr: `unknown illumina gc_bias "pcr"`},
		{name: "linear", spec: types.IlluminaSpec{QualityModel: "linear", GCBias: "profile"}, wantErr: "needs quality_model binned"},
	} {
		c := binnedConfig(t.TempDir())
		c.Illumina = tc.spec
		c.PairedEnd = !tc.single
		if err := c.Illumina.Validate(); tc.wantErr != "" {
			if err == nil || !strings.Contains(err.Error(), tc.wantErr) {
				t.Errorf("%s: Validate() = %v, want %q", tc.name, err, tc.wantErr)
			}
			continue
		} else if err != nil {
			t.Fatalf("%s: %v", tc.name, err)
		}
		e := NewEngine(c)
		if !tc.noRef {
			e.fragments = sampler
		}
		got, err := e.gcBias()
		e.Close()
		if err != nil || got != tc.want {
			t.Errorf("%s: gcBias() = %p, %v; want %p", tc.name, got, err, tc.want)
		}
	}
}
