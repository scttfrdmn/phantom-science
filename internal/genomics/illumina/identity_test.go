//go:build !release

package illumina

import (
	"crypto/sha256"
	"encoding/binary"
	"encoding/hex"
	"hash"
	"math"
	"math/rand/v2"
	"testing"
)

// The NovaSeq 6000 profiles' parameters and output are pinned (#39): the
// generalisation of the binned model from NovaSeq's four values to the bin
// set a run writes must leave every NovaSeq profile, and so all default
// output, bit-identical. paramDigest hashes every parameter of a profile
// in a canonical order (the curves, class levels, context factors,
// stickiness and error curves of the bins below the top one in increasing
// order of quality); outputDigest hashes what the model draws from fixed
// seeds: qualities with and without sequence, for every class, the
// per-cycle targets, substitutions, error rates, mate classes and indel
// errors with their qualities. The pins were taken on v0.16.0, before the
// generalisation. Both leave out the reads' channel and homopolymer effects
// (#36), as illumina.channels none and illumina.homopolymer none do
// (withoutEffects), so that model stays v0.16.0's; channelDigest pins the
// channel effects and what the model draws with them, without the
// homopolymer effect (channelWant, taken when they were introduced), and
// homopolymerDigest the homopolymer effects and what the model draws with
// both, without the GC quality effect (homopolymerWant, likewise), and
// gcqualityDigest the GC quality effects and what the model draws with all
// three (gcqualityWant, likewise).
var identityWant = map[string][2]string{
	"novaseq6000-pooled": {"9baa2b388cf1deae72902782c5dc35c04bbf24105a1a84bd35c8b6560b8d4bd0",
		"e544635bff99e7b3e4946db65d5bdd528cf40a6ddcd4b2fe613a472d0e71682d"},
	"novaseq6000-drr394916": {"38e70a6c8a2e678c53a39b87db07d03a5570ab18bc3b8906c7e89ae6b058e411",
		"eba5285e44e7b026433d17a595fb25917ea98ab8d0aa04c0f743bf66f25722cf"},
	"novaseq6000-drr276626": {"7fce8197aed385a918a08e665d53c37809a9899f3cf56d0a1e97bccb3fc518c0",
		"6e03f18c88acdf543b913e33046ba4e2f8cef431b634a73d153f521662e1ae50"},
	"novaseq6000-err15600747": {"bb6b08de5f5afd2af0b34b140df206f694a4501f49594cc5c74e40697da57da9",
		"08eb973c530d7186022e2d45f7af59e119f6f1763f7e95e092484cc96a22fa85"},
}

// channelWant pins channelDigest, per profile.
var channelWant = map[string]string{
	"novaseq6000-pooled":      "5218d6bd66a721afa439cdeecc076f2877145f85a701fdc12a6ef90adec35fd4",
	"novaseq6000-drr394916":   "a95fc90edbc98192cd60335c6e4c91f22097a1e725377354715a2fc5a2fe4ca6",
	"novaseq6000-drr276626":   "65200b5f91762a3aa980592f6760b983402f42c09a605003b4ff8e3cf93b3a81",
	"novaseq6000-err15600747": "a4a092ad35e9a80700639799010b3070e18066e03131a4dbfa500469358e0811",
}

// homopolymerWant pins homopolymerDigest, per profile.
var homopolymerWant = map[string]string{
	"novaseq6000-pooled":      "45fbafdcd32427d8e726ef70752fc4617ec074834c29e0496bc6e2ecb426d4cc",
	"novaseq6000-drr394916":   "3d9f0de0add1c825f07daae0e413677f632aca95f839663314a3235f3f62e047",
	"novaseq6000-drr276626":   "24b779db5cfcbec886cb9bba7fdbeee1cd42a0e58c391ac1ccfee28bd198fad6",
	"novaseq6000-err15600747": "d9c7fa4ad27e50045160933735ba7d953a3eb4ae753dd96f1b2f997c4e3e2990",
}

// gcqualityWant pins gcqualityDigest, per profile.
var gcqualityWant = map[string]string{
	"novaseq6000-pooled":      "c0696ae884ba0cb1a816329ed357e4388a00972fa7e33f758f8a731a7632e82f",
	"novaseq6000-drr394916":   "4ad2480d9ed211f7bb92849075e3975d0c57bda89a0bdbc8087b621e48dc17df",
	"novaseq6000-drr276626":   "c127eb90d3746609af2ec03bd1f93094d2d522f1781d47466b6215fad09b0f93",
	"novaseq6000-err15600747": "9439b08f30a8e9b721da2e6243f9f8e120ad6703bd2dc12b99b024cd1e12ffed",
}

// linearWant pins the linear model's substitutions (ApplyErrors,
// SubstitutionRate), which use novaseq6000-drr276626's error model.
const linearWant = "62340a3dde756d5b3928252fcccea8db0ea8854b15c42c785c011eaa797efe0a"

type digest struct{ h hash.Hash }

func newDigest() *digest { return &digest{sha256.New()} }

func (d *digest) f(vs ...float64) {
	var b [8]byte
	for _, v := range vs {
		binary.LittleEndian.PutUint64(b[:], math.Float64bits(v))
		d.h.Write(b[:])
	}
}

func (d *digest) i(vs ...int) {
	var b [8]byte
	for _, v := range vs {
		binary.LittleEndian.PutUint64(b[:], uint64(int64(v)))
		d.h.Write(b[:])
	}
}

func (d *digest) s(v string) { d.h.Write([]byte(v)); d.h.Write([]byte{0}) }

func (d *digest) b(v []byte) { d.i(len(v)); d.h.Write(v) }

func (d *digest) sum() string { return hex.EncodeToString(d.h.Sum(nil)) }

func digestRun(d *digest, r RunInfo) {
	d.s(r.Accession)
	d.s(r.Study)
	d.s(r.Instrument)
	d.s(r.Center)
	d.s(r.Library)
	d.i(r.ReadLength, r.Pairs)
}

// paramDigest hashes every parameter of p in a canonical order.
func paramDigest(p *Profile) string {
	d := newDigest()
	d.s(p.Name)
	digestRun(d, p.Run)
	d.i(len(p.Runs))
	for _, r := range p.Runs {
		digestRun(d, r)
	}
	st := p.Stats
	d.f(st.MeanQ[:]...)
	d.f(st.FracQ30[:]...)
	v0 := st.statLower(0)
	d.f(v0[:]...)
	v1 := st.statLower(1)
	d.f(v1[:]...)
	d.f(st.InsertMedian, st.InsertMean, st.InsertSD)
	for _, q := range []QualityParams{p.Read1, p.Read2} {
		d.b(q.binValues())
		d.i(q.Knots...)
		lower := q.lowerBins()
		d.i(lower)
		for b := range lower {
			v := q.frac(b)
			d.i(len(v))
			d.f(v...)
			d.f(q.final(b))
			d.f(q.stick(b))
		}
		d.i(len(q.Classes))
		for _, k := range q.Classes {
			d.f(k.Weight)
			for b := range lower {
				d.f(k.mult(b))
			}
			if k.Context == nil {
				d.i(0)
				continue
			}
			d.i(1)
			for b := range lower {
				d.f(k.Context.factors(b)[:]...)
				for e := range 625 {
					d.f(k.Context.extended(e, b))
				}
			}
		}
		d.f(q.NoCall)
	}
	d.i(len(p.Pairs.Joint))
	for _, row := range p.Pairs.Joint {
		d.f(row...)
	}
	e := p.Errors
	d.b(e.bins())
	d.f(e.topRate())
	for b := range len(e.bins()) - 2 {
		early, late, tau := e.curve(b)
		d.f(early, late, tau)
	}
	d.f(e.BaseFactor[:]...)
	for _, row := range e.Matrix {
		d.f(row[:]...)
	}
	ip := p.Indels
	for _, t := range [][]float64{ip.HPIns, ip.HPDel, ip.STRIns, ip.STRDel} {
		d.i(len(t))
		d.f(t...)
	}
	d.f(ip.BgIns, ip.BgDel)
	for _, t := range [][]float64{ip.HPInsSize[0], ip.HPInsSize[1], ip.HPDelSize[0], ip.HPDelSize[1],
		ip.STRInsSize, ip.STRDelSize, ip.BgInsSize, ip.BgDelSize, ip.InsQual[:], ip.DelQual[:]} {
		d.i(len(t))
		d.f(t...)
	}
	d.s(string(p.InsertSize.Dist))
	d.f(p.InsertSize.Mean, p.InsertSize.SD)
	d.i(p.InsertSize.Min, p.InsertSize.Max)
	d.f(p.freq[:]...)
	return d.sum()
}

// identitySeq returns n random bases, about 1 % N and some long
// homopolymers.
func identitySeq(r *rand.Rand, n int) []byte {
	s := make([]byte, n)
	for i := range s {
		switch u := r.IntN(1000); {
		case u < 10:
			s[i] = 'N'
		case u < 60 && i > 0:
			s[i] = s[i-1]
		default:
			s[i] = acgt[r.IntN(4)]
		}
	}
	return s
}

// outputDigest hashes what p's models draw from fixed seeds.
func outputDigest(p *Profile) string {
	d := newDigest()
	for mate, q := range []QualityParams{p.Read1, p.Read2} {
		r, sr := newRand(uint64(100+mate)), newRand(uint64(200+mate))
		for _, n := range []int{0, 1, 2, 3, 50, 149, 150, 151, 152, 250} {
			for range 200 {
				d.b(q.Qualities(r, n))
			}
			for c := range n {
				v := q.Target(c, n)
				d.f(v[:]...)
			}
		}
		for _, n := range []int{151, 150, 40, 300} {
			for range 500 {
				seq := identitySeq(sr, n)
				d.b(q.QualitiesFor(r, seq))
				for k := -1; k <= len(q.Classes); k++ {
					d.b(q.QualitiesForClass(r, seq, k))
				}
			}
			seq := identitySeq(sr, n)
			for c := range n {
				v := q.TargetFor(seq, c)
				d.f(v[:]...)
			}
		}
	}
	e := p.Errors
	r, sr := newRand(300), newRand(301)
	for range 2000 {
		seq := identitySeq(sr, 151)
		qual := p.Read1.QualitiesFor(r, seq)
		e.Apply(r, seq, qual)
		d.b(seq)
		d.b(qual)
	}
	for q := range 50 {
		for c := 0; c < 320; c += 7 {
			d.f(e.Rate(byte(q), c))
		}
	}
	for i := range 20000 {
		k1, k2 := p.Pairs.Classes(float64(i) / 20000)
		d.i(k1, k2)
	}
	m := indelModel(p)
	r, sr = newRand(400), newRand(401)
	for range 3000 {
		t := identitySeq(sr, 420)
		read, edits := m.Read(r, t, 151, nil)
		d.b(read)
		d.i(len(edits))
		for _, x := range edits {
			ins := 0
			if x.Insertion {
				ins = 1
			}
			d.i(x.Cycle, x.Pos, x.Len, ins, int(x.Class), x.Repeat)
		}
		qual := p.Read1.QualitiesFor(r, read)
		m.Qualities(r, qual, edits)
		d.b(qual)
	}
	return d.sum()
}

// withoutEffects returns p without its reads' channel and homopolymer
// effects (#36), the model of illumina.channels none and
// illumina.homopolymer none.
func withoutEffects(p *Profile) *Profile {
	q := withoutHomopolymer(p)
	q.Read1, q.Read2 = q.Read1.WithoutChannels(), q.Read2.WithoutChannels()
	q.Pairs.ChannelCorr = 0
	return q
}

// withoutGCQuality returns p without its reads' GC quality effects, the
// model of illumina.gc_quality none.
func withoutGCQuality(p *Profile) *Profile {
	q := *p
	q.Read1, q.Read2 = p.Read1.WithoutGCQuality(), p.Read2.WithoutGCQuality()
	return &q
}

// gcqualityDigest hashes p's GC quality effects (bins and class weights)
// and what the model draws with them (and the channel and homopolymer
// effects) from fixed seeds, for reads of GC from 0.1 to 0.9, with and
// without runs of A or T.
func gcqualityDigest(p *Profile) string {
	d := newDigest()
	for _, q := range []QualityParams{p.Read1, p.Read2} {
		g := q.GCQuality
		if g == nil {
			d.i(0)
			continue
		}
		d.i(1, len(g.Edges))
		d.f(g.Edges...)
		for _, row := range g.Weight {
			d.f(row...)
		}
	}
	gp := p.Pairs.WithGCQuality(p.Read1, p.Read2)
	r, sr := newRand(800), newRand(801)
	for _, n := range []int{151, 150, 40, 300} {
		for range 500 {
			gc := 0.1 + 0.8*sr.Float64()
			seq := make([]byte, n)
			for i := range seq {
				if sr.Float64() < gc {
					seq[i] = "GC"[sr.IntN(2)]
				} else {
					seq[i] = "AT"[sr.IntN(2)]
				}
			}
			if sr.IntN(4) == 0 {
				at := sr.IntN(n)
				for i := range min(6+sr.IntN(20), n-at) {
					seq[at+i] = 'A'
				}
			}
			mate2 := identitySeq(sr, n)
			pairs := p.Pairs
			if gp != nil {
				pairs = gp.For(seq, mate2)
			}
			pair := pairs.Draw(r, true)
			for mate, q := range []QualityParams{p.Read1, p.Read2} {
				s := [][]byte{seq, mate2}[mate]
				d.b(q.QualitiesForDraw(r, s, pair[mate]))
				d.b(q.QualitiesFor(r, s))
				for c := 0; c < n; c += 7 {
					d.f(q.TargetFor(s, c)...)
				}
			}
		}
	}
	return d.sum()
}

// withoutHomopolymer returns p without its reads' homopolymer effects.
func withoutHomopolymer(p *Profile) *Profile {
	q := *p
	q.Read1, q.Read2 = p.Read1.WithoutHomopolymer(), p.Read2.WithoutHomopolymer()
	return &q
}

// channelDigest hashes p's channel effects (the classes' offsets, slopes
// and Cholesky factors, the bin scales, the stickiness refitted with them
// and the mates' correlation) and what the model draws with them from
// fixed seeds: the pairs' draws, and qualities for them, for every class
// and with a drawn class.
func channelDigest(p *Profile) string {
	d := newDigest()
	for _, q := range []QualityParams{p.Read1, p.Read2} {
		d.i(len(q.ChannelScale), len(q.ChannelStick))
		d.f(q.ChannelScale...)
		d.f(q.ChannelStick...)
		for _, k := range q.Classes {
			if k.Channel == nil {
				d.i(0)
				continue
			}
			d.i(1, len(k.Channel.Offset))
			for _, o := range k.Channel.Offset {
				d.f(o[:]...)
			}
			d.f(k.Channel.Slope[:]...)
			d.f(k.Channel.Chol[:]...)
		}
	}
	d.f(p.Pairs.ChannelCorr)
	r, sr := newRand(600), newRand(601)
	for _, n := range []int{151, 150, 40, 300} {
		for range 500 {
			pair := p.Pairs.Draw(r, true)
			for mate, q := range []QualityParams{p.Read1, p.Read2} {
				dr := pair[mate]
				d.i(dr.Class)
				d.f(dr.Channel[:]...)
				seq := identitySeq(sr, n)
				d.b(q.QualitiesForDraw(r, seq, dr))
				d.b(q.QualitiesFor(r, seq))
				for k := -1; k <= len(q.Classes); k++ {
					d.b(q.QualitiesForClass(r, seq, k))
				}
			}
		}
	}
	return d.sum()
}

// homopolymerDigest hashes p's homopolymer effects (bins, additions, run
// rates, strengths, stickiness, read classes and the mates' joint class
// weights for them) and what the model draws with them (and the channel
// effects)
// from fixed seeds, for reads with runs of A, T, C and G of 6 to 40 at
// every place.
func homopolymerDigest(p *Profile) string {
	d := newDigest()
	for _, q := range []QualityParams{p.Read1, p.Read2} {
		h := q.Homopolymer
		if h == nil {
			d.i(0)
			continue
		}
		d.i(1, len(h.Lengths), len(h.Offsets), len(h.Rate))
		d.i(h.Lengths...)
		d.i(h.Offsets...)
		for _, row := range h.Add {
			for _, v := range row {
				d.f(v...)
			}
		}
		d.f(h.Rate...)
		d.i(len(h.Strength))
		for _, row := range h.Strength {
			d.f(row...)
		}
		d.i(len(h.Stick), len(h.Weight), len(h.RunWeight))
		d.f(h.Stick...)
		d.f(h.Weight...)
		d.f(h.RunWeight...)
		for _, v := range h.Mult {
			d.f(v...)
		}
		for c := 0; c < 400; c += 3 {
			d.f(h.expected(c)...)
		}
		for _, n := range []int{40, 150, 151, 300} {
			lv, _ := h.levels(n, len(q.Bins)-2)
			d.f(lv[:len(q.Bins)-2]...)
		}
	}
	for _, joint := range p.Pairs.HomopolymerJoint {
		d.i(len(joint))
		for _, row := range joint {
			d.f(row...)
		}
	}
	r, sr := newRand(700), newRand(701)
	for _, n := range []int{151, 150, 40, 300} {
		for range 500 {
			seq := identitySeq(sr, n)
			at, b := sr.IntN(n), "ATCG"[sr.IntN(4)]
			for i := range min(6+sr.IntN(35), n-at) {
				seq[at+i] = b
			}
			pairs := p.Pairs
			if h1, h2 := p.Read1.Homopolymer, p.Read2.Homopolymer; h1 != nil && h2 != nil {
				pairs = pairs.WithHomopolymer(h1.HasRun(seq), h2.HasRun(seq))
			}
			pair := pairs.Draw(r, true)
			for mate, q := range []QualityParams{p.Read1, p.Read2} {
				d.b(q.QualitiesForDraw(r, seq, pair[mate]))
				for k := -1; k <= len(q.Classes); k++ {
					d.b(q.QualitiesForClass(r, seq, k))
				}
				for c := 0; c < n; c += 5 {
					d.f(q.TargetFor(seq, c)...)
				}
			}
		}
	}
	return d.sum()
}

func linearDigest() string {
	d := newDigest()
	r, sr := newRand(500), newRand(501)
	for range 2000 {
		seq := identitySeq(sr, 151)
		qual := make([]byte, len(seq))
		for i := range qual {
			qual[i] = byte(max(2, 41-i/4-sr.IntN(3)))
		}
		ApplyErrors(r, seq, qual)
		d.b(seq)
		d.b(qual)
	}
	for q := range 50 {
		for c := 0; c < 320; c += 7 {
			d.f(SubstitutionRate(byte(q), c))
		}
	}
	return d.sum()
}

func TestNovaSeqProfiles_Identity(t *testing.T) {
	for name, want := range identityWant {
		p, err := LookupProfile(name)
		if err != nil {
			t.Fatal(err)
		}
		if got := paramDigest(p); got != want[0] {
			t.Errorf("%s: parameter digest %s, want %s", name, got, want[0])
		}
		if got := outputDigest(withoutEffects(p)); got != want[1] {
			t.Errorf("%s: output digest %s, want %s", name, got, want[1])
		}
		if !p.Read1.HasChannels() || !p.Read2.HasChannels() {
			t.Errorf("%s: no channel effects", name)
		}
		if got := channelDigest(withoutHomopolymer(p)); got != channelWant[name] {
			t.Errorf("%s: channel digest %s, want %s", name, got, channelWant[name])
		}
		if p.Read1.Homopolymer == nil || p.Read2.Homopolymer == nil {
			t.Errorf("%s: no homopolymer effects", name)
		}
		if got := homopolymerDigest(withoutGCQuality(p)); got != homopolymerWant[name] {
			t.Errorf("%s: homopolymer digest %s, want %s", name, got, homopolymerWant[name])
		}
		if p.Read1.GCQuality == nil || p.Read2.GCQuality == nil {
			t.Errorf("%s: no GC quality effects", name)
		}
		if got := gcqualityDigest(p); got != gcqualityWant[name] {
			t.Errorf("%s: GC quality digest %s, want %s", name, got, gcqualityWant[name])
		}
	}
	if got := linearDigest(); got != linearWant {
		t.Errorf("linear model: digest %s, want %s", got, linearWant)
	}
}
