package genomics

// Allele draws for positioned variants (#41).
//
// The positioned variants that fit in a read (fragment) are grouped into
// sites, the records at one position, and the sites into clusters, runs
// of sites whose REF spans overlap. Clusters are drawn right to left and
// the sites of a cluster left to right, with one r.Float64() per site:
// record i of the site is drawn ALT with probability c_i, and the site is
// REF with the remaining probability. c_i is the record's AF conditioned on
// no ALT at the sites to its left whose records' spans cover it:
//
//	c_i = AF_i / Π_e (1 - p_e)
//
// p_e is the probability that site e is drawn ALT with a record that
// covers the site: the sum of those records' c. A site covered by an ALT
// already drawn is not drawn, because the two alleles cannot be on one
// haplotype. Each record therefore carries its ALT in a fraction AF of the
// fragments that contain it, and no two planted alleles overlap.
//   - Records at one position, such as a split multi-allelic site, are one
//     categorical draw.
//   - A record inside a longer REF is drawn at AF / (1 - AF of the longer
//     record) where the longer record is REF, so it keeps its AF.
//
// This is exact while the sites covering a site cover each other, as nested
// records do. It needs the AFs of the records covering a site, and of the
// site's records, to sum to at most 1. When they sum to more, no draw can
// give each its AF. Then c is capped at 1, a site's records are scaled to
// sum to 1, and the draw is counted (Engine.UnmetVariantDraws). Drawing the
// covering records first keeps this rare: a long deletion over many SNVs
// conditions each SNV on the deletion alone. Conditioning the deletion on
// all its SNVs, which this draw treats as independent, would often need a
// probability above 1.
//
// A cluster of one site with one record is drawn ALT when r.Float64() < AF,
// as before #41, and clusters are drawn in the order sites were before. So
// output for variants that do not overlap is unchanged.
//
// With a sample's genotypes (variants_sample, #42) nothing is drawn per
// site. The read (fragment) draws its haplotype h, r.IntN(2), and each
// site carries the ALT that haplotype h carries (VariantRecord.Haps), or
// REF. An ALT whose span covers another ALT planted on the haplotype is not
// planted (a phased VCF has none) and is counted, as is a second ALT of one
// haplotype at one position.

import (
	"cmp"
	"math/rand/v2"
	"slices"
)

// afTolerance absorbs rounding when checking that AFs sum to at most 1.
const afTolerance = 1e-9

// siteDraws is the reusable scratch space of the allele draws of one read
// (fragment).
type siteDraws struct {
	// spans are the sites that fit in the read, in descending order, and
	// siteOpts their records (spans[i].first to spans[i].last).
	spans    []siteSpan
	siteOpts []*VariantRecord
	// drawn holds the records of the cluster's sites drawn so far, and
	// drawnSites where each site's records start in drawn.
	drawn      []drawnOpt
	drawnSites []int
	// opts and sites are the scratch space of drawHaplotype.
	opts  []siteOption
	sites []drawnSite
	// refs and alts are the alleles to write: REF for every record of a
	// site drawn REF, and the drawn ALT of each site drawn ALT (in
	// descending offset order).
	refs, alts []placedAllele
	// genotyped selects the genotype draw; hap is the haplotype (0 or 1)
	// the last draw used.
	genotyped bool
	hap       int
}

// siteSpan is a site that fits in the read: its records, its offset in the
// read and the end of its longest REF.
type siteSpan struct {
	first, last int
	off, maxEnd int64
}

// drawnOpt is a record of a site already drawn in the cluster: where its
// REF span ends in the read, its conditional ALT probability, and whether
// it was drawn ALT.
type drawnOpt struct {
	end    int64
	c      float64
	chosen bool
}

// siteOption is one record of the site drawHaplotype is drawing.
type siteOption struct {
	v       *VariantRecord
	blocked bool // an ALT was planted inside its REF span
}

// drawnSite is a site drawHaplotype has drawn, to the right of the one it
// is drawing.
type drawnSite struct {
	off int64 // offset in the read
	alt bool  // planted ALT
}

// placedAllele is a record whose REF or ALT is written at offset off.
type placedAllele struct {
	v   *VariantRecord
	off int64
}

// draw draws the alleles of variants (sorted by descending position) that
// fit in a read of window bases whose first base is the 0-based reference
// position start, filling d.refs and d.alts. It returns how many site draws
// could not give every record its AF (genotyped: how many ALTs of the
// haplotype could not be planted).
func (d *siteDraws) draw(r *rand.Rand, start, window int64, variants []VariantRecord) int {
	d.sites, d.refs, d.alts = d.sites[:0], d.refs[:0], d.alts[:0]
	if d.genotyped {
		return d.drawHaplotype(r, start, window, variants)
	}
	d.spans, d.siteOpts = d.spans[:0], d.siteOpts[:0]
	for i := 0; i < len(variants); {
		j := i + 1
		for j < len(variants) && variants[j].Position == variants[i].Position {
			j++
		}
		off := (variants[i].Position - 1) - start
		if variants[i].Position <= 0 || off < 0 {
			i = j
			continue
		}
		sp := siteSpan{first: len(d.siteOpts), off: off, maxEnd: off}
		for ; i < j; i++ {
			v := &variants[i]
			end := off + int64(len(v.Ref))
			if len(v.Ref) == 0 || len(v.Alt) == 0 || end > window {
				continue
			}
			d.siteOpts = append(d.siteOpts, v)
			sp.maxEnd = max(sp.maxEnd, end)
		}
		if sp.last = len(d.siteOpts); sp.last > sp.first {
			d.spans = append(d.spans, sp)
		}
	}
	unmet := 0
	for c := 0; c < len(d.spans); {
		// The cluster runs from site c leftwards while a site's span
		// reaches the leftmost site so far.
		lo, e := d.spans[c].off, c+1
		for e < len(d.spans) && d.spans[e].maxEnd > lo {
			lo = d.spans[e].off
			e++
		}
		d.drawn, d.drawnSites = d.drawn[:0], d.drawnSites[:0]
		for s := e - 1; s >= c; s-- {
			if d.drawSite(r, d.spans[s]) {
				unmet++
			}
		}
		c = e
	}
	// ALTs are written right to left; a cluster's were drawn left to right.
	slices.SortStableFunc(d.alts, func(a, b placedAllele) int { return cmp.Compare(b.off, a.off) })
	return unmet
}

// drawSite draws one site of the cluster being drawn, after the sites to
// its left, and reports whether its records could not all get their AF.
func (d *siteDraws) drawSite(r *rand.Rand, sp siteSpan) bool {
	noAlt, blocked := 1.0, false
	for k, lo := range d.drawnSites {
		hi := len(d.drawn)
		if k+1 < len(d.drawnSites) {
			hi = d.drawnSites[k+1]
		}
		p := 0.0
		for _, o := range d.drawn[lo:hi] {
			if o.end > sp.off {
				p += o.c
				blocked = blocked || o.chosen
			}
		}
		noAlt *= 1 - min(1, p)
	}
	first := len(d.drawn)
	d.drawnSites = append(d.drawnSites, first)
	sum, short := 0.0, false
	for _, v := range d.siteOpts[sp.first:sp.last] {
		c := min(v.Freq, 1)
		switch {
		case !(c > 0): // also NaN
			c = 0
		case c > noAlt*(1+afTolerance):
			short, c = true, 1
		default:
			c = min(1, c/noAlt)
		}
		d.drawn = append(d.drawn, drawnOpt{end: sp.off + int64(len(v.Ref)), c: c})
		sum += c
	}
	opts := d.drawn[first:]
	if sum > 1+afTolerance {
		short = true
	}
	if sum > 1 {
		for k := range opts {
			opts[k].c /= sum
		}
	}
	if blocked {
		return short
	}
	u, cum := r.Float64(), 0.0
	for k := range opts {
		if cum += opts[k].c; u < cum {
			opts[k].chosen = true
			d.alts = append(d.alts, placedAllele{v: d.siteOpts[sp.first+k], off: sp.off})
			return short
		}
	}
	for _, v := range d.siteOpts[sp.first:sp.last] {
		d.refs = append(d.refs, placedAllele{v: v, off: sp.off})
	}
	return short
}

// drawHaplotype is draw for a sample's genotypes: it draws the haplotype
// and plants its alleles.
func (d *siteDraws) drawHaplotype(r *rand.Rand, start, window int64, variants []VariantRecord) int {
	if len(variants) == 0 {
		return 0
	}
	d.hap = r.IntN(2)
	bit := uint8(1) << d.hap
	conflicts := 0
	for i := 0; i < len(variants); {
		j := i + 1
		for j < len(variants) && variants[j].Position == variants[i].Position {
			j++
		}
		site := variants[i:j]
		i = j
		off := (site[0].Position - 1) - start
		if site[0].Position <= 0 || off < 0 {
			continue
		}
		var alt *VariantRecord
		d.opts = d.opts[:0]
		for k := range site {
			v := &site[k]
			end := off + int64(len(v.Ref))
			if len(v.Ref) == 0 || len(v.Alt) == 0 || end > window {
				continue
			}
			blocked := false
			for s := len(d.sites) - 1; s >= 0 && d.sites[s].off < end; s-- {
				blocked = blocked || d.sites[s].alt
			}
			switch {
			case v.Haps&bit == 0:
				d.opts = append(d.opts, siteOption{v: v, blocked: blocked})
			case blocked || alt != nil:
				conflicts++
			default:
				alt = v
			}
		}
		if alt == nil && len(d.opts) == 0 {
			continue
		}
		d.sites = append(d.sites, drawnSite{off: off, alt: alt != nil})
		if alt != nil {
			d.alts = append(d.alts, placedAllele{v: alt, off: off})
			continue
		}
		for _, o := range d.opts {
			if !o.blocked {
				d.refs = append(d.refs, placedAllele{v: o.v, off: off})
			}
		}
	}
	return conflicts
}
