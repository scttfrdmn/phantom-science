package genomics

// Allele draws for positioned variants (#41).
//
// The positioned variants that fit in a read (fragment) are grouped into
// sites, the records at one position, and drawn right to left with one
// r.Float64() per site: record i of the site is drawn ALT with probability
// c_i, and the site is REF with the remaining probability. c_i is the
// record's AF conditioned on no ALT at the sites to its right that its REF
// span covers:
//
//	c_i = AF_i / Π_s (1 - p_s)
//
// p_s is the probability that site s is drawn ALT when no ALT lies in its
// own records' spans: the sum of its c. A record whose span covers a site
// drawn ALT is not drawn, because the two alleles cannot be on one
// haplotype. Each record therefore carries its ALT in a fraction AF of the
// fragments that contain it, and no two planted alleles overlap.
//   - Records at one position, such as a split multi-allelic site, are one
//     categorical draw.
//   - A record inside a longer REF is drawn at its AF, and the longer record
//     at its AF among the fragments where the inner record is REF.
//
// This is exact while the sites in a record's span depend only on each
// other, as nested records do. When the AFs of overlapping records sum to
// more than 1, no draw can give each its AF. Then c is capped at 1, a site's
// records are scaled to sum to 1, and the draw is counted
// (Engine.UnmetVariantDraws).
//
// A site with a single record and no other site in its span is drawn ALT
// when r.Float64() < AF, as before #41, so output for variants that do not
// overlap is unchanged.

import "math/rand/v2"

// afTolerance absorbs rounding when checking that AFs sum to at most 1.
const afTolerance = 1e-9

// siteDraws is the reusable scratch space of the allele draws of one read
// (fragment).
type siteDraws struct {
	opts  []siteOption
	sites []drawnSite
	// refs and alts are the alleles to write, in descending offset order:
	// REF for every record of a site drawn REF (except records blocked by
	// an ALT in their span), and the drawn ALT of each site drawn ALT.
	refs, alts []placedAllele
}

// siteOption is one record of the site being drawn.
type siteOption struct {
	v       *VariantRecord
	c       float64 // conditional ALT probability
	blocked bool    // an ALT was drawn inside its REF span
}

// drawnSite is a site already drawn, to the right of the one being drawn.
type drawnSite struct {
	off  int64   // offset in the read
	pAlt float64 // probability of an ALT here with none inside its span
	alt  bool    // drawn ALT
}

// placedAllele is a record whose REF or ALT is written at offset off.
type placedAllele struct {
	v   *VariantRecord
	off int64
}

// draw draws the alleles of variants (sorted by descending position) that
// fit in a read of window bases whose first base is the 0-based reference
// position start, filling d.refs and d.alts. It returns how many site draws
// could not give every record its AF.
func (d *siteDraws) draw(r *rand.Rand, start, window int64, variants []VariantRecord) int {
	d.sites, d.refs, d.alts = d.sites[:0], d.refs[:0], d.alts[:0]
	unmet := 0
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
		d.opts = d.opts[:0]
		sum, short, open := 0.0, false, false
		for k := range site {
			v := &site[k]
			end := off + int64(len(v.Ref))
			if len(v.Ref) == 0 || len(v.Alt) == 0 || end > window {
				continue
			}
			noAlt, blocked := 1.0, false
			for s := len(d.sites) - 1; s >= 0 && d.sites[s].off < end; s-- {
				noAlt *= 1 - d.sites[s].pAlt
				blocked = blocked || d.sites[s].alt
			}
			c := min(v.Freq, 1)
			switch {
			case !(c > 0): // also NaN
				c = 0
			case c > noAlt*(1+afTolerance):
				short, c = true, 1
			default:
				c = min(1, c/noAlt)
			}
			d.opts = append(d.opts, siteOption{v: v, c: c, blocked: blocked})
			sum += c
			open = open || !blocked
		}
		if len(d.opts) == 0 {
			continue
		}
		if sum > 1+afTolerance {
			short = true
		}
		if short {
			unmet++
		}
		chosen := -1
		if open {
			avail := 0.0
			for _, o := range d.opts {
				if !o.blocked {
					avail += o.c
				}
			}
			u := r.Float64()
			if avail > 1 {
				u *= avail
			}
			cum := 0.0
			for k, o := range d.opts {
				if o.blocked {
					continue
				}
				if cum += o.c; u < cum {
					chosen = k
					break
				}
			}
		}
		d.sites = append(d.sites, drawnSite{off: off, pAlt: min(1, sum), alt: chosen >= 0})
		for k, o := range d.opts {
			switch {
			case k == chosen:
				d.alts = append(d.alts, placedAllele{v: o.v, off: off})
			case chosen < 0 && !o.blocked:
				d.refs = append(d.refs, placedAllele{v: o.v, off: off})
			}
		}
	}
	return unmet
}
