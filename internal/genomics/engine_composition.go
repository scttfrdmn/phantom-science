package genomics

// Sample composition (#48).
//
// A reference FASTA holds one copy of each contig, and sampling each by its
// length gives a sample with chrX and chrY at the autosomes' depth and no
// mitochondrial DNA but what the reference's chrM, at one copy, gives:
// against six NovaSeq 6000 runs (scripts/acceptance/illumina_sources.sh),
// whose chrX has 0.48–0.50 of the autosomes' depth in the four with a Y and
// whose reads are 0.02–0.35 % mitochondrial, it is no possible sample.
//
// With the whole reference sampled (no region) and a chrX in it, the
// engine weights each contig by the sample's copies of it
// (reference.Sampler.WithCopies), against two of each autosome and of the
// other contigs: a female sample (sample.sex, the default) has two of chrX
// and none of chrY, a male one one of each; the mitochondrial genome has
// sample.mito_copies copies (DefaultMitoCopies), from the reference's chrM
// (or MT), or from the built-in revised Cambridge Reference Sequence
// (reference.RCRS) added as chrM (MT for a reference without "chr"
// names). Sex "none" samples by length as before, byte for byte. A region
// is one contig, so composition does not change it, but a female sample
// has no chrY to sample.
//
// With a VCF sample (variants_sample), the sex is the sample's when its
// genotypes outside the pseudoautosomal regions show it (vcfSexEvidence),
// and a male sample's genotypes there are hemizygous: haplotype 1's allele
// on both haplotypes (hemizygous), so that every read of the single X or
// Y carries it.
//
// The resolved sex and copy number are written into the configuration, so
// the manifest records them; a manifest without them is of a release
// before 0.19.0 and is regenerated with sex none (internal/cli).

import (
	"fmt"
	"strings"

	"github.com/scttfrdmn/phantom-science/internal/genomics/reference"
	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// DefaultMitoCopies is the mitochondrial DNA copies per cell of a sample
// that sets none: the share of mitochondrial reads in the three runs of the
// default profile (novaseq6000-pooled; DRR276626 0.30 %, DRR394916 0.12 %,
// ERR15600747 0.10 %, mean 0.169 %; results/sources) over GRCh38's male
// nuclear genome at their sex (scripts/acceptance/illumina_composition.sh,
// fit_composition.py fit). The never-fitted runs have 0.02–0.35 %, about
// 60 to 1,200 copies: the copy number differs between tissues and people.
const DefaultMitoCopies = 581

// Contig classes for sample composition.
const (
	contigOther = iota
	contigX
	contigY
	contigM
)

// contigClass classifies a contig name: chrX or X, chrY or Y (and their
// unlocalised pieces, chrY_..._random), chrM, MT or M, or another contig.
func contigClass(name string) int {
	base := strings.TrimPrefix(name, "chr")
	if i := strings.IndexByte(base, '_'); i >= 0 {
		base = base[:i]
	}
	switch base {
	case "X":
		return contigX
	case "Y":
		return contigY
	case "M", "MT":
		return contigM
	}
	return contigOther
}

// par is a pseudoautosomal region, 1-based inclusive.
type par struct{ start, end int64 }

// parsOf are the pseudoautosomal regions of chrX and chrY of the builds
// known by the length of their chrX: GRCh38 and GRCh37 (Genome Reference
// Consortium) and T2T-CHM13v2.0 (its chrX and HG002's chrY).
var parsOf = map[int64]struct{ x, y [2]par }{
	156040895: {x: [2]par{{10001, 2781479}, {155701383, 156030895}}, y: [2]par{{10001, 2781479}, {56887903, 57217415}}},
	155270560: {x: [2]par{{60001, 2699520}, {154931044, 155260560}}, y: [2]par{{10001, 2649520}, {59034050, 59363566}}},
	154259566: {x: [2]par{{1, 2394410}, {153925835, 154259566}}, y: [2]par{{1, 2458320}, {62122810, 62460029}}},
}

// outsidePARs reports whether 1-based position pos of a chrX or chrY is
// outside its pseudoautosomal regions: by the build of a chrX of xLength,
// or, for an unknown build (xLength 0 or another), outside the PARs of
// every known build (chrX 2,781,480 to 153,925,834; chrY 2,781,480 to
// 56,887,902).
func outsidePARs(class int, pos, xLength int64) bool {
	if p, ok := parsOf[xLength]; ok {
		r := p.x
		if class == contigY {
			r = p.y
		}
		return pos > r[0].end && pos < r[1].start
	}
	if class == contigY {
		return pos > 2781479 && pos < 56887903
	}
	return pos > 2781479 && pos < 153925835
}

// SexChromosome returns "X" or "Y" when 1-based position pos of chrom is
// on chrX or chrY outside the pseudoautosomal regions of every known
// build, where a male has one copy; "" otherwise.
func SexChromosome(chrom string, pos int64) string {
	switch class := contigClass(chrom); {
	case class == contigX && outsidePARs(class, pos, 0):
		return "X"
	case class == contigY && outsidePARs(class, pos, 0):
		return "Y"
	}
	return ""
}

// vcfSexEvidence counts a VCF sample's genotypes outside the PARs of every
// known build: haploid calls on chrX or chrY, diploid calls on chrX, and of
// those the ones that carry an ALT and the heterozygous ones.
type vcfSexEvidence struct {
	haploid, diploidX, altX, hetX int
}

// add counts the genotype g (haploid when it has no "/" or "|"; h1 and h2
// its allele indices, -1 for missing) of a record at chrom:pos.
func (s *vcfSexEvidence) add(chrom string, pos int64, g string, h1, h2 int) {
	class := contigClass(chrom)
	if class != contigX && class != contigY || !outsidePARs(class, pos, 0) || h1 < 0 && h2 < 0 {
		return
	}
	switch {
	case !strings.ContainsAny(g, "/|"):
		s.haploid++
	case class == contigX:
		s.diploidX++
		if h1 > 0 || h2 > 0 {
			s.altX++
		}
		if h1 >= 0 && h2 >= 0 && h1 != h2 {
			s.hetX++
		}
	}
}

// sex returns the sex the genotypes show: male when most calls outside the
// PARs are haploid (a VCF that calls a male's X and Y haploid, as the 1000
// Genomes Project's do), female when 10 or more, and at least a fifth, of
// the ALT genotypes on chrX outside the PARs are heterozygous (a male's
// are not but for errors, a female's about as often as on the autosomes),
// "" when they show neither. Both is an error.
func (s vcfSexEvidence) sex() (string, error) {
	male := s.haploid > 0 && s.haploid > s.diploidX
	female := s.hetX >= 10 && 5*s.hetX >= s.altX
	switch {
	case male && female:
		return "", fmt.Errorf("its genotypes outside the pseudoautosomal regions are both a male's (%d haploid) and a female's (%d of %d ALT genotypes on chrX heterozygous)", s.haploid, s.hetX, s.altX)
	case male:
		return types.SexMale, nil
	case female:
		return types.SexFemale, nil
	}
	return "", nil
}

// describe says what the genotypes are, for messages.
func (s vcfSexEvidence) describe() string {
	return fmt.Sprintf("%d haploid calls on chrX and chrY outside the pseudoautosomal regions; %d of %d ALT genotypes on chrX there heterozygous", s.haploid, s.hetX, s.altX)
}

// sampleSex returns the sample's sex: sample.sex, checked against a VCF
// sample's genotypes; or theirs; or DefaultSex.
func (e *Engine) sampleSex() (string, error) {
	c := e.config
	shown, err := e.vcfSex.sex()
	if err != nil {
		return "", fmt.Errorf("variants_sample %s: %w; set sample.sex (--sex) to say which", c.VariantsSample, err)
	}
	switch {
	case c.Sample.Sex == "" && shown != "":
		fmt.Fprintf(e.logw, "   [info] Sample %s is %s by its genotypes (%s)\n", c.VariantsSample, shown, e.vcfSex.describe())
		return shown, nil
	case c.Sample.Sex == "":
		return types.DefaultSex, nil
	case shown != "" && c.Sample.Sex != types.SexNone && shown != c.Sample.Sex:
		return "", fmt.Errorf("sample.sex %s, but variants_sample %s is %s by its genotypes (%s)", c.Sample.Sex, c.VariantsSample, shown, e.vcfSex.describe())
	}
	return c.Sample.Sex, nil
}

// applyComposition resolves the sample's composition and, for a whole
// reference with a chrX, weights the sampler by it (see the file comment).
// It runs after the VCF is read and before its variants are checked
// against the reference, so that variants on an added chrM are checked
// too. Errors are reported when generation starts.
func (e *Engine) applyComposition() {
	c := e.config
	if e.ref == nil || e.refErr != nil {
		return
	}
	if err := c.Sample.Validate(); err != nil {
		e.refErr = fmt.Errorf("sample: %w", err)
		return
	}
	sex, err := e.sampleSex()
	if err != nil {
		e.refErr = err
		return
	}
	e.config.Sample.Sex = sex
	if sex == types.SexNone {
		return
	}
	var xLength int64
	mito, chr := "", false
	for _, ct := range e.ref.Contigs() {
		switch contigClass(ct.Name) {
		case contigX:
			if ct.Name == "chrX" || ct.Name == "X" {
				xLength = ct.Length
			}
		case contigM:
			mito = ct.Name
		}
		chr = chr || strings.HasPrefix(ct.Name, "chr")
	}
	if sex == types.SexMale {
		e.hemizygous(xLength)
	}
	if c.ReferenceRegion != "" {
		for _, ct := range e.ref.Contigs() {
			if _, hi, ok := e.loadedRange(ct); ok && hi > 0 && contigClass(ct.Name) == contigY && sex == types.SexFemale {
				e.refErr = fmt.Errorf("reference_region %s is on %s, which a female sample does not have: set sample.sex (--sex) male, or none for the reference's sequence as it is", c.ReferenceRegion, ct.Name)
				return
			}
		}
		return
	}
	if xLength == 0 {
		if c.Sample.Sex != "" || c.Sample.MitoCopies != nil {
			fmt.Fprintf(e.logw, "   [warn] %s has no chrX: the sample composition (sample.sex, mito_copies) is not applied, every contig is sampled by its length\n", c.ReferencePath)
		}
		return
	}
	copies := DefaultMitoCopies
	if c.Sample.MitoCopies != nil {
		copies = *c.Sample.MitoCopies
	}
	e.config.Sample.MitoCopies = &copies
	var extra []reference.Extra
	source := "the reference's " + mito
	if mito == "" && copies > 0 {
		mito = "MT"
		if chr {
			mito = "chrM"
		}
		extra = append(extra, reference.Extra{Name: mito, Seq: reference.RCRS()})
		source = "the built-in rCRS (NC_012920.1) as " + mito
	}
	x, y := int64(2), int64(0)
	if sex == types.SexMale {
		x, y = 1, 1
	}
	s, err := e.ref.WithCopies(func(name string) int64 {
		switch contigClass(name) {
		case contigX:
			return x
		case contigY:
			return y
		case contigM:
			return int64(copies)
		}
		return 2
	}, extra...)
	if err != nil {
		e.refErr = fmt.Errorf("sample composition: %w", err)
		return
	}
	e.ref, e.fragments = s, s.Fragment
	if e.refMaxRead > 0 {
		e.refMaxRead = s.LongestFragment()
	}
	if copies == 0 {
		source = "none"
	}
	fmt.Fprintf(e.logw, "   [info] Sample: %s (chrX %d copies, chrY %d, the other contigs 2); mtDNA %d copies per cell, from %s\n", sex, x, y, copies, source)
}

// hemizygous makes a male sample's genotypes on chrX and chrY outside the
// pseudoautosomal regions (of the build of a chrX of xLength) haplotype
// 1's: an ALT haplotype 1 carries is carried by both, one only haplotype 2
// carries is dropped.
func (e *Engine) hemizygous(xLength int64) {
	if e.config.VariantsSample == "" {
		return
	}
	kept, changed := e.variants[:0], 0
	for _, v := range e.variants {
		class := contigClass(v.Chromosome)
		if (class == contigX || class == contigY) && v.Position > 0 && outsidePARs(class, v.Position, xLength) && v.Haps != 3 {
			changed++
			if v.Haps&1 == 0 {
				continue
			}
			v.Haps = 3
		}
		kept = append(kept, v)
	}
	e.variants = kept
	if changed > 0 {
		fmt.Fprintf(e.logw, "   [info] %d heterozygous genotypes of male sample %s on chrX and chrY outside the pseudoautosomal regions are planted as haplotype 1's, on the one X or Y\n", changed, e.config.VariantsSample)
	}
}
