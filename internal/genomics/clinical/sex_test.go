//go:build !release

package clinical

import (
	"strings"
	"testing"
)

// Members' sexes (#48): the proband's (female by default), a trio's
// female mother and male father; a variant on chrY outside the PARs needs
// no female member, one on chrX outside them is hemizygous in a male
// proband and not modelled in a trio; inside the PARs and on the
// autosomes anything goes.
func TestMemberSexes(t *testing.T) {
	trio := &TrioSpec{Generate: true, DeNovo: true}
	for _, tc := range []struct {
		sex, chrom, zyg string
		pos             int64
		trio            *TrioSpec
		want            string // the proband's sex, or an error's text
	}{
		{"", "chr7", "heterozygous", 117559590, nil, "female"},
		{"male", "chr7", "heterozygous", 117559590, trio, "male"},
		{"", "chrY", "homozygous", 10_000_000, nil, "female proband does not have"},
		{"male", "chrY", "homozygous", 10_000_000, nil, "male"},
		{"male", "chrY", "homozygous", 10_000_000, trio, "female mother does not have"},
		{"male", "chrY", "heterozygous", 100_000, trio, "male"}, // PAR1
		{"", "chrX", "heterozygous", 50_000_000, nil, "female"},
		{"male", "chrX", "heterozygous", 50_000_000, nil, "set zygosity homozygous"},
		{"male", "chrX", "homozygous", 50_000_000, nil, "male"},
		{"", "chrX", "heterozygous", 50_000_000, trio, "X-linked inheritance"},
		{"male", "X", "heterozygous", 1_000_000, trio, "male"}, // PAR1
		{"intersex", "chr7", "heterozygous", 1, nil, "want female or male"},
	} {
		s := &ClinicalScenario{Phenotype: PhenotypeSpec{Sex: tc.sex}, Trio: tc.trio}
		v := &PlantedVariantSpec{Chrom: tc.chrom, Pos: tc.pos, Ref: "A", Alt: "C", Zygosity: tc.zyg}
		got, err := memberSexes(s, v)
		switch {
		case tc.want == "female" || tc.want == "male":
			if err != nil || got["proband"] != tc.want || tc.trio != nil && (got["mother"] != "female" || got["father"] != "male") {
				t.Errorf("%+v: %v, %v", tc, got, err)
			}
		case err == nil || !strings.Contains(err.Error(), tc.want):
			t.Errorf("%+v: err %v, want %q", tc, err, tc.want)
		}
	}
}
