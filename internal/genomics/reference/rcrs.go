package reference

import (
	_ "embed"
	"strings"
)

// rcrsFASTA is the revised Cambridge Reference Sequence of the human
// mitochondrial genome (Andrews et al. 1999, Nat Genet 23:147), NCBI
// RefSeq NC_012920.1, 16,569 bases, as NCBI distributes it (retrieved
// 2026-12-07). It is the chrM of UCSC hg38 and of the GRCh38 analysis
// sets, base for base. Position 3107 is N, a placeholder that keeps the
// Cambridge numbering.
//
//go:embed rcrs.fa
var rcrsFASTA string

// RCRS returns the bases of the revised Cambridge Reference Sequence
// (NC_012920.1), upper-case, a new slice on each call.
func RCRS() []byte {
	_, body, _ := strings.Cut(rcrsFASTA, "\n")
	return []byte(strings.ReplaceAll(body, "\n", ""))
}
