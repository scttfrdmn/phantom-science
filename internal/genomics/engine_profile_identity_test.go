//go:build !release

package genomics

import (
	"crypto/sha256"
	"encoding/hex"
	"testing"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// The engine's output with each NovaSeq 6000 profile set explicitly is
// pinned (#39), paired and single-end, 2×151 with the default errors
// (substitutions and indels): the generalisation of the binned model to
// the bin set a run writes must not change it. The pins were taken on
// v0.16.0, before the generalisation; the default profile's output is also
// pinned by crossarch_golden_test.go. Adapter read-through and read-2
// failures (#36, 0.17.0), which named profiles bring to paired reads, are
// off: they are tested in engine_readthrough_test.go; so are the channel
// effects (#36, 0.17.0), tested in engine_channels_test.go, and the
// homopolymer effects (#36), tested in engine_homopolymer_test.go.
// Re-pinned for the read names of #46, which changed nothing else.
func TestIllumina_NovaSeqProfileOutputPinned(t *testing.T) {
	want := map[string][2]string{
		"novaseq6000-pooled": {"597a78b6c45be2c64ed45f1e65dd80fa8cb23830002aede2dc946c48724bc118",
			"417f1081959c97724a87807dab250f13c3a561fad05672b6d19df7ff82435ec3"},
		"novaseq6000-drr394916": {"38d4d06f03979262a8676437f5559cb14739e5e45c76d9903e087a0914c2a273",
			"a59a739c3aef866ed6117b9d09eb4bbfbab6cccc5daa839ae0cd411211805ea1"},
		"novaseq6000-drr276626": {"00c0dd47ebf4e3342f13b90b6cd674ffa39ebe9e8f935e35db27e37f8ad9968e",
			"28007f7ca1b54affe467ea56aee70a04045ca0b22038f1616a040e65d997f164"},
		"novaseq6000-err15600747": {"e9299f2170caadfb3e6cfa999c32e00436eee359f7a4c568f7a2a6411c1ce8bf",
			"a6db74941bd6bfd8c76dc0e610215adf24abcdcf473c14244b7e14526ac9ab0d"},
	}
	for name, w := range want {
		for i, paired := range []bool{true, false} {
			c := binnedConfig(t.TempDir())
			c.ReadLength, c.ReadsPerBatch, c.PairedEnd = 151, 400, paired
			c.Illumina = types.IlluminaSpec{Profile: name,
				ReadThrough: types.IlluminaReadThroughNone, Read2Failures: types.IlluminaReadThroughNone,
				Channels: types.IlluminaChannelsNone, Homopolymer: types.IlluminaHomopolymerNone}
			sum := sha256.Sum256(streamOutput(t, c, GenerateOpts{}))
			if got := hex.EncodeToString(sum[:]); got != w[i] {
				t.Errorf("%s (paired %v): output %s, want %s", name, paired, got, w[i])
			}
		}
	}
}
