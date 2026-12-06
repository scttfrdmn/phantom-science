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
func TestIllumina_NovaSeqProfileOutputPinned(t *testing.T) {
	want := map[string][2]string{
		"novaseq6000-pooled": {"59e95e5b66a4654fb7e5c29123f84e957b1990c49d44c7a6e6f676e0d6891ab5",
			"1671513bb789575a04f978d4fcd37662d1a270be65bdb4f07c777b81e9d2d519"},
		"novaseq6000-drr394916": {"8f98f47cb9e419528dde8e6a01ad077b879cda684d9d856e1185a4f722ef6fbd",
			"dd64c053e3b17a6aa757a4264c893930d2ac88f4ec73fe70af59ac51ac58aa40"},
		"novaseq6000-drr276626": {"609cb80f4b0299dc11673d2a1154d18e201e1e0c3f46cc087bc52a40ab14538b",
			"ee26fd4cef5dc34c49f6f518faa4fd0bfced9fd0980dcc3fc38b90d177b71bc8"},
		"novaseq6000-err15600747": {"8237dd26897c1997bc2547f30b1139bf608fa2c9f9bb7a90803035e6f85a1da7",
			"f9b36348de3a0dbb8d91d03dfda9324e858144c1fce7cb199370e47428f5af26"},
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
