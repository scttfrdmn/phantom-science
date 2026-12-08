//go:build !release

package genomics

import (
	"crypto/sha256"
	"encoding/hex"
	"strings"
	"testing"

	"github.com/scttfrdmn/phantom-science/pkg/types"
)

// The engine's output with each HiSeq profile (#39, #43) is pinned, paired
// and single-end, at its runs' read length (2×151 HiSeq X Ten, 2×101 HiSeq
// 2000) with the default errors. The latent model draws normal deviates,
// thresholds and the top cap through internal/detmath, so the pins hold on
// amd64 and arm64 alike (CI runs both): a math function whose last bits
// differ between CPUs, or a fused multiply-add, shows here as a different
// hash on one of them. Taken on the commit that added them.
func TestIllumina_LatentProfileOutputPinned(t *testing.T) {
	want := map[string][2]string{
		"hiseqx-pooled": {"bb7d9ed4b6b73e066e5d96374d7a9a34ebc3bceb6c43e3cc058c33d9e6eddfca",
			"c7fb6445760523dbd2bbd7416ab6ee62a42b0e9ca31f0ec7d3c003b7ab9e9303"},
		"hiseqx-err1289419": {"df2bf0eeec960dc8f1a63a6629eb94e93031a6a4cfbdb2b15e9b4048f292c0e0",
			"b462d33079919df6f4f9014804eee0e7fff2928c0921d5aa94b51968fcdebc40"},
		"hiseqx-err1407995": {"80507a6d40cec5490a557d7c21dbde4711faeebed65cbe952ec4e64e7dd8c5c2",
			"1e39f1ac36809676ddb777d9f7fe7aeaff8264669b211e7270a7e925f53309f9"},
		"hiseqx-err1344066": {"463260ead60461e40a525f4b270c713621b8f1c99ca8b68c611f405e3b584335",
			"08b9ad0e364d4c55841ea0a10a0b0aa2a2c18a28cd2bdc057fbf5d378c4d6218"},
		"hiseq2000-pooled": {"c06c28be8ff27ba8788f3770bc5fddc1d17c70638596a3d9464272797b10d5c2",
			"08f90e2460e0f9cd76ed422e97752dedc3491e4776cf32dda7e52c8e916e383d"},
		"hiseq2000-err194147": {"2f8d63b767d50694ddb81905e4aedba51632bfe9b52236a0625ad33b08201f31",
			"d1d40b68d7cad96b812f3745633d411076192bc94c0076f6d67b275cb45e5c34"},
		"hiseq2000-err194159": {"8b3940d0e91957b939781ef5875ed753c1a4a7025600f051ed1591e1021400ab",
			"98960682375b85b82eafd733873e1d7ba5817babcc5e1d9c65c086b8b1bb04da"},
		"hiseq2000-err194160": {"8433dddba6ea27a894a80a51ecdf4525a50b5c1f8283c29dd4a6ae272732e248",
			"ed1ddb1088b07ea5f1fa904554b7b91af6db7332e60948a2d077720699e0232e"},
	}
	for name, w := range want {
		for i, paired := range []bool{true, false} {
			c := binnedConfig(t.TempDir())
			c.ReadLength, c.ReadsPerBatch, c.PairedEnd = 151, 400, paired
			if strings.HasPrefix(name, "hiseq2000-") {
				c.ReadLength = 101
			}
			c.Illumina = types.IlluminaSpec{Profile: name}
			sum := sha256.Sum256(streamOutput(t, c, GenerateOpts{}))
			if got := hex.EncodeToString(sum[:]); got != w[i] {
				t.Errorf("%s (paired %v): output %s, want %s", name, paired, got, w[i])
			}
		}
	}
}
