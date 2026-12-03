//go:build !release

package illumina

// Accessors of identity_test.go's canonical parameter order for the
// four-valued model (Q2, Q11, Q25, Q37): bin 0 below the top is Q11 (Low),
// bin 1 Q25 (Mid).

func (p QualityParams) binValues() []byte { return Bins[:] }

func (p QualityParams) lowerBins() int { return 2 }

func (p QualityParams) frac(b int) []float64 { return [][]float64{p.Low, p.Mid}[b] }

func (p QualityParams) final(b int) float64 { return [2]float64{p.FinalLow, p.FinalMid}[b] }

func (p QualityParams) stick(b int) float64 { return [2]float64{p.StickLow, p.StickMid}[b] }

func (k ReadClass) mult(b int) float64 { return [2]float64{k.Low, k.Mid}[b] }

func (f *ContextFactors) factors(b int) *[256]float64 {
	if b == 0 {
		return &f.Low
	}
	return &f.Mid
}

func (f *ContextFactors) extended(e, b int) float64 { return f.ext[e][b] }

func (e ErrorParams) bins() []byte { return Bins[:] }

func (e ErrorParams) topRate() float64 { return e.High }

func (e ErrorParams) curve(b int) (early, late, tau float64) {
	if b == 0 {
		return e.LowEarly, e.LowLate, e.LowTau
	}
	return e.MidEarly, e.MidLate, e.MidTau
}
