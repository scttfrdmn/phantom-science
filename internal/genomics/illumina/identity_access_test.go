//go:build !release

package illumina

// Accessors of identity_test.go's canonical parameter order: lower bin b is
// Bins[1+b] (on the four-valued model the pins were taken on, bin 0 was
// Q11, "Low", and bin 1 Q25, "Mid").

func (p QualityParams) binValues() []byte { return p.Bins }

func (p QualityParams) lowerBins() int { return p.lower() }

func (p QualityParams) frac(b int) []float64 { return p.Frac[b] }

func (p QualityParams) final(b int) float64 { return p.Final[b] }

func (p QualityParams) stick(b int) float64 { return p.Stick[b] }

func (k ReadClass) mult(b int) float64 { return k.Mult[b] }

func (f *ContextFactors) factors(b int) *[256]float64 { return &f.F[b] }

func (f *ContextFactors) extended(e, b int) float64 { return f.at(e)[b] }

func (e ErrorParams) bins() []byte { return e.Bins }

func (e ErrorParams) topRate() float64 { return e.Top }

func (e ErrorParams) curve(b int) (early, late, tau float64) {
	c := e.Lower[b]
	return c.Early, c.Late, c.Tau
}

// statLower returns the measured fraction of lower bin b of each mate.
func (s RunStats) statLower(b int) [2]float64 { return s.FracLower[b] }

// indelModel prepares p's indel model.
func indelModel(p *Profile) *IndelModel { return NewIndelModel(p.Indels, p.Bins()) }
