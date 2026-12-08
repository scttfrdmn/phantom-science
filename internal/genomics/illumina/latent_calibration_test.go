//go:build !release

package illumina

import (
	"math"
	"math/rand/v2"
	"slices"
	"testing"
)

// The latent profiles (#39, #43) against the measurements of the reads
// they were fitted to (scripts/acceptance/illumina_calibrate.sh with
// MODEL=latent): the values' shares per cycle (cycle_quals.tsv), the
// calls below the top value per read (latent_reads.tsv), the repeat rates
// (transitions.tsv), the mean quality and ≥ Q30 share (fastq_summary.tsv)
// and the structure the fit matched (latent_fit.tsv: the correlations of
// the values' normal scores along a read and between the mates). The
// reads' bases are drawn as the run's: the two mates' GC bins from the
// run's pairs (latent_reads.tsv; the GC shift couples the mates through
// their fragment's GC, by 0.04 to 0.07 of the mates' mean correlation in
// HiSeq 2000 runs), then a third-order Markov chain over the run's 4-base
// context frequencies, tilted toward each mate's GC. The binned profiles' tests
// (forProfiles) do not apply: the latent model has no read classes.

// forLatentProfiles runs f for every latent profile as a subtest named
// after it, with resultsDir and cur set to it.
func forLatentProfiles(t *testing.T, f func(t *testing.T, p *Profile, lr *latentRun)) {
	t.Helper()
	ps := latentProfiles()
	if len(ps) == 0 {
		t.Fatal("no latent profiles")
	}
	defer func() { resultsDir, cur = resultsRoot, &profileDRR276626 }()
	for _, p := range ps {
		t.Run(p.Name, func(t *testing.T) {
			resultsDir, cur = profileResults(p), p
			f(t, p, loadLatentRun(t))
		})
	}
}

// latentRun holds the measured reads' tables of latent_reads.tsv and the
// statistics of latent_fit.tsv, per mate.
type latentRun struct {
	freq [2]*[256]float64
	// gcPair counts the pairs by their mates' GC bins b1, b2 at index
	// (b1+1)(LatentGCBins+1) + b2+1 (bin -1: no A, C, G or T)
	gcPair []float64
	low    [2][]float64 // CDF of the calls below the top value after the head
	fit    [2]map[string]float64
	pair   map[string]float64
}

func loadLatentRun(t *testing.T) *latentRun {
	t.Helper()
	lr := &latentRun{pair: map[string]float64{}}
	var low [2][]float64
	for i := range 2 {
		lr.freq[i] = new([256]float64)
		lr.fit[i] = map[string]float64{}
	}
	lr.gcPair = make([]float64, (LatentGCBins+1)*(LatentGCBins+1))
	for _, r := range readTSV(t, "latent_reads.tsv") {
		k, v := int(num(t, r["index"])), num(t, r["count"])
		if r["mate"] == "pair" {
			if r["kind"] == "gc_pair" {
				lr.gcPair[k] = v
			}
			continue
		}
		i := int(num(t, r["mate"])) - 1
		switch r["kind"] {
		case "context4":
			lr.freq[i][k] = v
		case "low_calls":
			for len(low[i]) <= k {
				low[i] = append(low[i], 0)
			}
			low[i][k] = v
		}
	}
	for i := range 2 {
		total, acc := 0.0, 0.0
		for _, v := range low[i] {
			total += v
		}
		for _, v := range low[i] {
			acc += v
			lr.low[i] = append(lr.low[i], acc/total)
		}
		if total == 0 {
			t.Fatalf("read %d: no low-call counts in latent_reads.tsv", i+1)
		}
	}
	if slices.Max(lr.gcPair) == 0 {
		t.Fatal("no gc_pair counts in latent_reads.tsv")
	}
	for _, r := range readTSV(t, "latent_fit.tsv") {
		if r["mate"] == "pair" {
			lr.pair[r["statistic"]] = num(t, r["real"])
			continue
		}
		lr.fit[int(num(t, r["mate"]))-1][r["statistic"]] = num(t, r["real"])
	}
	return lr
}

// gcBins draws the GC bins of a pair's mates from the run's pairs.
func (lr *latentRun) gcBins(r *rand.Rand) [2]int {
	k := pickIndex(r, lr.gcPair)
	return [2]int{k/(LatentGCBins+1) - 1, k%(LatentGCBins+1) - 1}
}

// bases returns n bases of mate i (0 or 1) of GC bin b as the run's reads:
// markovBasesOf with G and C steps weighted toward the bin's middle, until
// the read is in the bin (at most 30 tries; bin -1, a read without A, C,
// G or T, is drawn as the middle bin).
func (lr *latentRun) bases(r *rand.Rand, n, i, b int) []byte {
	if b < 0 {
		b = LatentGCBins / 2
	}
	gc := min(max((float64(b)+0.5)/LatentGCBins, 0.01), 0.99)
	const g0 = 0.41
	tilt := gc / (1 - gc) * (1 - g0) / g0
	var seq []byte
	for range 30 {
		seq = markovBasesOf(r, n, tilt, lr.freq[i])
		if latentGCBin(seq) == b {
			break
		}
	}
	return seq
}

// latentReads generates pairs read pairs of profile p's run length with
// bases as the run's, the mates' qualities from one draw of the pair.
func latentReads(p *Profile, lr *latentRun, seed uint64, pairs int) [2][][]byte {
	r, sr := newRand(seed), newRand(seed+1000)
	n := p.Run.ReadLength
	var q [2][][]byte
	for range pairs {
		d := p.Pairs.Draw(r, false)
		b := lr.gcBins(sr)
		for m := range 2 {
			q[m] = append(q[m], p.Params(m+1).QualitiesForDraw(r, lr.bases(sr, n, m, b[m]), d[m]))
		}
	}
	return q
}

// Generated reads of a latent profile have its run's values at every
// cycle: no value the run does not write there (the top value in the
// head), the measured share of each value per cycle (mean |Δ| over cycles
// at most 0.004, every cycle within 0.02: the thresholds are fitted to the
// run's reads, the bases here are the Markov chain's), the measured
// distribution of the calls below the top value per read (CDF within
// 0.05), the measured repeat rate of each value (within 0.08), mean
// quality (within 0.1) and ≥ Q30 share (within 0.005), and read 2 worse
// than read 1. The model's known gaps set the two looser bounds: its
// latent process alone repeats the low values more often than the runs do
// (HiSeq X Q11 0.33 to 0.39 against 0.29 to 0.35, HiSeq 2000 Q5 0.37 to
// 0.40 against 0.32 to 0.33; the copy probabilities, which could only add
// repeats, are 0 there), and its reads' numbers of calls below the top
// value are up to 0.048 off in the CDF (HiSeq X: more reads with none;
// HiSeq 2000: around 35 of read 1's 88 cycles after the head).
func TestLatentCalibration_QualitiesMatchRun(t *testing.T) {
	forLatentProfiles(t, func(t *testing.T, pr *Profile, lr *latentRun) {
		bins := pr.Bins()
		nb := len(bins)
		real := loadRealLatent(t, bins)
		const pairs = 40000
		q := latentReads(pr, lr, 39, pairs)
		var genMean [2]float64
		for i := range 2 {
			rm := real[i]
			n := len(rm.perCycle)
			if n != pr.Run.ReadLength {
				t.Fatalf("read %d: %d measured cycles, want %d", i+1, n, pr.Run.ReadLength)
			}
			h := 0
			for h < n && rm.perCycle[h][nb-1] == 0 {
				h++
			}
			p := pr.Params(i + 1)
			if p.HeadCycles() != h {
				t.Errorf("read %d: a head of %d cycles, measured %d", i+1, p.HeadCycles(), h)
			}
			cnt := make([][]float64, n)
			for c := range cnt {
				cnt[c] = make([]float64, nb)
			}
			from, same := make([]float64, nb), make([]float64, nb)
			lowCounts := make([]float64, n+1)
			sum, q30 := 0.0, 0.0
			for _, read := range q[i] {
				low := 0
				for c, v := range read {
					b := binIn(bins, v)
					if b < 0 {
						t.Fatalf("read %d cycle %d: Q%d is not one of the run's values %v", i+1, c+1, v, bins)
					}
					cnt[c][b]++
					sum += float64(v)
					if v >= 30 {
						q30++
					}
					if c >= h && b != nb-1 {
						low++
					}
					if c > 0 {
						a := binIn(bins, read[c-1])
						from[a]++
						if a == b {
							same[a]++
						}
					}
				}
				lowCounts[low]++
			}
			for c := range n {
				for b := range nb {
					if rm.perCycle[c][b] == 0 && cnt[c][b] > 0 {
						t.Errorf("read %d cycle %d: %v generated Q%d, which the run never writes there", i+1, c+1, cnt[c][b], bins[b])
					}
				}
			}
			for b := range nb {
				s, worst, at := 0.0, 0.0, 0
				for c := range n {
					d := math.Abs(cnt[c][b]/pairs - rm.perCycle[c][b])
					s += d
					if d > worst {
						worst, at = d, c+1
					}
				}
				mean := s / float64(n)
				t.Logf("read %d Q%d: mean |Δ| %.5f, max %.5f at cycle %d", i+1, bins[b], mean, worst, at)
				if mean > 0.004 || worst > 0.02 {
					t.Errorf("read %d Q%d per-cycle shares: mean |Δ| %.5f, max %.5f at cycle %d", i+1, bins[b], mean, worst, at)
				}
			}
			acc, worst, at := 0.0, 0.0, 0
			for k := range min(len(lowCounts), len(lr.low[i])) {
				acc += lowCounts[k] / pairs
				if d := math.Abs(acc - lr.low[i][k]); d > worst {
					worst, at = d, k
				}
			}
			t.Logf("read %d: calls below Q%d per read, max |ΔCDF| %.4f at %d", i+1, bins[nb-1], worst, at)
			if worst > 0.05 {
				t.Errorf("read %d: per-read low-call CDF differs by %.4f at %d calls", i+1, worst, at)
			}
			for b := 1; b < nb; b++ {
				if from[b] < 1000 {
					continue
				}
				got := same[b] / from[b]
				t.Logf("read %d: P(Q%d|Q%d) %.4f, measured %.4f", i+1, bins[b], bins[b], got, rm.same[b])
				if math.Abs(got-rm.same[b]) > 0.08 {
					t.Errorf("read %d: P(Q%d|Q%d) = %.4f, measured %.4f", i+1, bins[b], bins[b], got, rm.same[b])
				}
			}
			bases := float64(pairs * n)
			genMean[i] = sum / bases
			q30 /= bases
			t.Logf("read %d: mean Q %.3f (measured %.3f), >=Q30 %.4f (measured %.4f)", i+1, genMean[i], rm.meanQ, q30, rm.q30)
			if math.Abs(genMean[i]-rm.meanQ) > 0.1 || math.Abs(q30-rm.q30) > 0.005 {
				t.Errorf("read %d: mean Q %.3f, >=Q30 %.4f; measured %.3f, %.4f", i+1, genMean[i], q30, rm.meanQ, rm.q30)
			}
		}
		if !(real[0].meanQ > real[1].meanQ) || !(genMean[0] > genMean[1]) {
			t.Errorf("mean Q: measured R1 %.3f R2 %.3f, model R1 %.3f R2 %.3f; want R1 > R2 in both",
				real[0].meanQ, real[1].meanQ, genMean[0], genMean[1])
		}
	})
}

// loadRealLatent is loadReal without the per-read composition, which a
// latent run's results do not keep (latent_reads.tsv has its low calls).
func loadRealLatent(t *testing.T, bins []byte) [2]realMate {
	t.Helper()
	return loadRealWith(t, bins, false)
}

// The generated reads have the structure the fit matched in the run's
// reads (latent_fit.tsv, the run's column): on the values' normal scores
// (each value at a cycle replaced by the standard normal quantile of the
// middle of its share there), past the first 5 cycles, the correlations of
// cycles 1, 2, 5, 10 and 40 apart and of the residual after each read's
// mean and slope 1 cycle apart (within 0.06: an AR(1) and a level do not
// take the runs' shape of lags exactly, hiseq2000-err194159's fit has lag
// 10 0.024 low and lag 40 0.023 high, and bases from the Markov chain
// rather than the run's take its lags 0.01 to 0.03 lower still, the most
// of any profile, under its steepest GC shift: -1.7 for GC-rich reads;
// the others' within 0.008 of the fit's), the SD of the reads' mean
// scores and slopes (within 6 %), and the correlations of the mates' mean
// scores and slopes (within 0.04). A pair coupling in the wrong order, a
// threshold off by a value or a GC or context shift of the wrong bases
// moves them. The pairs with a failed mate (a tail of latentTailLen or more
// no-calls) are left out, as the fit leaves them out of its statistics.
func TestLatentCalibration_StructureMatchesFit(t *testing.T) {
	forLatentProfiles(t, func(t *testing.T, pr *Profile, lr *latentRun) {
		const pairs = 30000
		q := withoutFailed(latentReads(pr, lr, 43, pairs), pr.Bins()[0])
		var st [2]latentStats
		for i := range 2 {
			st[i] = latentStatsOf(normalScores(q[i], pr.Bins()))
			for _, c := range []struct {
				name string
				got  float64
				rel  bool
			}{
				{"lag1", st[i].lag[1], false}, {"lag2", st[i].lag[2], false}, {"lag5", st[i].lag[5], false},
				{"lag10", st[i].lag[10], false}, {"lag40", st[i].lag[40], false},
				{"residual_lag1", st[i].rlag1, false},
				{"read_mean_sd", st[i].msd, true}, {"read_slope_sd", st[i].ssd, true},
			} {
				want, ok := lr.fit[i][c.name]
				if !ok {
					t.Fatalf("read %d: no %s in latent_fit.tsv", i+1, c.name)
				}
				d, tol := c.got-want, 0.06
				if c.rel {
					d, tol = c.got/want-1, 0.06
				}
				t.Logf("read %d %s: %.4f, run %.4f", i+1, c.name, c.got, want)
				if math.Abs(d) > tol {
					t.Errorf("read %d %s: %.4f, run %.4f", i+1, c.name, c.got, want)
				}
			}
		}
		for _, c := range []struct {
			name string
			got  float64
		}{
			{"mate_mean_corr", corr(st[0].m, st[1].m)}, {"mate_slope_corr", corr(st[0].s, st[1].s)},
		} {
			want := lr.pair[c.name]
			t.Logf("%s: %.4f, run %.4f", c.name, c.got, want)
			if math.Abs(c.got-want) > 0.04 {
				t.Errorf("%s: %.4f, run %.4f", c.name, c.got, want)
			}
		}
	})
}

// latentTailLen is fit_latent.py's TAIL_LEN: a failed read ends in this
// many no-calls or more.
const latentTailLen = 5

// withoutFailed returns the pairs of q without a failed mate (whose last
// latentTailLen cycles are all the no-call value nc).
func withoutFailed(q [2][][]byte, nc byte) [2][][]byte {
	failed := func(read []byte) bool {
		n := len(read)
		for c := max(n-latentTailLen, 0); c < n; c++ {
			if read[c] != nc {
				return false
			}
		}
		return n >= latentTailLen
	}
	var out [2][][]byte
	for i := range q[0] {
		if !failed(q[0][i]) && !failed(q[1][i]) {
			out[0], out[1] = append(out[0], q[0][i]), append(out[1], q[1][i])
		}
	}
	return out
}

// normalScores returns the normal scores of reads (all of one length) over
// bins: each value at a cycle replaced by Φ⁻¹ of the middle of its share
// among the reads there.
func normalScores(reads [][]byte, bins []byte) [][]float64 {
	n, nb := len(reads[0]), len(bins)
	score := make([][]float64, n)
	for c := range n {
		cnt := make([]float64, nb)
		for _, q := range reads {
			cnt[binIn(bins, q[c])]++
		}
		score[c] = make([]float64, nb)
		acc := 0.0
		for b, k := range cnt {
			f := k / float64(len(reads))
			score[c][b] = normalQuantile(min(max(acc+f/2, 1e-9), 1-1e-9))
			acc += f
		}
	}
	z := make([][]float64, len(reads))
	for i, q := range reads {
		z[i] = make([]float64, n)
		for c, v := range q {
			z[i][c] = score[c][binIn(bins, v)]
		}
	}
	return z
}

// latentStats are fit_latent.py's read_stats of normal scores past the
// first latentHead cycles.
type latentStats struct {
	lag      map[int]float64
	rlag1    float64
	msd, ssd float64
	m, s     []float64 // the reads' mean scores and slopes (per 100 cycles)
}

const latentHead = 5

func latentStatsOf(z [][]float64) latentStats {
	nr, nc := len(z), len(z[0])-latentHead
	at := func(i, c int) float64 { return z[i][latentHead+c] }
	// per-cycle centred columns and their SDs
	colCorr := func(v func(i, c int) float64, k int) float64 {
		mean, sd := make([]float64, nc), make([]float64, nc)
		for c := range nc {
			for i := range nr {
				mean[c] += v(i, c)
			}
			mean[c] /= float64(nr)
			for i := range nr {
				d := v(i, c) - mean[c]
				sd[c] += d * d
			}
			sd[c] = math.Sqrt(sd[c] / float64(nr))
		}
		s := 0.0
		for c := 0; c+k < nc; c++ {
			cov := 0.0
			for i := range nr {
				cov += (v(i, c) - mean[c]) * (v(i, c+k) - mean[c+k])
			}
			s += cov / float64(nr) / (sd[c]*sd[c+k] + 1e-12)
		}
		return s / float64(nc-k)
	}
	st := latentStats{lag: map[int]float64{}, m: make([]float64, nr), s: make([]float64, nr)}
	for _, k := range []int{1, 2, 5, 10, 40} {
		st.lag[k] = colCorr(at, k)
	}
	xx := 0.0
	x := func(c int) float64 { return float64(c) - float64(nc-1)/2 }
	for c := range nc {
		xx += x(c) * x(c)
	}
	for i := range nr {
		for c := range nc {
			st.m[i] += at(i, c) / float64(nc)
			st.s[i] += at(i, c) * x(c)
		}
		st.s[i] = st.s[i] / xx * 100
	}
	res := func(i, c int) float64 { return at(i, c) - st.m[i] - st.s[i]/100*x(c) }
	st.rlag1 = colCorr(res, 1)
	st.msd, st.ssd = sd(st.m), sd(st.s)
	return st
}

// sd returns the population SD of v.
func sd(v []float64) float64 {
	m := 0.0
	for _, x := range v {
		m += x / float64(len(v))
	}
	s := 0.0
	for _, x := range v {
		s += (x - m) * (x - m)
	}
	return math.Sqrt(s / float64(len(v)))
}
