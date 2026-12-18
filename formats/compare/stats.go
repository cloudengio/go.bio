// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package compare

import (
	"cmp"
	"math"
	"math/rand/v2"
	"slices"
)

const maxReservoirSamples = 100_000

// MetricSummary summarizes differences between two paired metrics across
// shared (reference, query) pairs. Diff is defined as (B - A).
type MetricSummary struct {
	Count              int64   `json:"count"`
	MeanA              float64 `json:"mean_a"`
	MeanB              float64 `json:"mean_b"`
	MeanDiff           float64 `json:"mean_diff"`
	MAE                float64 `json:"mae"`
	RMSE               float64 `json:"rmse"`
	MinDiff            float64 `json:"min_diff"`
	MaxDiff            float64 `json:"max_diff"`
	MedianAbsDiff      float64 `json:"median_abs_diff"`
	P95AbsDiff         float64 `json:"p95_abs_diff"`
	MaxAbsDiff         float64 `json:"max_abs_diff"`
	PearsonR           float64 `json:"pearson_r"`
	SpearmanRho        float64 `json:"spearman_rho"`
	ExceedingThreshold int64   `json:"exceeding_threshold,omitempty"`
}

// ValueSummary summarizes a single per-pair metric (such as interval Jaccard)
// across shared pairs.
type ValueSummary struct {
	Count  int64   `json:"count"`
	Mean   float64 `json:"mean"`
	Min    float64 `json:"min"`
	Median float64 `json:"median"`
	P05    float64 `json:"p05"`
	P95    float64 `json:"p95"`
	Max    float64 `json:"max"`
}

type samplePair struct {
	a, b float64
}

type metricAccumulator struct {
	n           int64
	hasOrigin   bool
	a0, b0      float64
	sumA, sumB  float64
	sumAA       float64
	sumBB       float64
	sumAB       float64
	sumRawA     float64
	sumRawB     float64
	sumDiff     float64
	sumAbsDiff  float64
	sumSqDiff   float64
	minDiff     float64
	maxDiff     float64
	maxAbsDiff  float64
	exceedCount int64
	threshold   float64

	rng     *rand.Rand
	samples []samplePair
}

func newMetricAccumulator(threshold float64, seed uint64) *metricAccumulator {
	return &metricAccumulator{
		threshold: threshold,
		rng:       rand.New(rand.NewPCG(seed, seed^0x9e3779b97f4a7c15)), // #nosec G404 -- non-cryptographic reservoir sampling
		samples:   make([]samplePair, 0, 256),
	}
}

func (m *metricAccumulator) add(a, b float64) {
	if math.IsNaN(a) || math.IsNaN(b) || math.IsInf(a, 0) || math.IsInf(b, 0) {
		return
	}
	diff := b - a
	absDiff := math.Abs(diff)

	if m.n == 0 {
		m.hasOrigin = true
		m.a0, m.b0 = a, b
		m.minDiff = diff
		m.maxDiff = diff
		m.maxAbsDiff = absDiff
	} else {
		m.minDiff = min(m.minDiff, diff)
		m.maxDiff = max(m.maxDiff, diff)
		m.maxAbsDiff = max(m.maxAbsDiff, absDiff)
	}
	m.n++
	m.sumRawA += a
	m.sumRawB += b
	m.sumDiff += diff
	m.sumAbsDiff += absDiff
	m.sumSqDiff += diff * diff
	if m.threshold > 0 && absDiff > m.threshold {
		m.exceedCount++
	}

	da := a - m.a0
	db := b - m.b0
	m.sumA += da
	m.sumB += db
	m.sumAA += da * da
	m.sumBB += db * db
	m.sumAB += da * db

	if len(m.samples) < maxReservoirSamples {
		m.samples = append(m.samples, samplePair{a: a, b: b})
	} else if j := m.rng.Int64N(m.n); j < maxReservoirSamples {
		m.samples[j] = samplePair{a: a, b: b}
	}
}

func (m *metricAccumulator) merge(o *metricAccumulator) {
	if o == nil || o.n == 0 {
		return
	}
	if m.n == 0 {
		*m = *o
		m.samples = slices.Clone(o.samples)
		return
	}
	m.minDiff = min(m.minDiff, o.minDiff)
	m.maxDiff = max(m.maxDiff, o.maxDiff)
	m.maxAbsDiff = max(m.maxAbsDiff, o.maxAbsDiff)
	m.exceedCount += o.exceedCount
	m.sumRawA += o.sumRawA
	m.sumRawB += o.sumRawB
	m.sumDiff += o.sumDiff
	m.sumAbsDiff += o.sumAbsDiff
	m.sumSqDiff += o.sumSqDiff

	m.mergeCovariance(o)
	m.mergeSamples(o)
}

func (m *metricAccumulator) mergeCovariance(o *metricAccumulator) {
	// Shift o's origin from (o.a0, o.b0) to (m.a0, m.b0).
	no := float64(o.n)
	sa := o.a0 - m.a0
	sb := o.b0 - m.b0
	m.sumA += o.sumA + no*sa
	m.sumB += o.sumB + no*sb
	m.sumAA += o.sumAA + 2*sa*o.sumA + no*sa*sa
	m.sumBB += o.sumBB + 2*sb*o.sumB + no*sb*sb
	m.sumAB += o.sumAB + sa*o.sumB + sb*o.sumA + no*sa*sb
	m.n += o.n
}

func (m *metricAccumulator) mergeSamples(o *metricAccumulator) {
	if len(o.samples) == 0 {
		return
	}
	// m.n has already been incremented by o.n by mergeCovariance.
	prevM := m.n - o.n
	if m.n <= maxReservoirSamples {
		m.samples = append(m.samples, o.samples...)
		return
	}
	// Weighted reservoir downsample across existing and incoming sample sets.
	combined := make([]samplePair, 0, maxReservoirSamples)
	totalSeen := int64(0)
	addSet := func(list []samplePair, weight int64) {
		if len(list) == 0 || weight <= 0 {
			return
		}
		step := float64(weight) / float64(len(list))
		_ = step
		for _, s := range list {
			totalSeen++
			if len(combined) < maxReservoirSamples {
				combined = append(combined, s)
			} else if j := m.rng.Int64N(totalSeen); j < maxReservoirSamples {
				combined[j] = s
			}
		}
	}
	addSet(m.samples, prevM)
	addSet(o.samples, o.n)
	m.samples = combined
}

func (m *metricAccumulator) summary() MetricSummary {
	if m.n == 0 {
		return MetricSummary{}
	}
	fn := float64(m.n)
	s := MetricSummary{
		Count:              m.n,
		MeanA:              m.sumRawA / fn,
		MeanB:              m.sumRawB / fn,
		MeanDiff:           m.sumDiff / fn,
		MAE:                m.sumAbsDiff / fn,
		RMSE:               math.Sqrt(m.sumSqDiff / fn),
		MinDiff:            m.minDiff,
		MaxDiff:            m.maxDiff,
		MaxAbsDiff:         m.maxAbsDiff,
		ExceedingThreshold: m.exceedCount,
		PearsonR:           computePearson(m.sumA, m.sumB, m.sumAA, m.sumBB, m.sumAB, fn),
	}
	if len(m.samples) > 0 {
		absDiffs := make([]float64, len(m.samples))
		for i, sp := range m.samples {
			absDiffs[i] = math.Abs(sp.b - sp.a)
		}
		slices.Sort(absDiffs)
		s.MedianAbsDiff = quantile(absDiffs, 0.50)
		s.P95AbsDiff = quantile(absDiffs, 0.95)
		s.SpearmanRho = computeSpearman(m.samples)
	}
	return s
}

func computePearson(sumA, sumB, sumAA, sumBB, sumAB, fn float64) float64 {
	if fn < 2 {
		return 0
	}
	cov := sumAB - (sumA*sumB)/fn
	varA := sumAA - (sumA*sumA)/fn
	varB := sumBB - (sumB*sumB)/fn
	if varA <= 0 || varB <= 0 {
		return 0
	}
	return clampCorr(cov / math.Sqrt(varA*varB))
}

func computeSpearman(samples []samplePair) float64 {
	n := len(samples)
	if n < 2 {
		return 0
	}
	ra := averageRanks(samples, func(s samplePair) float64 { return s.a })
	rb := averageRanks(samples, func(s samplePair) float64 { return s.b })
	var sumA, sumB, sumAA, sumBB, sumAB float64
	for i := range n {
		sumA += ra[i]
		sumB += rb[i]
		sumAA += ra[i] * ra[i]
		sumBB += rb[i] * rb[i]
		sumAB += ra[i] * rb[i]
	}
	return computePearson(sumA, sumB, sumAA, sumBB, sumAB, float64(n))
}

func averageRanks(samples []samplePair, key func(samplePair) float64) []float64 {
	type idxVal struct {
		idx int
		val float64
	}
	n := len(samples)
	sorted := make([]idxVal, n)
	for i, s := range samples {
		sorted[i] = idxVal{idx: i, val: key(s)}
	}
	slices.SortFunc(sorted, func(x, y idxVal) int {
		return cmp.Compare(x.val, y.val)
	})
	ranks := make([]float64, n)
	i := 0
	for i < n {
		j := i + 1
		for j < n && sorted[j].val == sorted[i].val {
			j++
		}
		avgRank := float64(i+j-1)/2.0 + 1.0
		for k := i; k < j; k++ {
			ranks[sorted[k].idx] = avgRank
		}
		i = j
	}
	return ranks
}

func clampCorr(r float64) float64 {
	if r > 1 {
		return 1
	}
	if r < -1 {
		return -1
	}
	return r
}

func quantile(sorted []float64, q float64) float64 {
	if len(sorted) == 0 {
		return 0
	}
	if len(sorted) == 1 {
		return sorted[0]
	}
	pos := q * float64(len(sorted)-1)
	lo := int(pos)
	hi := min(lo+1, len(sorted)-1)
	frac := pos - float64(lo)
	return sorted[lo]*(1-frac) + sorted[hi]*frac
}

type valueAccumulator struct {
	n       int64
	sum     float64
	minVal  float64
	maxVal  float64
	rng     *rand.Rand
	samples []float64
}

func newValueAccumulator(seed uint64) *valueAccumulator {
	return &valueAccumulator{
		rng:     rand.New(rand.NewPCG(seed, seed^0x517cc1b727220a95)), // #nosec G404 -- non-cryptographic reservoir sampling
		samples: make([]float64, 0, 256),
	}
}

func (v *valueAccumulator) add(x float64) {
	if v.n == 0 {
		v.minVal, v.maxVal = x, x
	} else {
		v.minVal = min(v.minVal, x)
		v.maxVal = max(v.maxVal, x)
	}
	v.n++
	v.sum += x
	if len(v.samples) < maxReservoirSamples {
		v.samples = append(v.samples, x)
	} else if j := v.rng.Int64N(v.n); j < maxReservoirSamples {
		v.samples[j] = x
	}
}

func (v *valueAccumulator) merge(o *valueAccumulator) {
	if o == nil || o.n == 0 {
		return
	}
	if v.n == 0 {
		*v = *o
		v.samples = slices.Clone(o.samples)
		return
	}
	v.minVal = min(v.minVal, o.minVal)
	v.maxVal = max(v.maxVal, o.maxVal)
	v.sum += o.sum
	v.n += o.n
	if v.n <= maxReservoirSamples {
		v.samples = append(v.samples, o.samples...)
		return
	}
	combined := make([]float64, 0, maxReservoirSamples)
	var seen int64
	addSlice := func(xs []float64) {
		for _, x := range xs {
			seen++
			if len(combined) < maxReservoirSamples {
				combined = append(combined, x)
			} else if j := v.rng.Int64N(seen); j < maxReservoirSamples {
				combined[j] = x
			}
		}
	}
	addSlice(v.samples)
	addSlice(o.samples)
	v.samples = combined
}

func (v *valueAccumulator) summary() ValueSummary {
	if v.n == 0 {
		return ValueSummary{}
	}
	s := ValueSummary{
		Count: v.n,
		Mean:  v.sum / float64(v.n),
		Min:   v.minVal,
		Max:   v.maxVal,
	}
	if len(v.samples) > 0 {
		sorted := slices.Clone(v.samples)
		slices.Sort(sorted)
		s.P05 = quantile(sorted, 0.05)
		s.Median = quantile(sorted, 0.50)
		s.P95 = quantile(sorted, 0.95)
	}
	return s
}

type span struct {
	start, end int64
}

func mergeSpans(spans []span) ([]span, int64) {
	if len(spans) == 0 {
		return nil, 0
	}
	slices.SortFunc(spans, func(a, b span) int {
		if c := cmp.Compare(a.start, b.start); c != 0 {
			return c
		}
		return cmp.Compare(a.end, b.end)
	})
	merged := spans[:1]
	for _, s := range spans[1:] {
		last := &merged[len(merged)-1]
		if s.start <= last.end {
			if s.end > last.end {
				last.end = s.end
			}
		} else {
			merged = append(merged, s)
		}
	}
	var total int64
	for _, s := range merged {
		total += s.end - s.start
	}
	return merged, total
}

func intersectMergedSpans(a, b []span) int64 {
	var shared int64
	i, j := 0, 0
	for i < len(a) && j < len(b) {
		lo := max(a[i].start, b[j].start)
		hi := min(a[i].end, b[j].end)
		if hi > lo {
			shared += hi - lo
		}
		if a[i].end < b[j].end {
			i++
		} else {
			j++
		}
	}
	return shared
}
