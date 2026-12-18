// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package compare

import (
	"cmp"
	"context"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"slices"
	"strings"
	"sync"
	"sync/atomic"

	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/cmdutil/boolexpr"
)

// ANIPair holds the comparison of a single (Reference, Query) pair across two
// ANI datasets A and B.
type ANIPair struct {
	Reference   string  `json:"reference"`
	Query       string  `json:"query"`
	InA         bool    `json:"in_a"`
	InB         bool    `json:"in_b"`
	ANIA        float64 `json:"ani_a,omitempty"`
	ANIB        float64 `json:"ani_b,omitempty"`
	DiffANI     float64 `json:"diff_ani,omitempty"`
	AFQueryA    float64 `json:"af_query_a,omitempty"`
	AFQueryB    float64 `json:"af_query_b,omitempty"`
	DiffAFQuery float64 `json:"diff_af_query,omitempty"`
	AFRefA      float64 `json:"af_ref_a,omitempty"`
	AFRefB      float64 `json:"af_ref_b,omitempty"`
	DiffAFRef   float64 `json:"diff_af_ref,omitempty"`
	HasANIA     bool    `json:"-"`
	HasANIB     bool    `json:"-"`
	HasAFQueryA bool    `json:"-"`
	HasAFQueryB bool    `json:"-"`
	HasAFRefA   bool    `json:"-"`
	HasAFRefB   bool    `json:"-"`
	score       float64
}

// ANIResult holds the summary and top outliers from comparing two ANI datasets.
type ANIResult struct {
	RecordsA           int64         `json:"records_a"`
	RecordsB           int64         `json:"records_b"`
	FilteredOutA       int64         `json:"filtered_out_a"`
	FilteredOutB       int64         `json:"filtered_out_b"`
	DuplicatePairsA    int64         `json:"duplicate_pairs_a"`
	DuplicatePairsB    int64         `json:"duplicate_pairs_b"`
	SharedPairs        int64         `json:"shared_pairs"`
	OnlyAPairs         int64         `json:"only_a_pairs"`
	OnlyBPairs         int64         `json:"only_b_pairs"`
	PairJaccard        float64       `json:"pair_jaccard"`
	ANI                MetricSummary `json:"ani"`
	AlignFractionQuery MetricSummary `json:"align_fraction_query"`
	AlignFractionRef   MetricSummary `json:"align_fraction_ref"`
	TopOutliers        []ANIPair     `json:"top_outliers,omitempty"`
}

// String returns a human-readable summary of the ANI comparison.
func (r *ANIResult) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "records: A=%d (filtered=%d, dup_pairs=%d) B=%d (filtered=%d, dup_pairs=%d)\n",
		r.RecordsA, r.FilteredOutA, r.DuplicatePairsA,
		r.RecordsB, r.FilteredOutB, r.DuplicatePairsB)
	fmt.Fprintf(&sb, "pairs: shared=%d only_a=%d only_b=%d jaccard=%.4f",
		r.SharedPairs, r.OnlyAPairs, r.OnlyBPairs, r.PairJaccard)
	writeMetricLine(&sb, "ani_pct", r.ANI)
	writeMetricLine(&sb, "af_query_pct", r.AlignFractionQuery)
	writeMetricLine(&sb, "af_ref_pct", r.AlignFractionRef)
	if len(r.TopOutliers) > 0 {
		fmt.Fprintf(&sb, "\ntop_outliers (%d):", len(r.TopOutliers))
		for _, o := range r.TopOutliers {
			fmt.Fprintf(&sb, "\n  %s\t%s\tdiff_ani=%+.4f (%.4f -> %.4f)\tdiff_af_q=%+.2f (%.2f -> %.2f)",
				o.Reference, o.Query, o.DiffANI, o.ANIA, o.ANIB, o.DiffAFQuery, o.AFQueryA, o.AFQueryB)
		}
	}
	return sb.String()
}

func writeMetricLine(sb *strings.Builder, label string, m MetricSummary) {
	if m.Count == 0 {
		return
	}
	fmt.Fprintf(sb, "\n%s: n=%d mean_diff=%+.4f mae=%.4f rmse=%.4f median_abs=%.4f p95_abs=%.4f max_abs=%.4f r=%.4f rho=%.4f >thresh=%d",
		label, m.Count, m.MeanDiff, m.MAE, m.RMSE, m.MedianAbsDiff, m.P95AbsDiff, m.MaxAbsDiff, m.PearsonR, m.SpearmanRho, m.ExceedingThreshold)
}

type aniOptions struct {
	formatA     ani.Format
	formatB     ani.Format
	filterA     boolexpr.T
	filterB     boolexpr.T
	filterStrA  string
	filterStrB  string
	hasStrA     bool
	hasStrB     bool
	aniThresh   float64
	afThresh    float64
	shards      int
	tempDir     string
	workers     int
	topOutliers int
	pairCb      func(ANIPair) error
}

func defaultANIOptions() aniOptions {
	return aniOptions{
		formatA:     ani.FormatAuto,
		formatB:     ani.FormatAuto,
		aniThresh:   1.0,
		afThresh:    5.0,
		shards:      DefaultShards,
		workers:     runtime.NumCPU(),
		topOutliers: 20,
	}
}

// ANIOption configures [ANI].
type ANIOption func(*aniOptions)

// WithANIFormatA sets the input format for dataset A (default [ani.FormatAuto]).
func WithANIFormatA(f ani.Format) ANIOption { return func(o *aniOptions) { o.formatA = f } }

// WithANIFormatB sets the input format for dataset B (default [ani.FormatAuto]).
func WithANIFormatB(f ani.Format) ANIOption { return func(o *aniOptions) { o.formatB = f } }

// WithANIFilterA sets a pre-parsed filter expression for dataset A.
func WithANIFilterA(expr boolexpr.T) ANIOption {
	return func(o *aniOptions) { o.filterA = expr; o.hasStrA = false }
}

// WithANIFilterB sets a pre-parsed filter expression for dataset B.
func WithANIFilterB(expr boolexpr.T) ANIOption {
	return func(o *aniOptions) { o.filterB = expr; o.hasStrB = false }
}

// WithANIFilterExprA sets a boolean filter string applied to dataset A.
func WithANIFilterExprA(expr string) ANIOption {
	return func(o *aniOptions) { o.filterStrA = expr; o.hasStrA = true }
}

// WithANIFilterExprB sets a boolean filter string applied to dataset B.
func WithANIFilterExprB(expr string) ANIOption {
	return func(o *aniOptions) { o.filterStrB = expr; o.hasStrB = true }
}

// WithANIThreshold sets the |ANI_B - ANI_A| threshold (percentage points)
// counted in ExceedingThreshold. Default is 1.0.
func WithANIThreshold(pct float64) ANIOption { return func(o *aniOptions) { o.aniThresh = pct } }

// WithAFThreshold sets the |AF_B - AF_A| threshold (percentage points) counted
// in ExceedingThreshold. Default is 5.0.
func WithAFThreshold(pct float64) ANIOption { return func(o *aniOptions) { o.afThresh = pct } }

// WithANIShards sets the number of temporary hash shard buckets (1 disables
// temporary files and compares in memory). Default is [DefaultShards].
func WithANIShards(n int) ANIOption {
	return func(o *aniOptions) { o.shards = normalizeShards(n) }
}

// WithANITempDir sets the parent directory used for temporary shard files.
func WithANITempDir(dir string) ANIOption { return func(o *aniOptions) { o.tempDir = dir } }

// WithANIWorkers sets the number of worker goroutines evaluating shards.
func WithANIWorkers(n int) ANIOption {
	return func(o *aniOptions) {
		if n > 0 {
			o.workers = n
		}
	}
}

// WithANITopOutliers sets the maximum number of disagreement pairs returned in
// [ANIResult.TopOutliers]. Default is 20.
func WithANITopOutliers(n int) ANIOption {
	return func(o *aniOptions) { o.topOutliers = max(n, 0) }
}

// WithANIPairCallback invokes fn for every compared pair across A and B.
func WithANIPairCallback(fn func(ANIPair) error) ANIOption {
	return func(o *aniOptions) { o.pairCb = fn }
}

func resolveANIOptions(opts []ANIOption) (aniOptions, error) {
	o := defaultANIOptions()
	for _, fn := range opts {
		fn(&o)
	}
	var err error
	if o.hasStrA && o.filterStrA != "" {
		o.filterA, err = ani.ParseFilter(o.filterStrA)
		if err != nil {
			return aniOptions{}, err
		}
	}
	if o.hasStrB && o.filterStrB != "" {
		o.filterB, err = ani.ParseFilter(o.filterStrB)
		if err != nil {
			return aniOptions{}, err
		}
	}
	return o, nil
}

type aniCompact struct {
	aniVal float64
	afQ    float64
	afR    float64
	m      ani.Metrics
}

// ANI compares two ANI streams rA and rB using bounded-memory hash sharding
// on (Reference, Query).
func ANI(ctx context.Context, rA, rB io.Reader, opts ...ANIOption) (*ANIResult, error) {
	o, err := resolveANIOptions(opts)
	if err != nil {
		return nil, err
	}
	if o.shards == 1 {
		return compareANIInMemory(ctx, rA, rB, o)
	}
	return compareANISharded(ctx, rA, rB, o)
}

func compareANIInMemory(ctx context.Context, rA, rB io.Reader, o aniOptions) (*ANIResult, error) {
	mapA := make(map[pairKey]aniCompact)
	recA, filtA, dupA, err := ingestANI(ctx, rA, o.formatA, o.filterA, func(ref, qry string, c aniCompact) error {
		k := pairKey{ref: ref, qry: qry}
		if _, exists := mapA[k]; exists {
			return errDupPair
		}
		mapA[k] = c
		return nil
	})
	if err != nil {
		return nil, err
	}
	mapB := make(map[pairKey]aniCompact)
	recB, filtB, dupB, err := ingestANI(ctx, rB, o.formatB, o.filterB, func(ref, qry string, c aniCompact) error {
		k := pairKey{ref: ref, qry: qry}
		if _, exists := mapB[k]; exists {
			return errDupPair
		}
		mapB[k] = c
		return nil
	})
	if err != nil {
		return nil, err
	}
	st := evaluateANIShard(mapA, mapB, o, 0)
	if o.pairCb != nil {
		for _, p := range st.allPairs {
			if err := o.pairCb(p); err != nil {
				return nil, err
			}
		}
	}
	return buildANIResult([]*aniShardState{st}, recA, recB, filtA, filtB, dupA, dupB, o.topOutliers), nil
}

var errDupPair = fmt.Errorf("duplicate pair")

func ingestANI(ctx context.Context, r io.Reader, format ani.Format, expr boolexpr.T, emit func(ref, qry string, c aniCompact) error) (records, filtered, dups int64, err error) {
	sc := ani.NewScanner(r, ani.WithFormat(format))
	defer func() { _ = sc.Close() }()

	hasFilter := !expr.IsEmpty()
	var rec ani.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !expr.Eval(&rec) {
			filtered++
			continue
		}
		records++
		c := aniCompact{
			aniVal: rec.ANI,
			afQ:    rec.AlignFractionQuery,
			afR:    rec.AlignFractionRef,
			m:      rec.Metrics,
		}
		if e := emit(rec.Reference, rec.Query, c); e == errDupPair {
			dups++
		} else if e != nil {
			return 0, 0, 0, e
		}
	}
	return records, filtered, dups, sc.Err()
}

func compareANISharded(ctx context.Context, rA, rB io.Reader, o aniOptions) (*ANIResult, error) {
	tmpDir, err := os.MkdirTemp(o.tempDir, "bio-anicmp-*")
	if err != nil {
		return nil, err
	}
	defer func() { _ = os.RemoveAll(tmpDir) }()

	recA, filtA, err := writeANIShards(ctx, tmpDir, "a", o.shards, rA, o.formatA, o.filterA)
	if err != nil {
		return nil, err
	}
	recB, filtB, err := writeANIShards(ctx, tmpDir, "b", o.shards, rB, o.formatB, o.filterB)
	if err != nil {
		return nil, err
	}

	states, dupA, dupB, err := processANIShards(ctx, tmpDir, o)
	if err != nil {
		return nil, err
	}
	if o.pairCb != nil {
		for _, st := range states {
			for _, p := range st.allPairs {
				if err := o.pairCb(p); err != nil {
					return nil, err
				}
			}
		}
	}
	return buildANIResult(states, recA, recB, filtA, filtB, dupA, dupB, o.topOutliers), nil
}

func writeANIShards(ctx context.Context, dir, prefix string, n int, r io.Reader, format ani.Format, expr boolexpr.T) (records, filtered int64, err error) {
	sw, err := openShardWriters(dir, prefix, n)
	if err != nil {
		return 0, 0, err
	}
	defer func() {
		err = cmp.Or(err, sw.closeAll())
	}()

	records, filtered, _, err = ingestANI(ctx, r, format, expr, func(ref, qry string, c aniCompact) error {
		shard := int(hashPair(ref, qry) % uint64(n)) // #nosec G115 -- n <= 512
		return sw.writeRecord(shard, func(b []byte) []byte {
			b = appendStr(b, ref)
			b = appendStr(b, qry)
			b = append(b, byte(c.m))
			b = appendFloat64(b, c.aniVal)
			b = appendFloat64(b, c.afQ)
			return appendFloat64(b, c.afR)
		})
	})
	return records, filtered, err
}

func readANIShardMap(path string) (map[pairKey]aniCompact, int64, error) {
	m := make(map[pairKey]aniCompact)
	var dups int64
	err := readShardStream(path, func(sr *shardReader) error {
		ref, err := sr.readString()
		if err != nil {
			return err
		}
		qry, err := sr.readString()
		if err != nil {
			return unwrapMidRecordEOF(err)
		}
		metricByte, err := sr.br.ReadByte()
		if err != nil {
			return unwrapMidRecordEOF(err)
		}
		aniVal, err := sr.readFloat64()
		if err != nil {
			return unwrapMidRecordEOF(err)
		}
		afQ, err := sr.readFloat64()
		if err != nil {
			return unwrapMidRecordEOF(err)
		}
		afR, err := sr.readFloat64()
		if err != nil {
			return unwrapMidRecordEOF(err)
		}
		k := pairKey{ref: ref, qry: qry}
		if _, exists := m[k]; exists {
			dups++
			return nil
		}
		m[k] = aniCompact{aniVal: aniVal, afQ: afQ, afR: afR, m: ani.Metrics(metricByte)}
		return nil
	})
	return m, dups, err
}

func unwrapMidRecordEOF(err error) error {
	if err == io.EOF {
		return io.ErrUnexpectedEOF
	}
	return err
}

func processANIShards(ctx context.Context, dir string, o aniOptions) ([]*aniShardState, int64, int64, error) {
	states := make([]*aniShardState, o.shards)
	var dupA, dupB atomic.Int64
	var next atomic.Int64
	var firstErr error
	var errOnce sync.Once

	workers := min(max(o.workers, 1), o.shards)
	var wg sync.WaitGroup
	for range workers {
		wg.Go(func() {
			for ctx.Err() == nil {
				idx := int(next.Add(1) - 1)
				if idx >= o.shards {
					break
				}
				pA := filepath.Join(dir, fmt.Sprintf("a-%04d.bin", idx))
				pB := filepath.Join(dir, fmt.Sprintf("b-%04d.bin", idx))
				mA, dA, err := readANIShardMap(pA)
				_ = os.Remove(pA)
				if err != nil {
					errOnce.Do(func() { firstErr = err })
					return
				}
				mB, dB, err := readANIShardMap(pB)
				_ = os.Remove(pB)
				if err != nil {
					errOnce.Do(func() { firstErr = err })
					return
				}
				dupA.Add(dA)
				dupB.Add(dB)
				states[idx] = evaluateANIShard(mA, mB, o, uint64(idx+1)) // #nosec G115
			}
		})
	}
	wg.Wait()
	if err := ctx.Err(); err != nil {
		return nil, 0, 0, err
	}
	if firstErr != nil {
		return nil, 0, 0, firstErr
	}
	return states, dupA.Load(), dupB.Load(), nil
}

type aniShardState struct {
	shared   int64
	onlyA    int64
	onlyB    int64
	aniAcc   *metricAccumulator
	afQAcc   *metricAccumulator
	afRAcc   *metricAccumulator
	outliers []ANIPair
	allPairs []ANIPair
}

func evaluateANIShard(mA, mB map[pairKey]aniCompact, o aniOptions, seed uint64) *aniShardState {
	st := &aniShardState{
		aniAcc: newMetricAccumulator(o.aniThresh, seed*3+1),
		afQAcc: newMetricAccumulator(o.afThresh, seed*3+2),
		afRAcc: newMetricAccumulator(o.afThresh, seed*3+3),
	}
	needAll := o.pairCb != nil
	for k, a := range mA {
		b, ok := mB[k]
		if !ok {
			st.onlyA++
			if needAll {
				st.allPairs = append(st.allPairs, pairOnlyA(k, a))
			}
			continue
		}
		st.shared++
		p := evaluateANISharedPair(k, a, b, o, st)
		if o.topOutliers > 0 && p.score > 0 {
			st.outliers = keepTopANIOutliers(st.outliers, p, o.topOutliers)
		}
		if needAll {
			st.allPairs = append(st.allPairs, p)
		}
	}
	for k, b := range mB {
		if _, ok := mA[k]; ok {
			continue
		}
		st.onlyB++
		if needAll {
			st.allPairs = append(st.allPairs, pairOnlyB(k, b))
		}
	}
	return st
}

func pairOnlyA(k pairKey, a aniCompact) ANIPair {
	return ANIPair{
		Reference:   k.ref,
		Query:       k.qry,
		InA:         true,
		ANIA:        a.aniVal,
		AFQueryA:    a.afQ,
		AFRefA:      a.afR,
		HasANIA:     a.m.Has(ani.MetricANI),
		HasAFQueryA: a.m.Has(ani.MetricAlignFractionQuery),
		HasAFRefA:   a.m.Has(ani.MetricAlignFractionRef),
	}
}

func pairOnlyB(k pairKey, b aniCompact) ANIPair {
	return ANIPair{
		Reference:   k.ref,
		Query:       k.qry,
		InB:         true,
		ANIB:        b.aniVal,
		AFQueryB:    b.afQ,
		AFRefB:      b.afR,
		HasANIB:     b.m.Has(ani.MetricANI),
		HasAFQueryB: b.m.Has(ani.MetricAlignFractionQuery),
		HasAFRefB:   b.m.Has(ani.MetricAlignFractionRef),
	}
}

func evaluateANISharedPair(k pairKey, a, b aniCompact, o aniOptions, st *aniShardState) ANIPair {
	p := ANIPair{
		Reference:   k.ref,
		Query:       k.qry,
		InA:         true,
		InB:         true,
		ANIA:        a.aniVal,
		ANIB:        b.aniVal,
		AFQueryA:    a.afQ,
		AFQueryB:    b.afQ,
		AFRefA:      a.afR,
		AFRefB:      b.afR,
		HasANIA:     a.m.Has(ani.MetricANI),
		HasANIB:     b.m.Has(ani.MetricANI),
		HasAFQueryA: a.m.Has(ani.MetricAlignFractionQuery),
		HasAFQueryB: b.m.Has(ani.MetricAlignFractionQuery),
		HasAFRefA:   a.m.Has(ani.MetricAlignFractionRef),
		HasAFRefB:   b.m.Has(ani.MetricAlignFractionRef),
	}
	if p.HasANIA && p.HasANIB {
		p.DiffANI = b.aniVal - a.aniVal
		st.aniAcc.add(a.aniVal, b.aniVal)
		p.score = max(p.score, math.Abs(p.DiffANI)/max(o.aniThresh, 1e-6))
	}
	if p.HasAFQueryA && p.HasAFQueryB {
		p.DiffAFQuery = b.afQ - a.afQ
		st.afQAcc.add(a.afQ, b.afQ)
		p.score = max(p.score, math.Abs(p.DiffAFQuery)/max(o.afThresh, 1e-6))
	}
	if p.HasAFRefA && p.HasAFRefB {
		p.DiffAFRef = b.afR - a.afR
		st.afRAcc.add(a.afR, b.afR)
	}
	return p
}

func keepTopANIOutliers(list []ANIPair, p ANIPair, limit int) []ANIPair {
	list = append(list, p)
	if len(list) > limit*2 {
		sortANIOutliers(list)
		list = list[:limit]
	}
	return list
}

func sortANIOutliers(list []ANIPair) {
	slices.SortFunc(list, func(a, b ANIPair) int {
		if c := cmp.Compare(b.score, a.score); c != 0 {
			return c
		}
		if c := cmp.Compare(a.Reference, b.Reference); c != 0 {
			return c
		}
		return cmp.Compare(a.Query, b.Query)
	})
}

func buildANIResult(states []*aniShardState, recA, recB, filtA, filtB, dupA, dupB int64, topN int) *ANIResult {
	res := &ANIResult{
		RecordsA:        recA,
		RecordsB:        recB,
		FilteredOutA:    filtA,
		FilteredOutB:    filtB,
		DuplicatePairsA: dupA,
		DuplicatePairsB: dupB,
	}
	aniAcc := newMetricAccumulator(0, 11)
	afQAcc := newMetricAccumulator(0, 13)
	afRAcc := newMetricAccumulator(0, 17)
	if len(states) > 0 && states[0] != nil {
		aniAcc.threshold = states[0].aniAcc.threshold
		afQAcc.threshold = states[0].afQAcc.threshold
		afRAcc.threshold = states[0].afRAcc.threshold
	}
	var allOutliers []ANIPair
	for _, st := range states {
		if st == nil {
			continue
		}
		res.SharedPairs += st.shared
		res.OnlyAPairs += st.onlyA
		res.OnlyBPairs += st.onlyB
		aniAcc.merge(st.aniAcc)
		afQAcc.merge(st.afQAcc)
		afRAcc.merge(st.afRAcc)
		allOutliers = append(allOutliers, st.outliers...)
	}
	if total := res.SharedPairs + res.OnlyAPairs + res.OnlyBPairs; total > 0 {
		res.PairJaccard = float64(res.SharedPairs) / float64(total)
	}
	res.ANI = aniAcc.summary()
	res.AlignFractionQuery = afQAcc.summary()
	res.AlignFractionRef = afRAcc.summary()
	if topN > 0 && len(allOutliers) > 0 {
		sortANIOutliers(allOutliers)
		if len(allOutliers) > topN {
			allOutliers = allOutliers[:topN]
		}
		res.TopOutliers = allOutliers
	}
	return res
}
