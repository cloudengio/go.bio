// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"context"
	"fmt"
	"io"
	"math"
	"runtime"
	"slices"
	"strconv"
	"sync"
	"sync/atomic"

	bioani "cloudeng.io/bio/formats/ani"
	"cloudeng.io/bio/formats/paf"
	"cloudeng.io/cmdutil/boolexpr"
)

const numShards = 1024

// Result holds the pairwise alignment coverage and identity metrics computed
// for a single (Reference, Query) pair.
type Result struct {
	Reference       string  `json:"reference"`
	Query           string  `json:"query"`
	Coverage        float64 `json:"coverage"`
	IdentityLocal   float64 `json:"identity_local"`
	IdentityGlobal  float64 `json:"identity_global"`
	AlignedBases    int64   `json:"aligned_bases,omitempty"`
	RefAlignedBases int64   `json:"ref_aligned_bases,omitempty"`
	QueryLength     int64   `json:"query_length,omitempty"`
	RefLength       int64   `json:"ref_length,omitempty"`
	RefCoverage     float64 `json:"ref_coverage,omitempty"`
}

// TSVHeader is the tab-delimited header written before [Result.AppendTSV]
// rows.
const TSVHeader = "reference\tquery\tC\tI_local\tI_global\n"

// AppendTSV appends the 5-column tab-delimited summary
// (reference, query, C, I_local, I_global) to b without a trailing newline.
func (r Result) AppendTSV(b []byte) []byte {
	b = append(b, r.Reference...)
	b = append(b, '\t')
	b = append(b, r.Query...)
	b = append(b, '\t')
	b = strconv.AppendFloat(b, r.Coverage, 'f', 6, 64)
	b = append(b, '\t')
	b = strconv.AppendFloat(b, r.IdentityLocal, 'f', 6, 64)
	b = append(b, '\t')
	return strconv.AppendFloat(b, r.IdentityGlobal, 'f', 6, 64)
}

// ToANI converts r into a normalized [cloudeng.io/bio/formats/ani.T] record
// (expressing ANI and alignment fractions as percentages in [0, 100]).
func (r Result) ToANI() bioani.T {
	return bioani.T{
		Format:             bioani.FormatMUMmer,
		Query:              r.Query,
		Reference:          r.Reference,
		ANI:                r.IdentityLocal * 100.0,
		AlignFractionQuery: r.Coverage * 100.0,
		AlignFractionRef:   r.RefCoverage * 100.0,
		Distance:           max(0.0, 1.0-r.IdentityLocal),
		Metrics:            bioani.MetricANI | bioani.MetricAlignFractionQuery | bioani.MetricAlignFractionRef | bioani.MetricDistance,
	}
}

// Summary reports counts observed while computing pairwise ANI from a PAF
// stream.
type Summary struct {
	Alignments         int64 `json:"alignments"`
	FilteredOut        int64 `json:"filtered_out"`
	UnknownSeqs        int64 `json:"unknown_seqs"`
	CandidatePairs     int64 `json:"candidate_pairs"`
	SelfDiagonalsAdded int64 `json:"self_diagonals_added"`
	PairsWritten       int64 `json:"pairs_written"`
}

// Progress reports incremental parsing progress to callbacks registered with
// [WithProgress].
type Progress struct {
	Alignments int64
	Pairs      int64
}

type options struct {
	seqs          *SeqTable
	useDivergence bool
	deltaFilter   bool
	minCoverage   float64
	minIdentity   float64
	selfDiagonals bool
	workers       int
	sortResults   bool
	filterExpr    boolexpr.T
	filterStr     string
	hasFilterStr  bool
	pafOpts       []paf.Option
	progress      func(Progress)
	progressEvery int64
}

func defaultOptions() options {
	return options{
		useDivergence: true,
		deltaFilter:   true,
		selfDiagonals: true,
		workers:       runtime.NumCPU(),
		sortResults:   true,
		progressEvery: 1_000_000,
	}
}

// Option configures [Compute] and [Stream].
type Option func(*options)

// WithSequences supplies a pre-loaded sequence table (for example from
// [OpenSequences] or [SequencesFromIndex]). Only pairs where both reference and
// query exist in seqs are retained, and missing self-diagonals are emitted when
// [WithSelfDiagonals] is enabled.
func WithSequences(seqs *SeqTable) Option {
	return func(o *options) { o.seqs = seqs }
}

// WithUseDivergence enables using minimap2's de:f: or dv:f: divergence tag
// (when present) to estimate block matches as round(Alen * (1 - dv)). Default
// is true.
func WithUseDivergence(use bool) Option {
	return func(o *options) { o.useDivergence = use }
}

// WithDeltaFilter enables MUMmer delta-filter -q -r (1-to-1 LIS block
// filtering) per (reference, query) pair. Default is true.
func WithDeltaFilter(apply bool) Option {
	return func(o *options) { o.deltaFilter = apply }
}

// WithMinCoverage sets the minimum unique query coverage C in [0, 1] required
// to emit a pair.
func WithMinCoverage(minCov float64) Option {
	return func(o *options) { o.minCoverage = minCov }
}

// WithMinIdentity sets the minimum local identity I_local in [0, 1] required
// to emit a pair.
func WithMinIdentity(minID float64) Option {
	return func(o *options) { o.minIdentity = minID }
}

// WithSelfDiagonals controls whether missing (seq, seq) pairs with 1.0
// coverage and identity are emitted when [WithSequences] is provided. Default
// is true.
func WithSelfDiagonals(emit bool) Option {
	return func(o *options) { o.selfDiagonals = emit }
}

// WithWorkers sets the number of worker goroutines used to compute per-pair
// alignments. Values <= 0 default to [runtime.NumCPU].
func WithWorkers(n int) Option {
	return func(o *options) {
		if n > 0 {
			o.workers = n
		}
	}
}

// WithSort controls whether returned results are sorted deterministically by
// (Reference, Query). Default is true.
func WithSort(sorted bool) Option {
	return func(o *options) { o.sortResults = sorted }
}

// WithFilter sets a pre-parsed PAF boolean filter expression applied before
// aggregation.
func WithFilter(expr boolexpr.T) Option {
	return func(o *options) {
		o.filterExpr = expr
		o.hasFilterStr = false
	}
}

// WithFilterExpr parses expr using [paf.ParseFilter] and filters incoming PAF
// records before aggregation.
func WithFilterExpr(expr string) Option {
	return func(o *options) {
		o.filterStr = expr
		o.hasFilterStr = true
	}
}

// WithPAFOptions appends options passed to [paf.NewScanner].
func WithPAFOptions(opts ...paf.Option) Option {
	return func(o *options) { o.pafOpts = append(o.pafOpts, opts...) }
}

// WithProgress registers a periodic progress callback invoked every interval
// alignments (defaulting to 1,000,000 if interval <= 0).
func WithProgress(fn func(Progress), interval int64) Option {
	return func(o *options) {
		o.progress = fn
		if interval > 0 {
			o.progressEvery = interval
		}
	}
}

func resolveOptions(opts []Option) (options, error) {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	if o.minCoverage < 0 || o.minCoverage > 1 {
		return options{}, fmt.Errorf("paf/ani: min-coverage must be in [0, 1], got %v", o.minCoverage)
	}
	if o.minIdentity < 0 || o.minIdentity > 1 {
		return options{}, fmt.Errorf("paf/ani: min-identity must be in [0, 1], got %v", o.minIdentity)
	}
	if o.hasFilterStr && o.filterStr != "" {
		expr, err := paf.ParseFilter(o.filterStr)
		if err != nil {
			return options{}, err
		}
		o.filterExpr = expr
	}
	if o.seqs == nil {
		o.seqs = newSeqTable(false, 256)
	}
	return o, nil
}

type pairData struct {
	count uint32
	first Block
	extra []Block
}

func (p *pairData) add(b Block) {
	switch p.count {
	case 0:
		p.first = b
		p.count = 1
	case 1:
		p.extra = []Block{p.first, b}
		p.count = 2
	default:
		p.extra = append(p.extra, b)
		p.count++
	}
}

func (p *pairData) compute(applyDeltaFilter bool) (qCov, rCov, totalMatches, totalAlen int64) {
	if p.count == 0 {
		return 0, 0, 0, 0
	}
	if p.count == 1 {
		return max(p.first.QEnd-p.first.QStart, 0), max(p.first.REnd-p.first.RStart, 0), p.first.Matches, p.first.Alen
	}
	blocks := p.extra
	if applyDeltaFilter {
		blocks = filterLIS(blocks, true)
		blocks = filterLIS(blocks, false)
	} else {
		blocks = slices.Clone(blocks)
	}
	if len(blocks) == 0 {
		return 0, 0, 0, 0
	}
	for _, b := range blocks {
		totalMatches += b.Matches
		totalAlen += b.Alen
	}
	qCov = mergedSpan(blocks, true)
	rCov = mergedSpan(blocks, false)
	return qCov, rCov, totalMatches, totalAlen
}

func hashPair(refID, qryID uint32) uint32 {
	key := (uint64(refID) << 32) | uint64(qryID)
	h := ((key >> 32) ^ key) * 0x517cc1b727220a95
	return uint32((h ^ (h >> 32)) & (numShards - 1))
}

func matchesFromRecord(rec paf.T, useDv bool) int64 {
	if !useDv || rec.AlignmentBlockLength <= 0 {
		return rec.ResidueMatches
	}
	tag, ok := rec.Tag("de")
	if !ok {
		tag, ok = rec.Tag("dv")
	}
	if !ok {
		return rec.ResidueMatches
	}
	dv, err := tag.Float()
	if err != nil {
		return rec.ResidueMatches
	}
	dv = min(max(dv, 0.0), 1.0)
	return int64(math.Round(float64(rec.AlignmentBlockLength) * (1.0 - dv)))
}

// Compute parses PAF alignments from r and returns pairwise ANI results and
// summary counts.
func Compute(ctx context.Context, r io.Reader, opts ...Option) ([]Result, Summary, error) {
	o, err := resolveOptions(opts)
	if err != nil {
		return nil, Summary{}, err
	}

	shards := make([]map[uint64]*pairData, numShards)
	summary, err := scanAlignments(ctx, r, o, shards)
	if err != nil {
		return nil, summary, err
	}

	results, seenSelf, err := evaluateShards(ctx, shards, o)
	if err != nil {
		return nil, summary, err
	}

	if o.selfDiagonals && o.seqs.explicit {
		results, summary.SelfDiagonalsAdded = appendSelfDiagonals(results, seenSelf, o)
	}
	summary.PairsWritten = int64(len(results))
	if o.sortResults {
		slices.SortFunc(results, func(a, b Result) int {
			if c := cmp.Compare(a.Reference, b.Reference); c != 0 {
				return c
			}
			return cmp.Compare(a.Query, b.Query)
		})
	}
	return results, summary, nil
}

// Stream computes pairwise ANI results from r and passes each [Result] to emit.
func Stream(ctx context.Context, r io.Reader, emit func(Result) error, opts ...Option) (Summary, error) {
	results, summary, err := Compute(ctx, r, opts...)
	if err != nil {
		return summary, err
	}
	for _, res := range results {
		if err := ctx.Err(); err != nil {
			return summary, err
		}
		if err := emit(res); err != nil {
			return summary, err
		}
	}
	return summary, nil
}

func scanAlignments(ctx context.Context, r io.Reader, o options, shards []map[uint64]*pairData) (Summary, error) {
	pafOpts := buildPAFScannerOpts(o)
	sc := paf.NewScanner(r, pafOpts...)
	defer func() { _ = sc.Close() }()

	hasFilter := !o.filterExpr.IsEmpty()
	var summary Summary
	var rec paf.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !o.filterExpr.Eval(&rec) {
			summary.FilteredOut++
			continue
		}
		summary.Alignments++
		refID, qryID, ok := resolvePairIDs(o.seqs, rec)
		if !ok {
			summary.UnknownSeqs++
			continue
		}
		if addBlock(shards, refID, qryID, Block{
			QStart:  rec.QueryStart,
			QEnd:    rec.QueryEnd,
			RStart:  rec.TargetStart,
			REnd:    rec.TargetEnd,
			Matches: matchesFromRecord(rec, o.useDivergence),
			Alen:    rec.AlignmentBlockLength,
		}) {
			summary.CandidatePairs++
		}
		if o.progress != nil && summary.Alignments%o.progressEvery == 0 {
			o.progress(Progress{Alignments: summary.Alignments, Pairs: summary.CandidatePairs})
		}
	}
	return summary, sc.Err()
}

func buildPAFScannerOpts(o options) []paf.Option {
	usesTags := !o.filterExpr.IsEmpty() && paf.ExprUsesTags(o.filterExpr)
	opts := slices.Clone(o.pafOpts)
	switch {
	case usesTags:
	case o.useDivergence:
		opts = append(opts, paf.WithTagKeys("de", "dv"))
	default:
		opts = append(opts, paf.WithSkipTags(true))
	}
	return opts
}

func resolvePairIDs(seqs *SeqTable, rec paf.T) (refID, qryID uint32, ok bool) {
	if seqs.explicit {
		var okR, okQ bool
		refID, okR = seqs.lookup(rec.TargetName)
		qryID, okQ = seqs.lookup(rec.QueryName)
		return refID, qryID, okR && okQ
	}
	return seqs.add(rec.TargetName, rec.TargetLength), seqs.add(rec.QueryName, rec.QueryLength), true
}

func addBlock(shards []map[uint64]*pairData, refID, qryID uint32, blk Block) bool {
	sIdx := hashPair(refID, qryID)
	m := shards[sIdx]
	if m == nil {
		m = make(map[uint64]*pairData, 64)
		shards[sIdx] = m
	}
	key := (uint64(refID) << 32) | uint64(qryID)
	entry, exists := m[key]
	if !exists {
		entry = &pairData{}
		m[key] = entry
	}
	entry.add(blk)
	return !exists
}

func evaluateShards(ctx context.Context, shards []map[uint64]*pairData, o options) ([]Result, []bool, error) {
	workers := min(max(o.workers, 1), len(shards))
	perWorker := make([][]Result, workers)
	perWorkerSelf := make([][]uint32, workers)
	var nextShard atomic.Uint32

	var wg sync.WaitGroup
	for w := range workers {
		wg.Go(func() {
			perWorker[w], perWorkerSelf[w] = evaluateShardWorker(ctx, shards, &nextShard, o)
		})
	}
	wg.Wait()
	if err := ctx.Err(); err != nil {
		return nil, nil, err
	}
	return mergeWorkerResults(o.seqs.Len(), perWorker, perWorkerSelf), buildSeenSelf(o.seqs.Len(), perWorkerSelf), nil
}

func evaluateShardWorker(ctx context.Context, shards []map[uint64]*pairData, nextShard *atomic.Uint32, o options) ([]Result, []uint32) {
	var local []Result
	var selfIDs []uint32
	for ctx.Err() == nil {
		idx := int(nextShard.Add(1) - 1)
		if idx >= len(shards) {
			break
		}
		for key, data := range shards[idx] {
			refID := uint32(key >> 32)
			qryID := uint32(key)
			if refID == qryID {
				selfIDs = append(selfIDs, refID)
			}
			if res, ok := computePairResult(o, refID, qryID, data); ok {
				local = append(local, res)
			}
		}
	}
	return local, selfIDs
}

func mergeWorkerResults(_ int, perWorker [][]Result, _ [][]uint32) []Result {
	total := 0
	for _, s := range perWorker {
		total += len(s)
	}
	results := make([]Result, 0, total)
	for _, s := range perWorker {
		results = append(results, s...)
	}
	return results
}

func buildSeenSelf(numSeqs int, perWorkerSelf [][]uint32) []bool {
	seenSelf := make([]bool, numSeqs)
	for _, ids := range perWorkerSelf {
		for _, id := range ids {
			seenSelf[id] = true
		}
	}
	return seenSelf
}

func computePairResult(o options, refID, qryID uint32, data *pairData) (Result, bool) {
	qLen := max(o.seqs.lengths[qryID], 1)
	rLen := max(o.seqs.lengths[refID], 1)
	qCov, rCov, totMatches, totAlen := data.compute(o.deltaFilter)

	c := min(float64(qCov)/float64(qLen), 1.0)
	rc := min(float64(rCov)/float64(rLen), 1.0)
	var iLocal float64
	if totAlen > 0 {
		iLocal = min(float64(totMatches)/float64(totAlen), 1.0)
	}
	if c < o.minCoverage || iLocal < o.minIdentity {
		return Result{}, false
	}
	return Result{
		Reference:       o.seqs.names[refID],
		Query:           o.seqs.names[qryID],
		Coverage:        c,
		IdentityLocal:   iLocal,
		IdentityGlobal:  c * iLocal,
		AlignedBases:    qCov,
		RefAlignedBases: rCov,
		QueryLength:     o.seqs.lengths[qryID],
		RefLength:       o.seqs.lengths[refID],
		RefCoverage:     rc,
	}, true
}

func appendSelfDiagonals(results []Result, seenSelf []bool, o options) ([]Result, int64) {
	var added int64
	if o.minCoverage > 1.0 || o.minIdentity > 1.0 {
		return results, 0
	}
	for id, seen := range seenSelf {
		if seen {
			continue
		}
		name := o.seqs.names[id]
		seqLen := o.seqs.lengths[id]
		results = append(results, Result{
			Reference:       name,
			Query:           name,
			Coverage:        1.0,
			IdentityLocal:   1.0,
			IdentityGlobal:  1.0,
			AlignedBases:    seqLen,
			RefAlignedBases: seqLen,
			QueryLength:     seqLen,
			RefLength:       seqLen,
			RefCoverage:     1.0,
		})
		added++
	}
	return results, added
}
