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

// String returns r formatted by [Result.AppendTSV].
func (r Result) String() string {
	return string(r.AppendTSV(make([]byte, 0, 96)))
}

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
	Alignments     int64 `json:"alignments"`
	FilteredOut    int64 `json:"filtered_out"`
	UnknownSeqs    int64 `json:"unknown_seqs"`
	CandidatePairs int64 `json:"candidate_pairs"`
	// PairsDropped counts the pairs none of whose alignments are kept by
	// the delta filter, which only happens with [ScoringMUMmer].
	PairsDropped       int64 `json:"pairs_dropped"`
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
	scoring       Scoring
	ties          TieBreak
	seed          uint64
	maxOverlap    float64
	epsilon       float64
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
		seed:          1,
		maxOverlap:    100,
		epsilon:       -1,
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

// WithScoring selects the delta filter's scoring. The default is
// [ScoringPAF2ANI].
func WithScoring(s Scoring) Option {
	return func(o *options) { o.scoring = s }
}

// WithTieBreak selects how the delta filter breaks ties. The default is
// [TieOrdered].
func WithTieBreak(t TieBreak) Option {
	return func(o *options) { o.ties = t }
}

// WithSeed sets the seed used to break ties at random with [TieRandom].
// The default is 1.
func WithSeed(seed uint64) Option {
	return func(o *options) { o.seed = seed }
}

// WithMaxOverlap sets the maximum overlap, as a percentage of the length of
// either alignment, of consecutive alignments in a chain with
// [ScoringMUMmer] (delta-filter -o). The default is 100.
func WithMaxOverlap(percent float64) Option {
	return func(o *options) { o.maxOverlap = percent }
}

// WithEpsilon sets the score difference, as a percentage of the best
// score, within which chains are treated as equivalent with
// [ScoringMUMmer] (delta-filter -e). A negative value, the default, keeps
// only one of the chains with the best score; otherwise all of the
// equivalent chains are kept.
func WithEpsilon(percent float64) Option {
	return func(o *options) { o.epsilon = percent }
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
	if !(o.minCoverage >= 0 && o.minCoverage <= 1) {
		return options{}, fmt.Errorf("paf/ani: min-coverage must be in [0, 1], got %v", o.minCoverage)
	}
	if !(o.minIdentity >= 0 && o.minIdentity <= 1) {
		return options{}, fmt.Errorf("paf/ani: min-identity must be in [0, 1], got %v", o.minIdentity)
	}
	if !(o.maxOverlap >= 0 && o.maxOverlap <= 100) {
		return options{}, fmt.Errorf("paf/ani: max-overlap must be in [0, 100], got %v", o.maxOverlap)
	}
	if math.IsNaN(o.epsilon) {
		return options{}, fmt.Errorf("paf/ani: epsilon must not be NaN")
	}
	switch o.scoring {
	case ScoringPAF2ANI, ScoringMUMmer:
	default:
		return options{}, fmt.Errorf("paf/ani: invalid scoring: %v", o.scoring)
	}
	switch o.ties {
	case TieOrdered, TieRandom, TieInput:
	default:
		return options{}, fmt.Errorf("paf/ani: invalid tie-break: %v", o.ties)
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

// pairData holds the alignments of one (reference, query) pair, in input
// order. The first is held inline since most pairs have only one.
type pairData struct {
	count uint32
	first Block
	extra []Block
	kept  []bool // which alignments the delta filter keeps; nil if all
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

func (p *pairData) block(k int) Block {
	if p.count == 1 {
		return p.first
	}
	return p.extra[k]
}

func (p *pairData) isKept(k int) bool {
	return p.kept == nil || p.kept[k]
}

func (p *pairData) drop(k int) {
	if p.kept == nil {
		p.kept = make([]bool, p.count)
		for i := range p.kept {
			p.kept[i] = true
		}
	}
	p.kept[k] = false
}

// compute returns the unique query and reference coverage and the total
// matches and alignment length of the alignments that the delta filter
// keeps, and false if it keeps none.
func (p *pairData) compute() (qCov, rCov, totalMatches, totalAlen int64, ok bool) {
	if p.count == 1 {
		if !p.isKept(0) {
			return 0, 0, 0, 0, false
		}
		b := p.first
		return max(b.QEnd-b.QStart, 0), max(b.REnd-b.RStart, 0), b.Matches, b.Alen, true
	}
	blocks := make([]Block, 0, p.count)
	for k, b := range p.extra {
		if p.isKept(k) {
			blocks = append(blocks, b)
		}
	}
	if len(blocks) == 0 {
		return 0, 0, 0, 0, false
	}
	for _, b := range blocks {
		totalMatches += b.Matches
		totalAlen += b.Alen
	}
	qCov = mergedSpan(blocks, true)
	rCov = mergedSpan(blocks, false)
	return qCov, rCov, totalMatches, totalAlen, true
}

func hashPair(refID, qryID uint32) uint32 {
	key := (uint64(refID) << 32) | uint64(qryID)
	h := ((key >> 32) ^ key) * 0x517cc1b727220a95
	return uint32((h ^ (h >> 32)) & (numShards - 1))
}

// blockFromRecord returns the Block for rec, at position seq in its input.
// With useDv, the matches are estimated from minimap2's de:f: or dv:f: tag,
// when present, as round(alen * (1 - divergence)).
func blockFromRecord(rec paf.T, seq int64, useDv bool) Block {
	return Block{
		QStart:  rec.QueryStart,
		QEnd:    rec.QueryEnd,
		RStart:  rec.TargetStart,
		REnd:    rec.TargetEnd,
		Matches: matchesFromRecord(rec, useDv),
		Alen:    rec.AlignmentBlockLength,
		seq:     seq,
	}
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

// Collector accumulates alignment blocks for (reference, query) pairs and
// evaluates pairwise coverage and ANI. It allows callers reading non-PAF
// alignment formats (such as MUMmer .delta files) to reuse the same delta
// filtering and ANI computation as [Compute].
type Collector struct {
	o      options
	shards []map[uint64]*pairData
	stats  Summary
}

// NewCollector returns a [Collector] configured by opts.
func NewCollector(opts ...Option) (*Collector, error) {
	o, err := resolveOptions(opts)
	if err != nil {
		return nil, err
	}
	return &Collector{
		o:      o,
		shards: make([]map[uint64]*pairData, numShards),
	}, nil
}

// Add records a single alignment block between ref (with length refLen) and
// qry (with length qryLen). If [WithSequences] was configured, alignments
// whose reference or query is absent from the sequence table are counted in
// [Summary.UnknownSeqs] and ignored.
func (c *Collector) Add(ref string, refLen int64, qry string, qryLen int64, b Block) {
	c.stats.Alignments++
	var refID, qryID uint32
	if c.o.seqs.explicit {
		var okR, okQ bool
		refID, okR = c.o.seqs.lookup(ref)
		qryID, okQ = c.o.seqs.lookup(qry)
		if !okR || !okQ {
			c.stats.UnknownSeqs++
			return
		}
	} else {
		refID = c.o.seqs.add(ref, refLen)
		qryID = c.o.seqs.add(qry, qryLen)
	}
	b.seq = c.stats.Alignments
	if addBlock(c.shards, refID, qryID, b) {
		c.stats.CandidatePairs++
	}
	if c.o.progress != nil && c.stats.Alignments%c.o.progressEvery == 0 {
		c.o.progress(Progress{Alignments: c.stats.Alignments, Pairs: c.stats.CandidatePairs})
	}
}

// Skip increments the filtered-out alignment counter in the summary.
func (c *Collector) Skip() {
	c.stats.FilteredOut++
}

// Compute applies any configured delta filter and returns the pairwise ANI
// results and summary counts.
func (c *Collector) Compute(ctx context.Context) ([]Result, Summary, error) {
	if err := applyDeltaFilter(ctx, c.shards, c.o); err != nil {
		return nil, c.stats, err
	}

	results, seenSelf, dropped, err := evaluateShards(ctx, c.shards, c.o)
	if err != nil {
		return nil, c.stats, err
	}
	c.stats.PairsDropped = dropped

	if c.o.selfDiagonals && c.o.seqs.explicit {
		results, c.stats.SelfDiagonalsAdded = appendSelfDiagonals(results, seenSelf, c.o)
	}
	c.stats.PairsWritten = int64(len(results))
	if c.o.sortResults {
		slices.SortFunc(results, func(a, b Result) int {
			if c := cmp.Compare(a.Reference, b.Reference); c != 0 {
				return c
			}
			return cmp.Compare(a.Query, b.Query)
		})
	}
	return results, c.stats, nil
}

// Compute parses PAF alignments from r and returns pairwise ANI results and
// summary counts.
func Compute(ctx context.Context, r io.Reader, opts ...Option) ([]Result, Summary, error) {
	c, err := NewCollector(opts...)
	if err != nil {
		return nil, Summary{}, err
	}
	if err := scanAlignments(ctx, r, c); err != nil {
		return nil, c.stats, err
	}
	return c.Compute(ctx)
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

func scanAlignments(ctx context.Context, r io.Reader, c *Collector) error {
	pafOpts := buildPAFScannerOpts(c.o)
	sc := paf.NewScanner(r, pafOpts...)
	defer func() { _ = sc.Close() }()

	hasFilter := !c.o.filterExpr.IsEmpty()
	var rec paf.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !c.o.filterExpr.Eval(&rec) {
			c.Skip()
			continue
		}
		c.Add(rec.TargetName, rec.TargetLength, rec.QueryName, rec.QueryLength, blockFromRecord(rec, 0, c.o.useDivergence))
	}
	return sc.Err()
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

func evaluateShards(ctx context.Context, shards []map[uint64]*pairData, o options) ([]Result, []bool, int64, error) {
	workers := min(max(o.workers, 1), len(shards))
	perWorker := make([]shardResults, workers)
	var nextShard atomic.Uint32

	var wg sync.WaitGroup
	for w := range workers {
		wg.Go(func() {
			perWorker[w] = evaluateShardWorker(ctx, shards, &nextShard, o)
		})
	}
	wg.Wait()
	if err := ctx.Err(); err != nil {
		return nil, nil, 0, err
	}
	total, dropped := 0, int64(0)
	for _, w := range perWorker {
		total += len(w.results)
		dropped += w.dropped
	}
	results := make([]Result, 0, total)
	seenSelf := make([]bool, o.seqs.Len())
	for _, w := range perWorker {
		results = append(results, w.results...)
		for _, id := range w.selfIDs {
			seenSelf[id] = true
		}
	}
	return results, seenSelf, dropped, nil
}

type shardResults struct {
	results []Result
	selfIDs []uint32
	dropped int64
}

func evaluateShardWorker(ctx context.Context, shards []map[uint64]*pairData, nextShard *atomic.Uint32, o options) shardResults {
	var sr shardResults
	for ctx.Err() == nil {
		idx := int(nextShard.Add(1) - 1)
		if idx >= len(shards) {
			break
		}
		for key, data := range shards[idx] {
			refID := uint32(key >> 32)
			qryID := uint32(key)
			if refID == qryID {
				sr.selfIDs = append(sr.selfIDs, refID)
			}
			res, ok, dropped := computePairResult(o, refID, qryID, data)
			if ok {
				sr.results = append(sr.results, res)
			}
			if dropped {
				sr.dropped++
			}
		}
	}
	return sr
}

// computePairResult returns the result for a pair, if it passes the
// minimum coverage and identity, and reports whether the delta filter
// dropped all of its alignments.
func computePairResult(o options, refID, qryID uint32, data *pairData) (res Result, ok, dropped bool) {
	qLen := max(o.seqs.lengths[qryID], 1)
	rLen := max(o.seqs.lengths[refID], 1)
	qCov, rCov, totMatches, totAlen, haveKept := data.compute()
	if !haveKept {
		return Result{}, false, true
	}

	c := min(float64(qCov)/float64(qLen), 1.0)
	rc := min(float64(rCov)/float64(rLen), 1.0)
	var iLocal float64
	if totAlen > 0 {
		iLocal = min(float64(totMatches)/float64(totAlen), 1.0)
	}
	if c < o.minCoverage || iLocal < o.minIdentity {
		return Result{}, false, false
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
	}, true, false
}

func appendSelfDiagonals(results []Result, seenSelf []bool, o options) ([]Result, int64) {
	var added int64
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
