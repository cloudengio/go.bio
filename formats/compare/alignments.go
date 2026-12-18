// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package compare

import (
	"bufio"
	"bytes"
	"cmp"
	"context"
	"errors"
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

	"cloudeng.io/bio/formats/delta"
	"cloudeng.io/bio/formats/paf"
	"cloudeng.io/cmdutil/boolexpr"
)

// AlignFormat identifies the alignment format of a raw alignment stream.
type AlignFormat string

const (
	// AlignFormatAuto inspects the first two lines to distinguish MUMmer
	// .delta headers from PAF records.
	AlignFormatAuto AlignFormat = "auto"
	// AlignFormatPAF parses the input as Pairwise mApping Format (PAF).
	AlignFormatPAF AlignFormat = "paf"
	// AlignFormatDelta parses the input as MUMmer .delta format.
	AlignFormatDelta AlignFormat = "delta"
)

// AlignPair holds the interval and identity comparison of a single
// (Reference, Query) pair across two alignment datasets A and B.
type AlignPair struct {
	Reference        string  `json:"reference"`
	Query            string  `json:"query"`
	RefLength        int64   `json:"ref_length,omitempty"`
	QueryLength      int64   `json:"query_length,omitempty"`
	InA              bool    `json:"in_a"`
	InB              bool    `json:"in_b"`
	BlocksA          int64   `json:"blocks_a"`
	BlocksB          int64   `json:"blocks_b"`
	RefSpanA         int64   `json:"ref_span_a"`
	RefSpanB         int64   `json:"ref_span_b"`
	RefSharedBases   int64   `json:"ref_shared_bases"`
	RefUnionBases    int64   `json:"ref_union_bases"`
	RefJaccard       float64 `json:"ref_jaccard"`
	QuerySpanA       int64   `json:"query_span_a"`
	QuerySpanB       int64   `json:"query_span_b"`
	QuerySharedBases int64   `json:"query_shared_bases"`
	QueryUnionBases  int64   `json:"query_union_bases"`
	QueryJaccard     float64 `json:"query_jaccard"`
	RefCovA          float64 `json:"ref_cov_a,omitempty"`
	RefCovB          float64 `json:"ref_cov_b,omitempty"`
	QueryCovA        float64 `json:"query_cov_a,omitempty"`
	QueryCovB        float64 `json:"query_cov_b,omitempty"`
	IdentityA        float64 `json:"identity_a,omitempty"`
	IdentityB        float64 `json:"identity_b,omitempty"`
	StrandA          string  `json:"strand_a,omitempty"`
	StrandB          string  `json:"strand_b,omitempty"`
	score            float64
}

// AlignResult summarizes the base-level and pair-level agreement between two
// large raw alignment datasets (PAF and/or MUMmer .delta).
//
// Global*SharedBases / Global*UnionBases / Global*Jaccard are aggregated across
// all pairs (shared, only-A, and only-B). RefJaccard, QueryJaccard, and the
// Diff summaries are aggregated across shared pairs.
type AlignResult struct {
	FormatA                AlignFormat   `json:"format_a"`
	FormatB                AlignFormat   `json:"format_b"`
	RecordsA               int64         `json:"records_a"`
	RecordsB               int64         `json:"records_b"`
	FilteredOutA           int64         `json:"filtered_out_a"`
	FilteredOutB           int64         `json:"filtered_out_b"`
	SharedPairs            int64         `json:"shared_pairs"`
	OnlyAPairs             int64         `json:"only_a_pairs"`
	OnlyBPairs             int64         `json:"only_b_pairs"`
	PairJaccard            float64       `json:"pair_jaccard"`
	StrandAgree            int64         `json:"strand_agree"`
	StrandDisagree         int64         `json:"strand_disagree"`
	GlobalRefSharedBases   int64         `json:"global_ref_shared_bases"`
	GlobalRefUnionBases    int64         `json:"global_ref_union_bases"`
	GlobalRefJaccard       float64       `json:"global_ref_jaccard"`
	GlobalQuerySharedBases int64         `json:"global_query_shared_bases"`
	GlobalQueryUnionBases  int64         `json:"global_query_union_bases"`
	GlobalQueryJaccard     float64       `json:"global_query_jaccard"`
	RefJaccard             ValueSummary  `json:"ref_jaccard"`
	QueryJaccard           ValueSummary  `json:"query_jaccard"`
	QueryCovDiff           MetricSummary `json:"query_cov_diff"`
	RefCovDiff             MetricSummary `json:"ref_cov_diff"`
	IdentityDiff           MetricSummary `json:"identity_diff"`
	TopOutliers            []AlignPair   `json:"top_outliers,omitempty"`
}

// String returns a human-readable summary of the alignment comparison.
func (r *AlignResult) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "records: A=%s (%d, filtered=%d) B=%s (%d, filtered=%d)\n",
		r.FormatA, r.RecordsA, r.FilteredOutA, r.FormatB, r.RecordsB, r.FilteredOutB)
	fmt.Fprintf(&sb, "pairs: shared=%d only_a=%d only_b=%d jaccard=%.4f strand_agree=%d strand_disagree=%d\n",
		r.SharedPairs, r.OnlyAPairs, r.OnlyBPairs, r.PairJaccard, r.StrandAgree, r.StrandDisagree)
	fmt.Fprintf(&sb, "global_bases: ref_shared=%d ref_union=%d ref_jaccard=%.4f query_shared=%d query_union=%d query_jaccard=%.4f",
		r.GlobalRefSharedBases, r.GlobalRefUnionBases, r.GlobalRefJaccard,
		r.GlobalQuerySharedBases, r.GlobalQueryUnionBases, r.GlobalQueryJaccard)
	writeValueLine(&sb, "pair_ref_jaccard", r.RefJaccard)
	writeValueLine(&sb, "pair_query_jaccard", r.QueryJaccard)
	writeMetricLine(&sb, "query_cov_diff", r.QueryCovDiff)
	writeMetricLine(&sb, "ref_cov_diff", r.RefCovDiff)
	writeMetricLine(&sb, "identity_diff", r.IdentityDiff)
	if len(r.TopOutliers) > 0 {
		fmt.Fprintf(&sb, "\ntop_outliers (%d):", len(r.TopOutliers))
		for _, o := range r.TopOutliers {
			fmt.Fprintf(&sb, "\n  %s\t%s\tq_jaccard=%.4f\tr_jaccard=%.4f\tidA=%.4f\tidB=%.4f\tqcovA=%.4f\tqcovB=%.4f",
				o.Reference, o.Query, o.QueryJaccard, o.RefJaccard, o.IdentityA, o.IdentityB, o.QueryCovA, o.QueryCovB)
		}
	}
	return sb.String()
}

func writeValueLine(sb *strings.Builder, label string, v ValueSummary) {
	if v.Count == 0 {
		return
	}
	fmt.Fprintf(sb, "\n%s: n=%d mean=%.4f min=%.4f p05=%.4f median=%.4f p95=%.4f max=%.4f",
		label, v.Count, v.Mean, v.Min, v.P05, v.Median, v.P95, v.Max)
}

type alignOptions struct {
	formatA     AlignFormat
	formatB     AlignFormat
	exprA       string
	exprB       string
	useDv       bool
	covThresh   float64
	idThresh    float64
	minBases    int64
	shards      int
	tempDir     string
	workers     int
	topOutliers int
	pairCb      func(AlignPair) error
}

func defaultAlignOptions() alignOptions {
	return alignOptions{
		formatA:     AlignFormatAuto,
		formatB:     AlignFormatAuto,
		useDv:       true,
		covThresh:   0.05,
		idThresh:    0.01,
		shards:      DefaultShards,
		workers:     runtime.NumCPU(),
		topOutliers: 20,
	}
}

// AlignOption configures [Alignments].
type AlignOption func(*alignOptions)

// WithAlignFormatA sets the input format for dataset A (default [AlignFormatAuto]).
func WithAlignFormatA(f AlignFormat) AlignOption { return func(o *alignOptions) { o.formatA = f } }

// WithAlignFormatB sets the input format for dataset B (default [AlignFormatAuto]).
func WithAlignFormatB(f AlignFormat) AlignOption { return func(o *alignOptions) { o.formatB = f } }

// WithAlignFilterExprA applies a format-appropriate boolean filter expression to A.
func WithAlignFilterExprA(expr string) AlignOption { return func(o *alignOptions) { o.exprA = expr } }

// WithAlignFilterExprB applies a format-appropriate boolean filter expression to B.
func WithAlignFilterExprB(expr string) AlignOption { return func(o *alignOptions) { o.exprB = expr } }

// WithAlignUseDivergence controls whether PAF inputs estimate residue matches
// from minimap2 de:f: or dv:f: tags when present (default true).
func WithAlignUseDivergence(useDv bool) AlignOption { return func(o *alignOptions) { o.useDv = useDv } }

// WithCoverageThreshold sets the |CovB - CovA| fraction threshold counted in
// ExceedingThreshold (default 0.05).
func WithCoverageThreshold(t float64) AlignOption { return func(o *alignOptions) { o.covThresh = t } }

// WithIdentityThreshold sets the |IdB - IdA| fraction threshold counted in
// ExceedingThreshold (default 0.01).
func WithIdentityThreshold(t float64) AlignOption { return func(o *alignOptions) { o.idThresh = t } }

// WithMinOutlierBases ignores shared pairs whose union base span on both query
// and reference is below n when selecting [AlignResult.TopOutliers].
func WithMinOutlierBases(n int64) AlignOption { return func(o *alignOptions) { o.minBases = n } }

// WithAlignShards sets the number of hash-partitioned temporary shard buckets
// (1 compares in memory without temporary files). Default is [DefaultShards].
func WithAlignShards(n int) AlignOption {
	return func(o *alignOptions) { o.shards = normalizeShards(n) }
}

// WithAlignTempDir sets the parent directory used for temporary shard files.
func WithAlignTempDir(dir string) AlignOption { return func(o *alignOptions) { o.tempDir = dir } }

// WithAlignWorkers sets the number of worker goroutines evaluating shards.
func WithAlignWorkers(n int) AlignOption {
	return func(o *alignOptions) {
		if n > 0 {
			o.workers = n
		}
	}
}

// WithAlignTopOutliers sets the maximum number of disagreement pairs in
// [AlignResult.TopOutliers] (default 20).
func WithAlignTopOutliers(n int) AlignOption {
	return func(o *alignOptions) { o.topOutliers = max(n, 0) }
}

// WithAlignPairCallback invokes fn for every compared pair across A and B.
func WithAlignPairCallback(fn func(AlignPair) error) AlignOption {
	return func(o *alignOptions) { o.pairCb = fn }
}

func resolveAlignOptions(opts []AlignOption) alignOptions {
	o := defaultAlignOptions()
	for _, fn := range opts {
		fn(&o)
	}
	return o
}

type alignBlock struct {
	tName   string
	qName   string
	tLen    int64
	qLen    int64
	tStart  int64
	tEnd    int64
	qStart  int64
	qEnd    int64
	matches int64
	alen    int64
	strand  byte
}

type pairAlignAccum struct {
	refLen   int64
	qryLen   int64
	blocks   int64
	refSpans []span
	qrySpans []span
	matches  int64
	alen     int64
	hasPlus  bool
	hasMinus bool
}

func (a *pairAlignAccum) add(blk alignBlock) {
	a.refLen = max(a.refLen, blk.tLen)
	a.qryLen = max(a.qryLen, blk.qLen)
	a.blocks++
	a.refSpans = append(a.refSpans, span{start: blk.tStart, end: blk.tEnd})
	a.qrySpans = append(a.qrySpans, span{start: blk.qStart, end: blk.qEnd})
	a.matches += blk.matches
	a.alen += blk.alen
	switch blk.strand {
	case '+':
		a.hasPlus = true
	case '-':
		a.hasMinus = true
	}
}

func (a *pairAlignAccum) strandString() string {
	switch {
	case a.hasPlus && a.hasMinus:
		return "mixed"
	case a.hasPlus:
		return "+"
	case a.hasMinus:
		return "-"
	default:
		return ""
	}
}

// Alignments compares two raw pairwise alignment streams rA and rB (each PAF
// or MUMmer .delta, auto-detected if configured) using bounded-memory hash
// sharding on (Reference, Query).
func Alignments(ctx context.Context, rA, rB io.Reader, opts ...AlignOption) (*AlignResult, error) {
	o := resolveAlignOptions(opts)
	if o.shards == 1 {
		return compareAlignInMemory(ctx, rA, rB, o)
	}
	return compareAlignSharded(ctx, rA, rB, o)
}

func compareAlignInMemory(ctx context.Context, rA, rB io.Reader, o alignOptions) (*AlignResult, error) {
	mapA := make(map[pairKey]*pairAlignAccum)
	fmtA, recA, filtA, err := ingestAlignments(ctx, rA, o.formatA, o.exprA, o.useDv, func(blk alignBlock) error {
		addPairBlock(mapA, blk)
		return nil
	})
	if err != nil {
		return nil, err
	}
	mapB := make(map[pairKey]*pairAlignAccum)
	fmtB, recB, filtB, err := ingestAlignments(ctx, rB, o.formatB, o.exprB, o.useDv, func(blk alignBlock) error {
		addPairBlock(mapB, blk)
		return nil
	})
	if err != nil {
		return nil, err
	}
	st := evaluateAlignShard(mapA, mapB, o, 0)
	if o.pairCb != nil {
		for _, p := range st.allPairs {
			if err := o.pairCb(p); err != nil {
				return nil, err
			}
		}
	}
	return buildAlignResult([]*alignShardState{st}, fmtA, fmtB, recA, recB, filtA, filtB, o.topOutliers), nil
}

func addPairBlock(m map[pairKey]*pairAlignAccum, blk alignBlock) {
	k := pairKey{ref: blk.tName, qry: blk.qName}
	acc, ok := m[k]
	if !ok {
		acc = &pairAlignAccum{}
		m[k] = acc
	}
	acc.add(blk)
}

func compareAlignSharded(ctx context.Context, rA, rB io.Reader, o alignOptions) (*AlignResult, error) {
	tmpDir, err := os.MkdirTemp(o.tempDir, "bio-aligncmp-*")
	if err != nil {
		return nil, err
	}
	defer func() { _ = os.RemoveAll(tmpDir) }()

	fmtA, recA, filtA, err := writeAlignShards(ctx, tmpDir, "a", o.shards, rA, o.formatA, o.exprA, o.useDv)
	if err != nil {
		return nil, err
	}
	fmtB, recB, filtB, err := writeAlignShards(ctx, tmpDir, "b", o.shards, rB, o.formatB, o.exprB, o.useDv)
	if err != nil {
		return nil, err
	}
	states, err := processAlignShards(ctx, tmpDir, o)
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
	return buildAlignResult(states, fmtA, fmtB, recA, recB, filtA, filtB, o.topOutliers), nil
}

func writeAlignShards(ctx context.Context, dir, prefix string, n int, r io.Reader, format AlignFormat, exprStr string, useDv bool) (detected AlignFormat, records, filtered int64, err error) {
	sw, err := openShardWriters(dir, prefix, n)
	if err != nil {
		return "", 0, 0, err
	}
	defer func() {
		err = cmp.Or(err, sw.closeAll())
	}()

	detected, records, filtered, err = ingestAlignments(ctx, r, format, exprStr, useDv, func(blk alignBlock) error {
		shard := int(hashPair(blk.tName, blk.qName) % uint64(n)) // #nosec G115 -- n <= 512
		return sw.writeRecord(shard, func(b []byte) []byte {
			b = appendStr(b, blk.tName)
			b = appendStr(b, blk.qName)
			b = appendVarint(b, blk.tLen)
			b = appendVarint(b, blk.qLen)
			b = appendVarint(b, blk.tStart)
			b = appendVarint(b, blk.tEnd)
			b = appendVarint(b, blk.qStart)
			b = appendVarint(b, blk.qEnd)
			b = appendVarint(b, blk.matches)
			b = appendVarint(b, blk.alen)
			return append(b, blk.strand)
		})
	})
	return detected, records, filtered, err
}

func readAlignShardMap(path string) (map[pairKey]*pairAlignAccum, error) {
	m := make(map[pairKey]*pairAlignAccum)
	err := readShardStream(path, func(sr *shardReader) error {
		blk, err := readAlignShardRecord(sr)
		if err != nil {
			return err
		}
		addPairBlock(m, blk)
		return nil
	})
	return m, err
}

func readAlignShardRecord(sr *shardReader) (alignBlock, error) {
	var blk alignBlock
	var err error
	if blk.tName, err = sr.readString(); err != nil {
		return alignBlock{}, err
	}
	if blk.qName, err = sr.readString(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.tLen, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.qLen, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.tStart, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.tEnd, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.qStart, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.qEnd, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.matches, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.alen, err = sr.readVarint(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	if blk.strand, err = sr.br.ReadByte(); err != nil {
		return alignBlock{}, unwrapMidRecordEOF(err)
	}
	return blk, nil
}

func detectAlignReader(r io.Reader, format AlignFormat) (AlignFormat, *bufio.Reader, error) {
	br := bufio.NewReaderSize(r, 256*1024)
	if format == AlignFormatPAF || format == AlignFormatDelta {
		return format, br, nil
	}
	if format != "" && format != AlignFormatAuto {
		return "", nil, fmt.Errorf("unknown alignment format %q", format)
	}
	peek, err := br.Peek(4096)
	if err != nil && !errors.Is(err, io.EOF) && !errors.Is(err, bufio.ErrBufferFull) {
		return "", nil, err
	}
	if looksLikeDeltaHeader(peek) {
		return AlignFormatDelta, br, nil
	}
	return AlignFormatPAF, br, nil
}

func looksLikeDeltaHeader(peek []byte) bool {
	l1, rest, hasSecond := bytes.Cut(peek, []byte{'\n'})
	if !hasSecond {
		return false
	}
	l1 = bytes.TrimSuffix(l1, []byte{'\r'})
	if len(l1) == 0 || l1[0] == '>' || bytes.IndexByte(l1, '\t') >= 0 {
		return false
	}
	if len(bytes.Fields(l1)) != 2 {
		return false
	}
	l2, _, _ := bytes.Cut(rest, []byte{'\n'})
	prog := bytes.TrimSpace(l2)
	return string(prog) == string(delta.ProgramNUCMER) || string(prog) == string(delta.ProgramPROMER)
}

func ingestAlignments(ctx context.Context, r io.Reader, format AlignFormat, exprStr string, useDv bool, emit func(alignBlock) error) (AlignFormat, int64, int64, error) {
	detected, br, err := detectAlignReader(r, format)
	if err != nil {
		return "", 0, 0, err
	}
	if detected == AlignFormatDelta {
		rec, filt, err := ingestDelta(ctx, br, exprStr, emit)
		return detected, rec, filt, err
	}
	rec, filt, err := ingestPAF(ctx, br, exprStr, useDv, emit)
	return detected, rec, filt, err
}

func ingestPAF(ctx context.Context, r io.Reader, exprStr string, useDv bool, emit func(alignBlock) error) (records, filtered int64, err error) {
	var expr boolexpr.T
	if exprStr != "" {
		expr, err = paf.ParseFilter(exprStr)
		if err != nil {
			return 0, 0, err
		}
	}
	usesTags := !expr.IsEmpty() && paf.ExprUsesTags(expr)
	var pafOpts []paf.Option
	switch {
	case usesTags:
	case useDv:
		pafOpts = append(pafOpts, paf.WithTagKeys("de", "dv"))
	default:
		pafOpts = append(pafOpts, paf.WithSkipTags(true))
	}

	sc := paf.NewScanner(r, pafOpts...)
	defer func() { _ = sc.Close() }()

	hasFilter := !expr.IsEmpty()
	var rec paf.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !expr.Eval(&rec) {
			filtered++
			continue
		}
		records++
		blk := alignBlock{
			tName:   rec.TargetName,
			qName:   rec.QueryName,
			tLen:    rec.TargetLength,
			qLen:    rec.QueryLength,
			tStart:  rec.TargetStart,
			tEnd:    rec.TargetEnd,
			qStart:  rec.QueryStart,
			qEnd:    rec.QueryEnd,
			matches: pafMatches(rec, useDv),
			alen:    rec.AlignmentBlockLength,
			strand:  rec.Strand,
		}
		if err := emit(blk); err != nil {
			return 0, 0, err
		}
	}
	return records, filtered, sc.Err()
}

func pafMatches(rec paf.T, useDv bool) int64 {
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

func ingestDelta(ctx context.Context, r io.Reader, exprStr string, emit func(alignBlock) error) (records, filtered int64, err error) {
	var expr boolexpr.T
	if exprStr != "" {
		expr, err = delta.ParseFilter(exprStr)
		if err != nil {
			return 0, 0, err
		}
	}
	sc := delta.NewScanner(r, delta.WithSkipDeltas(true))
	defer func() { _ = sc.Close() }()

	hasFilter := !expr.IsEmpty()
	var rec delta.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !expr.Eval(&rec) {
			filtered++
			continue
		}
		records++
		blk := alignBlock{
			tName:   rec.RefName,
			qName:   rec.QueryName,
			tLen:    rec.RefLength,
			qLen:    rec.QueryLength,
			tStart:  rec.RefStart,
			tEnd:    rec.RefEnd,
			qStart:  rec.QueryStart,
			qEnd:    rec.QueryEnd,
			matches: rec.ResidueMatches(),
			alen:    rec.AlignmentBlockLength(),
			strand:  rec.Strand,
		}
		if err := emit(blk); err != nil {
			return 0, 0, err
		}
	}
	return records, filtered, sc.Err()
}

func processAlignShards(ctx context.Context, dir string, o alignOptions) ([]*alignShardState, error) {
	states := make([]*alignShardState, o.shards)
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
				mA, err := readAlignShardMap(pA)
				_ = os.Remove(pA)
				if err != nil {
					errOnce.Do(func() { firstErr = err })
					return
				}
				mB, err := readAlignShardMap(pB)
				_ = os.Remove(pB)
				if err != nil {
					errOnce.Do(func() { firstErr = err })
					return
				}
				states[idx] = evaluateAlignShard(mA, mB, o, uint64(idx+1)) // #nosec G115
			}
		})
	}
	wg.Wait()
	if err := ctx.Err(); err != nil {
		return nil, err
	}
	if firstErr != nil {
		return nil, firstErr
	}
	return states, nil
}

type alignShardState struct {
	shared         int64
	onlyA          int64
	onlyB          int64
	strandAgree    int64
	strandDisagree int64
	globalRefSh    int64
	globalRefUn    int64
	globalQrySh    int64
	globalQryUn    int64
	refJAcc        *valueAccumulator
	qryJAcc        *valueAccumulator
	qCovAcc        *metricAccumulator
	rCovAcc        *metricAccumulator
	idAcc          *metricAccumulator
	outliers       []AlignPair
	allPairs       []AlignPair
}

func evaluateAlignShard(mA, mB map[pairKey]*pairAlignAccum, o alignOptions, seed uint64) *alignShardState {
	st := &alignShardState{
		refJAcc: newValueAccumulator(seed*5 + 1),
		qryJAcc: newValueAccumulator(seed*5 + 2),
		qCovAcc: newMetricAccumulator(o.covThresh, seed*5+3),
		rCovAcc: newMetricAccumulator(o.covThresh, seed*5+4),
		idAcc:   newMetricAccumulator(o.idThresh, seed*5+5),
	}
	needAll := o.pairCb != nil
	for k, a := range mA {
		b, ok := mB[k]
		if !ok {
			p := evaluateOnlySideAlignPair(k, a, true)
			st.onlyA++
			st.globalRefUn += p.RefUnionBases
			st.globalQryUn += p.QueryUnionBases
			if needAll {
				st.allPairs = append(st.allPairs, p)
			}
			continue
		}
		p := evaluateSharedAlignPair(k, a, b, o, st)
		if o.topOutliers > 0 && p.score > 0 && max(p.RefUnionBases, p.QueryUnionBases) >= o.minBases {
			st.outliers = keepTopAlignOutliers(st.outliers, p, o.topOutliers)
		}
		if needAll {
			st.allPairs = append(st.allPairs, p)
		}
	}
	for k, b := range mB {
		if _, ok := mA[k]; ok {
			continue
		}
		p := evaluateOnlySideAlignPair(k, b, false)
		st.onlyB++
		st.globalRefUn += p.RefUnionBases
		st.globalQryUn += p.QueryUnionBases
		if needAll {
			st.allPairs = append(st.allPairs, p)
		}
	}
	return st
}

func evaluateOnlySideAlignPair(k pairKey, acc *pairAlignAccum, isA bool) AlignPair {
	_, rSpan := mergeSpans(acc.refSpans)
	_, qSpan := mergeSpans(acc.qrySpans)
	id := blockIdentity(acc)
	rCov := safeRatio(rSpan, acc.refLen)
	qCov := safeRatio(qSpan, acc.qryLen)
	p := AlignPair{
		Reference:       k.ref,
		Query:           k.qry,
		RefLength:       acc.refLen,
		QueryLength:     acc.qryLen,
		RefUnionBases:   rSpan,
		QueryUnionBases: qSpan,
	}
	if isA {
		p.InA, p.BlocksA, p.RefSpanA, p.QuerySpanA = true, acc.blocks, rSpan, qSpan
		p.RefCovA, p.QueryCovA, p.IdentityA, p.StrandA = rCov, qCov, id, acc.strandString()
	} else {
		p.InB, p.BlocksB, p.RefSpanB, p.QuerySpanB = true, acc.blocks, rSpan, qSpan
		p.RefCovB, p.QueryCovB, p.IdentityB, p.StrandB = rCov, qCov, id, acc.strandString()
	}
	return p
}

func evaluateSharedAlignPair(k pairKey, a, b *pairAlignAccum, o alignOptions, st *alignShardState) AlignPair {
	st.shared++
	rMergedA, rSpanA := mergeSpans(a.refSpans)
	rMergedB, rSpanB := mergeSpans(b.refSpans)
	rShared := intersectMergedSpans(rMergedA, rMergedB)
	rUnion := rSpanA + rSpanB - rShared

	qMergedA, qSpanA := mergeSpans(a.qrySpans)
	qMergedB, qSpanB := mergeSpans(b.qrySpans)
	qShared := intersectMergedSpans(qMergedA, qMergedB)
	qUnion := qSpanA + qSpanB - qShared

	rLen := max(a.refLen, b.refLen)
	qLen := max(a.qryLen, b.qryLen)
	rJ := safeRatio(rShared, rUnion)
	qJ := safeRatio(qShared, qUnion)
	rCovA, rCovB := safeRatio(rSpanA, rLen), safeRatio(rSpanB, rLen)
	qCovA, qCovB := safeRatio(qSpanA, qLen), safeRatio(qSpanB, qLen)
	idA, idB := blockIdentity(a), blockIdentity(b)
	strA, strB := a.strandString(), b.strandString()

	st.globalRefSh += rShared
	st.globalRefUn += rUnion
	st.globalQrySh += qShared
	st.globalQryUn += qUnion
	st.refJAcc.add(rJ)
	st.qryJAcc.add(qJ)
	st.rCovAcc.add(rCovA, rCovB)
	st.qCovAcc.add(qCovA, qCovB)
	if a.alen > 0 && b.alen > 0 {
		st.idAcc.add(idA, idB)
	}
	if strA == strB {
		st.strandAgree++
	} else {
		st.strandDisagree++
	}

	covScore := max(math.Abs(qCovB-qCovA), math.Abs(rCovB-rCovA)) / max(o.covThresh, 1e-6)
	idScore := math.Abs(idB-idA) / max(o.idThresh, 1e-6)
	jacScore := 1.0 - min(rJ, qJ)
	return AlignPair{
		Reference:        k.ref,
		Query:            k.qry,
		RefLength:        rLen,
		QueryLength:      qLen,
		InA:              true,
		InB:              true,
		BlocksA:          a.blocks,
		BlocksB:          b.blocks,
		RefSpanA:         rSpanA,
		RefSpanB:         rSpanB,
		RefSharedBases:   rShared,
		RefUnionBases:    rUnion,
		RefJaccard:       rJ,
		QuerySpanA:       qSpanA,
		QuerySpanB:       qSpanB,
		QuerySharedBases: qShared,
		QueryUnionBases:  qUnion,
		QueryJaccard:     qJ,
		RefCovA:          rCovA,
		RefCovB:          rCovB,
		QueryCovA:        qCovA,
		QueryCovB:        qCovB,
		IdentityA:        idA,
		IdentityB:        idB,
		StrandA:          strA,
		StrandB:          strB,
		score:            max(jacScore, max(covScore, idScore)),
	}
}

func blockIdentity(a *pairAlignAccum) float64 {
	if a.alen <= 0 {
		return 0
	}
	return min(float64(a.matches)/float64(a.alen), 1.0)
}

func safeRatio(num, den int64) float64 {
	if den <= 0 {
		return 0
	}
	return min(float64(num)/float64(den), 1.0)
}

func keepTopAlignOutliers(list []AlignPair, p AlignPair, limit int) []AlignPair {
	list = append(list, p)
	if len(list) > limit*2 {
		sortAlignOutliers(list)
		list = list[:limit]
	}
	return list
}

func sortAlignOutliers(list []AlignPair) {
	slices.SortFunc(list, func(a, b AlignPair) int {
		if c := cmp.Compare(b.score, a.score); c != 0 {
			return c
		}
		if c := cmp.Compare(a.Reference, b.Reference); c != 0 {
			return c
		}
		return cmp.Compare(a.Query, b.Query)
	})
}

func buildAlignResult(states []*alignShardState, fmtA, fmtB AlignFormat, recA, recB, filtA, filtB int64, topN int) *AlignResult {
	res := &AlignResult{
		FormatA:      fmtA,
		FormatB:      fmtB,
		RecordsA:     recA,
		RecordsB:     recB,
		FilteredOutA: filtA,
		FilteredOutB: filtB,
	}
	refJ := newValueAccumulator(23)
	qryJ := newValueAccumulator(29)
	qCov := newMetricAccumulator(0, 31)
	rCov := newMetricAccumulator(0, 37)
	idAcc := newMetricAccumulator(0, 41)
	if len(states) > 0 && states[0] != nil {
		qCov.threshold = states[0].qCovAcc.threshold
		rCov.threshold = states[0].rCovAcc.threshold
		idAcc.threshold = states[0].idAcc.threshold
	}
	var allOutliers []AlignPair
	for _, st := range states {
		if st == nil {
			continue
		}
		res.SharedPairs += st.shared
		res.OnlyAPairs += st.onlyA
		res.OnlyBPairs += st.onlyB
		res.StrandAgree += st.strandAgree
		res.StrandDisagree += st.strandDisagree
		res.GlobalRefSharedBases += st.globalRefSh
		res.GlobalRefUnionBases += st.globalRefUn
		res.GlobalQuerySharedBases += st.globalQrySh
		res.GlobalQueryUnionBases += st.globalQryUn
		refJ.merge(st.refJAcc)
		qryJ.merge(st.qryJAcc)
		qCov.merge(st.qCovAcc)
		rCov.merge(st.rCovAcc)
		idAcc.merge(st.idAcc)
		allOutliers = append(allOutliers, st.outliers...)
	}
	if total := res.SharedPairs + res.OnlyAPairs + res.OnlyBPairs; total > 0 {
		res.PairJaccard = float64(res.SharedPairs) / float64(total)
	}
	res.GlobalRefJaccard = safeRatio(res.GlobalRefSharedBases, res.GlobalRefUnionBases)
	res.GlobalQueryJaccard = safeRatio(res.GlobalQuerySharedBases, res.GlobalQueryUnionBases)
	res.RefJaccard = refJ.summary()
	res.QueryJaccard = qryJ.summary()
	res.QueryCovDiff = qCov.summary()
	res.RefCovDiff = rCov.summary()
	res.IdentityDiff = idAcc.summary()
	if topN > 0 && len(allOutliers) > 0 {
		sortAlignOutliers(allOutliers)
		if len(allOutliers) > topN {
			allOutliers = allOutliers[:topN]
		}
		res.TopOutliers = allOutliers
	}
	return res
}
