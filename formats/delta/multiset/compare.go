// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package multiset

import (
	"cmp"
	"context"
	"fmt"
	"path/filepath"
	"runtime"
	"slices"
	"strings"
	"sync"
	"sync/atomic"

	"cloudeng.io/bio/formats/delta"
)

const (
	// DefaultBuckets is the default power-of-two sub-bucket count for Pass 1
	// localization.
	DefaultBuckets = 4096
	// DefaultMaxDiffs is the default cap on Pass 2 exact record diffs.
	DefaultMaxDiffs = 50
)

// Progress reports incremental Pass 1 scanning progress.
type Progress struct {
	Side       string
	BytesRead  int64
	TotalBytes int64
}

type options struct {
	threads             int
	chunkSize           int64
	readBufSize         int64
	numBuckets          int
	canonicalAlignments bool
	normalizeCRLF       bool
	perQuery            bool
	maxContigs          int
	diffBuckets         int
	maxDiffs            int
	progress            func(Progress)
}

func defaultOptions() options {
	return options{
		threads:     min(runtime.NumCPU(), 16),
		chunkSize:   DefaultChunkSize,
		readBufSize: DefaultReadBufferSize,
		numBuckets:  DefaultBuckets,
		maxDiffs:    DefaultMaxDiffs,
	}
}

// Option configures [ComputeDigest] and [Compare].
type Option func(*options)

// WithThreads sets the number of parallel reader/hasher worker goroutines.
func WithThreads(n int) Option {
	return func(o *options) {
		if n > 0 {
			o.threads = n
		}
	}
}

// WithChunkSize sets the byte-range chunk size used to split large .delta
// files across workers.
func WithChunkSize(bytes int64) Option {
	return func(o *options) {
		if bytes > 0 {
			o.chunkSize = bytes
		}
	}
}

// WithReadBufferSize sets the per-worker pread buffer size in bytes.
func WithReadBufferSize(bytes int64) Option {
	return func(o *options) {
		if bytes > 0 {
			o.readBufSize = bytes
		}
	}
}

// WithBuckets sets the power-of-two sub-bucket count for Pass 1 localization.
func WithBuckets(n int) Option {
	return func(o *options) { o.numBuckets = n }
}

// WithCanonicalAlignments makes hashing invariant to alignment block order
// within each >ref qry record.
func WithCanonicalAlignments(canonical bool) Option {
	return func(o *options) { o.canonicalAlignments = canonical }
}

// WithNormalizeCRLF strips '\r' before '\n' before hashing.
func WithNormalizeCRLF(normalize bool) Option {
	return func(o *options) { o.normalizeCRLF = normalize }
}

// WithPerQuery enables per-query-contig summary tracking in Pass 1.
func WithPerQuery(enabled bool) Option {
	return func(o *options) { o.perQuery = enabled }
}

// WithMaxContigs caps the number of distinct query contigs tracked when
// [WithPerQuery] is enabled (0 means unlimited). When the cap is exceeded a
// deterministic subset is kept: the queries whose hash falls in the lowest
// 1/2^L of the hash space, for the smallest level L that fits within the cap
// (see [Digest.PerQueryLevel]). Every retained query has complete counts, and
// the subset depends only on the data, not on scheduling or thread count.
func WithMaxContigs(n int) Option {
	return func(o *options) { o.maxContigs = max(n, 0) }
}

// WithDiffBuckets enables Pass 2 exact record diffing across up to k differing
// buckets on mismatch. Pass 2 re-reads the input files, so [Compare] returns an
// error if k > 0 and either side is a [DigestSource].
func WithDiffBuckets(k int) Option {
	return func(o *options) { o.diffBuckets = max(k, 0) }
}

// WithMaxDiffs caps the number of exact record diffs collected in Pass 2
// (0 means unlimited).
func WithMaxDiffs(m int) Option {
	return func(o *options) { o.maxDiffs = max(m, 0) }
}

// WithProgress registers a callback invoked with byte progress after each
// chunk is scanned. It is called concurrently from multiple worker goroutines
// and must be safe for concurrent use.
func WithProgress(fn func(Progress)) Option {
	return func(o *options) { o.progress = fn }
}

func resolveOptions(opts []Option) (options, error) {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	if o.numBuckets <= 0 || o.numBuckets&(o.numBuckets-1) != 0 {
		return options{}, fmt.Errorf("multiset: buckets must be a positive power of 2, got %d", o.numBuckets)
	}
	return o, nil
}

type workerAcc struct {
	buckets    []BucketAcc
	xor        [4]uint64
	perQuery   map[string]ContigSummary
	level      int
	maxContigs int
}

func newWorkerAcc(numBuckets int, perQuery bool, maxContigs int) *workerAcc {
	w := &workerAcc{
		buckets:    make([]BucketAcc, numBuckets),
		maxContigs: maxContigs,
	}
	if perQuery {
		w.perQuery = make(map[string]ContigSummary)
	}
	return w
}

// addContig records a query's contribution in the per-query summary, raising
// the sampling level whenever the summary exceeds the configured cap.
func (w *workerAcc) addContig(qryID []byte, recLen, h0 uint64) {
	if !keepQuery(queryHash(qryID), w.level) {
		return
	}
	cs := w.perQuery[string(qryID)]
	cs.add(recLen, h0)
	w.perQuery[string(qryID)] = cs
	w.level = capPerQuery(w.perQuery, w.level, w.maxContigs)
}

// capPerQuery raises level, dropping queries that fall outside it, until m
// holds at most maxContigs entries (when maxContigs > 0).
func capPerQuery(m map[string]ContigSummary, level, maxContigs int) int {
	for maxContigs > 0 && len(m) > maxContigs && level < maxPerQueryLevel {
		level++
		prunePerQuery(m, level)
	}
	return level
}

func prunePerQuery(m map[string]ContigSummary, level int) {
	if level == 0 {
		return
	}
	for q := range m {
		if !keepQuery(queryHash([]byte(q)), level) {
			delete(m, q)
		}
	}
}

// ComputeDigest computes a multiset [Digest] across the given .delta files in
// parallel using pread byte-range chunking.
func ComputeDigest(ctx context.Context, paths []string, opts ...Option) (*Digest, error) {
	o, err := resolveOptions(opts)
	if err != nil {
		return nil, err
	}
	return computeDigestWithSide(ctx, "digest", paths, o)
}

// runWorkers runs fn on n goroutines and returns the first error, cancelling
// the context passed to the other workers as soon as any of them fails.
func runWorkers(ctx context.Context, n int, fn func(ctx context.Context, w int) error) error {
	ctx, cancel := context.WithCancelCause(ctx)
	defer cancel(nil)
	var wg sync.WaitGroup
	for w := range n {
		wg.Go(func() {
			if err := fn(ctx, w); err != nil {
				cancel(err)
			}
		})
	}
	wg.Wait()
	return context.Cause(ctx)
}

// forEachTask runs fn for every chunk task using up to o.threads workers that
// pull tasks from a shared queue. newWorker is called once per worker to
// create its per-task function.
func forEachTask(ctx context.Context, tasks []chunkTask, o options, newWorker func(w int) func(ctx context.Context, t chunkTask) error) (int, error) {
	workers := min(max(o.threads, 1), max(len(tasks), 1))
	var nextTask atomic.Int64
	err := runWorkers(ctx, workers, func(ctx context.Context, w int) error {
		run := newWorker(w)
		for ctx.Err() == nil {
			idx := int(nextTask.Add(1) - 1)
			if idx >= len(tasks) {
				return nil
			}
			if err := run(ctx, tasks[idx]); err != nil {
				return err
			}
		}
		return ctx.Err()
	})
	return workers, err
}

func computeDigestWithSide(ctx context.Context, side string, paths []string, o options) (*Digest, error) {
	files, prog, err := openInputFiles(paths)
	if err != nil {
		return nil, err
	}
	defer closeInputFiles(files)

	var totalSize int64
	inputs := make([]InputInfo, len(files))
	for i, inf := range files {
		abs, absErr := filepath.Abs(inf.path)
		if absErr != nil {
			abs = inf.path
		}
		inputs[i] = InputInfo{Path: abs, Size: inf.size}
		totalSize += inf.size
	}

	tasks := buildChunkTasks(files, o.chunkSize)
	var bytesRead atomic.Int64
	// Pass 2 re-reads the same files, so keep them in the page cache.
	dropPages := o.diffBuckets == 0
	var mu sync.Mutex
	var perWorker []*workerAcc
	_, err = forEachTask(ctx, tasks, o, func(int) func(context.Context, chunkTask) error {
		acc := newWorkerAcc(o.numBuckets, o.perQuery, o.maxContigs)
		mu.Lock()
		perWorker = append(perWorker, acc)
		mu.Unlock()
		scanner := newChunkScanner(o.readBufSize, &bytesRead, o.normalizeCRLF)
		return func(ctx context.Context, t chunkTask) error {
			inf := files[t.fileIdx]
			if err := scanner.scan(ctx, inf, t.start, t.end, acc.addRecord(o)); err != nil {
				return fmt.Errorf("%s: %w", inf.path, err)
			}
			if dropPages {
				adviseDontNeed(inf.file, t.start, t.end-t.start)
			}
			if o.progress != nil {
				o.progress(Progress{Side: side, BytesRead: bytesRead.Load(), TotalBytes: totalSize})
			}
			return nil
		}
	})
	if err != nil {
		return nil, err
	}
	return reduceWorkerDigest(prog, inputs, perWorker, o), nil
}

// addRecord returns the per-record callback that hashes rec into w.
func (w *workerAcc) addRecord(o options) func(rec []byte) error {
	return func(rec []byte) error {
		_, qryID, bucket, err := extractRefQueryAndBucket(rec, o.numBuckets)
		if err != nil {
			return err
		}
		var h [4]uint64
		if o.canonicalAlignments {
			h = hashRecordCanonical(rec)
		} else {
			h = hashBytes256(rec)
		}
		recLen := uint64(len(rec))
		w.buckets[bucket].add(recLen, h)
		w.xor[0] ^= h[0]
		w.xor[1] ^= h[1]
		w.xor[2] ^= h[2]
		w.xor[3] ^= h[3]
		if w.perQuery != nil {
			w.addContig(qryID, recLen, h[0])
		}
		return nil
	}
}

func reduceWorkerDigest(prog delta.Program, inputs []InputInfo, perWorker []*workerAcc, o options) *Digest {
	d := &Digest{
		Version:             DigestVersion,
		Program:             prog,
		Hash:                HashAlgorithm,
		CanonicalAlignments: o.canonicalAlignments,
		NormalizeCRLF:       o.normalizeCRLF,
		Inputs:              inputs,
		NumBuckets:          o.numBuckets,
		buckets:             make([]BucketAcc, o.numBuckets),
	}
	if o.perQuery {
		d.PerQuery = make(map[string]ContigSummary)
	}
	// Every worker has complete counts for the queries retained at its own
	// level, so all workers have complete counts at the highest level.
	for _, w := range perWorker {
		d.PerQueryLevel = max(d.PerQueryLevel, w.level)
	}
	for _, w := range perWorker {
		for i := range o.numBuckets {
			d.buckets[i].merge(w.buckets[i])
		}
		for i := range 4 {
			d.xor[i] ^= w.xor[i]
		}
		for q, cs := range w.perQuery {
			if !keepQuery(queryHash([]byte(q)), d.PerQueryLevel) {
				continue
			}
			cur := d.PerQuery[q]
			cur.merge(cs)
			d.PerQuery[q] = cur
		}
	}
	if d.PerQuery != nil {
		d.PerQueryLevel = capPerQuery(d.PerQuery, d.PerQueryLevel, o.maxContigs)
	}
	for _, b := range d.buckets {
		d.TotalRecords += b.Count
		d.TotalBytes += b.Bytes
		for i := range 4 {
			d.sum[i] += b.Sum[i]
		}
	}
	d.finalizeEncoding()
	return d
}

// Source identifies one side of a [Compare] invocation: either a list of
// .delta file paths or a precomputed [Digest].
type Source struct {
	Paths  []string
	Digest *Digest
}

// FileSource constructs a [Source] from one or more .delta file paths.
func FileSource(paths ...string) Source {
	return Source{Paths: paths}
}

// DigestSource constructs a [Source] from a precomputed [Digest].
func DigestSource(d *Digest) Source {
	return Source{Digest: d}
}

// BucketDiff summarizes a differing sub-bucket from Pass 1.
type BucketDiff struct {
	Bucket     int    `json:"bucket"`
	CountLeft  uint64 `json:"count_left"`
	CountRight uint64 `json:"count_right"`
	BytesLeft  uint64 `json:"bytes_left"`
	BytesRight uint64 `json:"bytes_right"`
}

// ContigDiffKind classifies a per-query-contig mismatch.
type ContigDiffKind string

const (
	ContigMissingRight  ContigDiffKind = "MISSING_RIGHT"
	ContigMissingLeft   ContigDiffKind = "MISSING_LEFT"
	ContigCountMismatch ContigDiffKind = "COUNT_MISMATCH"
	ContigBodyMismatch  ContigDiffKind = "BODY_MISMATCH"
)

// ContigDiff summarizes a per-query-contig mismatch found in Pass 1 when
// [WithPerQuery] is enabled.
type ContigDiff struct {
	Query      string         `json:"query"`
	Kind       ContigDiffKind `json:"kind"`
	CountLeft  uint64         `json:"count_left"`
	CountRight uint64         `json:"count_right"`
}

// DiffKind classifies an exact Pass 2 record-level difference.
type DiffKind string

const (
	DiffOnlyInLeft     DiffKind = "ONLY_IN_LEFT"
	DiffOnlyInRight    DiffKind = "ONLY_IN_RIGHT"
	DiffDuplicateLeft  DiffKind = "DUPLICATE_LEFT"
	DiffDuplicateRight DiffKind = "DUPLICATE_RIGHT"
	DiffBody           DiffKind = "BODY_DIFF"
)

// RecordDiff describes an exact record-level difference extracted in Pass 2.
type RecordDiff struct {
	Kind       DiffKind `json:"kind"`
	Bucket     int      `json:"bucket"`
	Reference  string   `json:"reference"`
	Query      string   `json:"query"`
	CountLeft  int      `json:"count_left"`
	CountRight int      `json:"count_right"`
	Detail     string   `json:"detail,omitempty"`
}

// CompareResult holds the Pass 1 digest comparison and optional Pass 2 exact
// record diffs.
//
// Left and Right summarize each side; LeftDigest and RightDigest hold the
// complete digests, which can be large (bucket accumulators and per-query
// maps), so callers that serialize the result may want to clear them.
type CompareResult struct {
	Match            bool          `json:"match"`
	Left             DigestSummary `json:"left"`
	Right            DigestSummary `json:"right"`
	DifferingBuckets []BucketDiff  `json:"differing_buckets,omitempty"`
	// PerQueryLevel is the sampling level at which ContigDiffs were computed
	// (see [Digest.PerQueryLevel]); 0 means every query was compared.
	PerQueryLevel int          `json:"per_query_level,omitempty"`
	ContigDiffs   []ContigDiff `json:"contig_diffs,omitempty"`
	RecordDiffs   []RecordDiff `json:"record_diffs,omitempty"`
	LeftDigest    *Digest      `json:"left_digest,omitempty"`
	RightDigest   *Digest      `json:"right_digest,omitempty"`
}

// String returns a human-readable summary of the multiset comparison.
func (r *CompareResult) String() string {
	var sb strings.Builder
	status := "MISMATCH"
	if r.Match {
		status = "MATCH"
	}
	fmt.Fprintf(&sb, "status: %s (%s, canonical_alignments=%t)\n",
		status, r.Left.Program, r.Left.CanonicalAlignments)
	fmt.Fprintf(&sb, "left:  records=%d bytes=%d sum=%s\n",
		r.Left.TotalRecords, r.Left.TotalBytes, r.Left.SumHex)
	fmt.Fprintf(&sb, "right: records=%d bytes=%d sum=%s",
		r.Right.TotalRecords, r.Right.TotalBytes, r.Right.SumHex)
	if r.Match {
		return sb.String()
	}
	fmt.Fprintf(&sb, "\ndiffering_buckets: %d / %d", len(r.DifferingBuckets), r.Left.NumBuckets)
	for i, bd := range r.DifferingBuckets {
		if i >= 10 {
			fmt.Fprintf(&sb, "\n  ... (%d more differing buckets)", len(r.DifferingBuckets)-10)
			break
		}
		fmt.Fprintf(&sb, "\n  bucket=%d count=(%d vs %d) bytes=(%d vs %d)",
			bd.Bucket, bd.CountLeft, bd.CountRight, bd.BytesLeft, bd.BytesRight)
	}
	if len(r.ContigDiffs) > 0 {
		fmt.Fprintf(&sb, "\nper_query_diffs (%d):", len(r.ContigDiffs))
		if r.PerQueryLevel > 0 {
			fmt.Fprintf(&sb, " (sampled: queries in 1/2^%d of the hash space)", r.PerQueryLevel)
		}
		for i, cd := range r.ContigDiffs {
			if i >= 20 {
				fmt.Fprintf(&sb, "\n  ... (%d more contig diffs)", len(r.ContigDiffs)-20)
				break
			}
			fmt.Fprintf(&sb, "\n  %s\t%s\tleft=%d\tright=%d", cd.Kind, cd.Query, cd.CountLeft, cd.CountRight)
		}
	}
	if len(r.RecordDiffs) > 0 {
		fmt.Fprintf(&sb, "\npass2_record_diffs (%d):", len(r.RecordDiffs))
		for _, rd := range r.RecordDiffs {
			fmt.Fprintf(&sb, "\n  %s bucket=%d ref=%s qry=%s count=(%d vs %d)",
				rd.Kind, rd.Bucket, rd.Reference, rd.Query, rd.CountLeft, rd.CountRight)
			if rd.Detail != "" {
				fmt.Fprintf(&sb, "\n%s", rd.Detail)
			}
		}
	}
	return sb.String()
}

// Compare compares two .delta datasets (each given as file paths or a saved
// [Digest]).
//
// When either side is a saved digest, the settings that determine its hashes
// (bucket count, canonical alignments, CRLF normalization) and whether it has a
// per-query summary are taken from that digest, overriding the corresponding
// options, so that the other side is hashed the same way. Two saved digests
// with conflicting settings are an error.
func Compare(ctx context.Context, left, right Source, opts ...Option) (*CompareResult, error) {
	o, err := resolveOptions(opts)
	if err != nil {
		return nil, err
	}
	if err := applySourceDigests(&o, left, right); err != nil {
		return nil, err
	}
	dL, err := resolveSourceDigest(ctx, "left", left, o)
	if err != nil {
		return nil, err
	}
	dR, err := resolveSourceDigest(ctx, "right", right, o)
	if err != nil {
		return nil, err
	}
	if err := checkDigestCompatibility(dL, dR); err != nil {
		return nil, err
	}

	res := &CompareResult{
		Match:       dL.Equal(dR),
		Left:        dL.Summary(),
		Right:       dR.Summary(),
		LeftDigest:  dL,
		RightDigest: dR,
	}
	if res.Match {
		return res, nil
	}

	res.DifferingBuckets = diffBuckets(dL, dR)
	if dL.PerQuery != nil && dR.PerQuery != nil {
		res.PerQueryLevel = max(dL.PerQueryLevel, dR.PerQueryLevel)
		res.ContigDiffs = diffPerQuery(dL.PerQuery, dR.PerQuery, res.PerQueryLevel)
	}
	if o.diffBuckets > 0 && len(res.DifferingBuckets) > 0 {
		k := min(o.diffBuckets, len(res.DifferingBuckets))
		targetBuckets := make(map[int]struct{}, k)
		for i := range k {
			targetBuckets[res.DifferingBuckets[i].Bucket] = struct{}{}
		}
		if res.RecordDiffs, err = runPass2Diff(ctx, left.Paths, right.Paths, targetBuckets, o); err != nil {
			return nil, err
		}
	}
	return res, nil
}

// applySourceDigests validates the sources against o and adopts the hashing
// settings of any saved digest.
func applySourceDigests(o *options, left, right Source) error {
	if o.diffBuckets > 0 && (left.Digest != nil || right.Digest != nil) {
		return fmt.Errorf("multiset: Pass 2 diffs (%d buckets requested) need .delta files on both sides, not a saved digest", o.diffBuckets)
	}
	switch {
	case left.Digest != nil && right.Digest != nil:
		if err := checkDigestCompatibility(left.Digest, right.Digest); err != nil {
			return err
		}
		adoptDigestSettings(o, left.Digest)
	case left.Digest != nil:
		adoptDigestSettings(o, left.Digest)
	case right.Digest != nil:
		adoptDigestSettings(o, right.Digest)
	}
	return nil
}

// adoptDigestSettings makes o hash records the same way as d.
func adoptDigestSettings(o *options, d *Digest) {
	o.numBuckets = d.NumBuckets
	o.canonicalAlignments = d.CanonicalAlignments
	o.normalizeCRLF = d.NormalizeCRLF
	o.perQuery = d.PerQuery != nil
}

func resolveSourceDigest(ctx context.Context, side string, src Source, o options) (*Digest, error) {
	if src.Digest != nil {
		return src.Digest, nil
	}
	if len(src.Paths) == 0 {
		return nil, fmt.Errorf("multiset: %s source has neither paths nor digest", side)
	}
	return computeDigestWithSide(ctx, side, src.Paths, o)
}

func checkDigestCompatibility(a, b *Digest) error {
	if a.Program != b.Program {
		return fmt.Errorf("multiset: mismatched programs %s vs %s", a.Program, b.Program)
	}
	if a.NumBuckets != b.NumBuckets {
		return fmt.Errorf("multiset: mismatched bucket counts %d vs %d", a.NumBuckets, b.NumBuckets)
	}
	if a.CanonicalAlignments != b.CanonicalAlignments {
		return fmt.Errorf("multiset: mismatched canonical_alignments %t vs %t", a.CanonicalAlignments, b.CanonicalAlignments)
	}
	if a.NormalizeCRLF != b.NormalizeCRLF {
		return fmt.Errorf("multiset: mismatched normalize_crlf %t vs %t", a.NormalizeCRLF, b.NormalizeCRLF)
	}
	return nil
}

func diffBuckets(a, b *Digest) []BucketDiff {
	var diffs []BucketDiff
	for i := range a.buckets {
		if a.buckets[i] != b.buckets[i] {
			diffs = append(diffs, BucketDiff{
				Bucket:     i,
				CountLeft:  a.buckets[i].Count,
				CountRight: b.buckets[i].Count,
				BytesLeft:  a.buckets[i].Bytes,
				BytesRight: b.buckets[i].Bytes,
			})
		}
	}
	return diffs
}

// diffPerQuery compares the queries retained at the given sampling level on
// both sides.
func diffPerQuery(left, right map[string]ContigSummary, level int) []ContigDiff {
	keep := func(q string) bool { return keepQuery(queryHash([]byte(q)), level) }
	var diffs []ContigDiff
	for q, l := range left {
		if !keep(q) {
			continue
		}
		r, ok := right[q]
		if !ok {
			diffs = append(diffs, ContigDiff{Query: q, Kind: ContigMissingRight, CountLeft: l.Count})
			continue
		}
		if l.Count != r.Count {
			diffs = append(diffs, ContigDiff{Query: q, Kind: ContigCountMismatch, CountLeft: l.Count, CountRight: r.Count})
		} else if l.Sum64 != r.Sum64 || l.Bytes != r.Bytes {
			diffs = append(diffs, ContigDiff{Query: q, Kind: ContigBodyMismatch, CountLeft: l.Count, CountRight: r.Count})
		}
	}
	for q, r := range right {
		if !keep(q) {
			continue
		}
		if _, ok := left[q]; !ok {
			diffs = append(diffs, ContigDiff{Query: q, Kind: ContigMissingLeft, CountRight: r.Count})
		}
	}
	slices.SortFunc(diffs, func(a, b ContigDiff) int {
		return cmp.Compare(a.Query, b.Query)
	})
	return diffs
}

type bucketRecKey struct {
	bucket int
	ref    string
	qry    string
}

type extractedRecord struct {
	key  bucketRecKey
	body string
}

func runPass2Diff(ctx context.Context, leftPaths, rightPaths []string, targets map[int]struct{}, o options) ([]RecordDiff, error) {
	leftRecs, err := extractBucketRecords(ctx, leftPaths, targets, o)
	if err != nil {
		return nil, err
	}
	rightRecs, err := extractBucketRecords(ctx, rightPaths, targets, o)
	if err != nil {
		return nil, err
	}
	return diffExtractedGroups(leftRecs, rightRecs, o), nil
}

func extractBucketRecords(ctx context.Context, paths []string, targets map[int]struct{}, o options) (map[bucketRecKey][]string, error) {
	files, _, err := openInputFiles(paths)
	if err != nil {
		return nil, err
	}
	defer closeInputFiles(files)

	tasks := buildChunkTasks(files, o.chunkSize)
	var mu sync.Mutex
	var perWorker []*[]extractedRecord
	_, err = forEachTask(ctx, tasks, o, func(int) func(context.Context, chunkTask) error {
		out := new([]extractedRecord)
		mu.Lock()
		perWorker = append(perWorker, out)
		mu.Unlock()
		scanner := newChunkScanner(o.readBufSize, nil, o.normalizeCRLF)
		collect := func(rec []byte) error {
			refID, qryID, bucket, err := extractRefQueryAndBucket(rec, o.numBuckets)
			if err != nil {
				return err
			}
			if _, ok := targets[bucket]; !ok {
				return nil
			}
			*out = append(*out, extractedRecord{
				key:  bucketRecKey{bucket: bucket, ref: string(refID), qry: string(qryID)},
				body: string(rec),
			})
			return nil
		}
		return func(ctx context.Context, t chunkTask) error {
			inf := files[t.fileIdx]
			if err := scanner.scan(ctx, inf, t.start, t.end, collect); err != nil {
				return fmt.Errorf("%s: %w", inf.path, err)
			}
			return nil
		}
	})
	if err != nil {
		return nil, err
	}

	grouped := make(map[bucketRecKey][]string)
	for _, list := range perWorker {
		for _, er := range *list {
			grouped[er.key] = append(grouped[er.key], er.body)
		}
	}
	return grouped, nil
}

func diffExtractedGroups(left, right map[bucketRecKey][]string, o options) []RecordDiff {
	keys := collectSortedKeys(left, right)
	var diffs []RecordDiff
	limit := o.maxDiffs
	for _, k := range keys {
		if limit > 0 && len(diffs) >= limit {
			break
		}
		lList := left[k]
		rList := right[k]
		if len(lList) == len(rList) && len(lList) == 1 {
			if recordsEqual(lList[0], rList[0], o.canonicalAlignments) {
				continue
			}
			diffs = append(diffs, RecordDiff{
				Kind:       DiffBody,
				Bucket:     k.bucket,
				Reference:  k.ref,
				Query:      k.qry,
				CountLeft:  1,
				CountRight: 1,
				Detail:     formatLineDiff(lList[0], rList[0]),
			})
			continue
		}
		if rd, ok := classifyCountDiff(k, lList, rList, o.canonicalAlignments); ok {
			diffs = append(diffs, rd)
		}
	}
	return diffs
}

func recordsEqual(a, b string, canonical bool) bool {
	if a == b {
		return true
	}
	if !canonical {
		return false
	}
	return hashRecordCanonical([]byte(a)) == hashRecordCanonical([]byte(b))
}

func classifyCountDiff(k bucketRecKey, lList, rList []string, canonical bool) (RecordDiff, bool) {
	switch {
	case len(lList) > 0 && len(rList) == 0:
		return RecordDiff{Kind: DiffOnlyInLeft, Bucket: k.bucket, Reference: k.ref, Query: k.qry, CountLeft: len(lList)}, true
	case len(rList) > 0 && len(lList) == 0:
		return RecordDiff{Kind: DiffOnlyInRight, Bucket: k.bucket, Reference: k.ref, Query: k.qry, CountRight: len(rList)}, true
	case len(lList) > len(rList):
		return RecordDiff{Kind: DiffDuplicateLeft, Bucket: k.bucket, Reference: k.ref, Query: k.qry, CountLeft: len(lList), CountRight: len(rList)}, true
	case len(rList) > len(lList):
		return RecordDiff{Kind: DiffDuplicateRight, Bucket: k.bucket, Reference: k.ref, Query: k.qry, CountLeft: len(lList), CountRight: len(rList)}, true
	default:
		// Equal multiplicity > 1: compare sorted multiset of record bodies.
		ls := slices.Clone(lList)
		rs := slices.Clone(rList)
		if canonical {
			sortByCanonicalHash(ls)
			sortByCanonicalHash(rs)
		} else {
			slices.Sort(ls)
			slices.Sort(rs)
		}
		for i := range ls {
			if !recordsEqual(ls[i], rs[i], canonical) {
				return RecordDiff{
					Kind: DiffBody, Bucket: k.bucket, Reference: k.ref, Query: k.qry,
					CountLeft: len(lList), CountRight: len(rList),
					Detail: formatLineDiff(ls[i], rs[i]),
				}, true
			}
		}
		return RecordDiff{}, false
	}
}

func sortByCanonicalHash(list []string) {
	slices.SortFunc(list, func(a, b string) int {
		ha := hashRecordCanonical([]byte(a))
		hb := hashRecordCanonical([]byte(b))
		for i := range 4 {
			if c := cmp.Compare(ha[i], hb[i]); c != 0 {
				return c
			}
		}
		return cmp.Compare(a, b)
	})
}

func collectSortedKeys(left, right map[bucketRecKey][]string) []bucketRecKey {
	seen := make(map[bucketRecKey]struct{}, len(left)+len(right))
	for k := range left {
		seen[k] = struct{}{}
	}
	for k := range right {
		seen[k] = struct{}{}
	}
	keys := make([]bucketRecKey, 0, len(seen))
	for k := range seen {
		keys = append(keys, k)
	}
	slices.SortFunc(keys, func(a, b bucketRecKey) int {
		if c := cmp.Compare(a.bucket, b.bucket); c != 0 {
			return c
		}
		if c := cmp.Compare(a.ref, b.ref); c != 0 {
			return c
		}
		return cmp.Compare(a.qry, b.qry)
	})
	return keys
}

func formatLineDiff(a, b string) string {
	la := strings.Split(strings.TrimSuffix(a, "\n"), "\n")
	lb := strings.Split(strings.TrimSuffix(b, "\n"), "\n")
	var sb strings.Builder
	maxLines := max(len(la), len(lb))
	emitted := 0
	for i := range maxLines {
		var sa, sbLine string
		if i < len(la) {
			sa = la[i]
		}
		if i < len(lb) {
			sbLine = lb[i]
		}
		if sa == sbLine {
			continue
		}
		if i < len(la) {
			fmt.Fprintf(&sb, "    - %s\n", sa)
		}
		if i < len(lb) {
			fmt.Fprintf(&sb, "    + %s\n", sbLine)
		}
		emitted++
		if emitted >= 8 {
			sb.WriteString("    ... (truncated)\n")
			break
		}
	}
	return strings.TrimSuffix(sb.String(), "\n")
}
