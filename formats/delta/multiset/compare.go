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

// WithMaxContigs caps the number of distinct query contigs tracked per worker
// when [WithPerQuery] is enabled (0 means unlimited).
func WithMaxContigs(n int) Option {
	return func(o *options) { o.maxContigs = max(n, 0) }
}

// WithDiffBuckets enables Pass 2 exact record diffing across up to k differing
// buckets on mismatch.
func WithDiffBuckets(k int) Option {
	return func(o *options) { o.diffBuckets = max(k, 0) }
}

// WithMaxDiffs caps the number of exact record diffs collected in Pass 2.
func WithMaxDiffs(m int) Option {
	return func(o *options) { o.maxDiffs = max(m, 0) }
}

// WithProgress registers a callback invoked periodically with byte progress.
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
	buckets  []BucketAcc
	xor      [4]uint64
	perQuery map[string]ContigSummary
}

func newWorkerAcc(numBuckets int, perQuery bool) *workerAcc {
	w := &workerAcc{
		buckets: make([]BucketAcc, numBuckets),
	}
	if perQuery {
		w.perQuery = make(map[string]ContigSummary)
	}
	return w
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
	workers := min(max(o.threads, 1), max(len(tasks), 1))
	perWorker := make([]*workerAcc, workers)
	for i := range perWorker {
		perWorker[i] = newWorkerAcc(o.numBuckets, o.perQuery)
	}

	var bytesRead atomic.Int64
	var nextTask atomic.Int64
	var firstErr error
	var errOnce sync.Once

	var wg sync.WaitGroup
	for w := range workers {
		wg.Go(func() {
			runDigestWorker(ctx, side, totalSize, files, tasks, &nextTask, &bytesRead, perWorker[w], o, &firstErr, &errOnce)
		})
	}
	wg.Wait()
	if err := ctx.Err(); err != nil {
		return nil, err
	}
	if firstErr != nil {
		return nil, firstErr
	}

	d := reduceWorkerDigest(prog, inputs, perWorker, o)
	return d, nil
}

func runDigestWorker(
	ctx context.Context,
	side string,
	totalSize int64,
	files []inputFile,
	tasks []chunkTask,
	nextTask *atomic.Int64,
	bytesRead *atomic.Int64,
	acc *workerAcc,
	o options,
	firstErr *error,
	errOnce *sync.Once,
) {
	var crlfBuf []byte
	for ctx.Err() == nil {
		idx := int(nextTask.Add(1) - 1)
		if idx >= len(tasks) {
			break
		}
		t := tasks[idx]
		inf := files[t.fileIdx]
		err := scanChunk(ctx, inf, t.start, t.end, o.readBufSize, bytesRead, func(rec []byte) error {
			if o.normalizeCRLF {
				rec = normalizeCRLFBytes(rec, crlfBuf[:0])
				crlfBuf = rec[:0]
			}
			_, qryID, bucket, err := extractRefQueryAndBucket(rec, o.numBuckets)
			if err != nil {
				return err
			}
			var h [4]uint64
			if o.canonicalAlignments {
				if h, err = hashRecordCanonical(rec); err != nil {
					return err
				}
			} else {
				h = hashBytes256(rec)
			}
			recLen := uint64(len(rec))
			acc.buckets[bucket].add(recLen, h)
			acc.xor[0] ^= h[0]
			acc.xor[1] ^= h[1]
			acc.xor[2] ^= h[2]
			acc.xor[3] ^= h[3]
			if o.perQuery {
				addContigSummary(acc.perQuery, qryID, recLen, h[0], o.maxContigs)
			}
			return nil
		})
		if err != nil {
			errOnce.Do(func() { *firstErr = fmt.Errorf("%s: %w", inf.path, err) })
			return
		}
		adviseDontNeed(inf.file, t.start, t.end-t.start)
		if o.progress != nil {
			o.progress(Progress{Side: side, BytesRead: bytesRead.Load(), TotalBytes: totalSize})
		}
	}
}

func addContigSummary(m map[string]ContigSummary, qryID []byte, recLen, h0 uint64, maxContigs int) {
	if cs, ok := m[string(qryID)]; ok {
		cs.add(recLen, h0)
		m[string(qryID)] = cs
		return
	}
	if maxContigs > 0 && len(m) >= maxContigs {
		return
	}
	m[string(qryID)] = ContigSummary{Count: 1, Bytes: recLen, Sum64: h0}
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
	for _, w := range perWorker {
		for i := range o.numBuckets {
			d.buckets[i].merge(w.buckets[i])
		}
		for i := range 4 {
			d.xor[i] ^= w.xor[i]
		}
		for q, cs := range w.perQuery {
			cur := d.PerQuery[q]
			cur.merge(cs)
			d.PerQuery[q] = cur
		}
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

// ContigDiff summarizes a per-query-contig mismatch found in Pass 1 when
// [WithPerQuery] is enabled.
type ContigDiff struct {
	Query      string `json:"query"`
	Kind       string `json:"kind"` // MISSING_RIGHT, MISSING_LEFT, COUNT_MISMATCH, BODY_MISMATCH
	CountLeft  uint64 `json:"count_left"`
	CountRight uint64 `json:"count_right"`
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
type CompareResult struct {
	Match            bool         `json:"match"`
	Left             *Digest      `json:"left"`
	Right            *Digest      `json:"right"`
	DifferingBuckets []BucketDiff `json:"differing_buckets,omitempty"`
	ContigDiffs      []ContigDiff `json:"contig_diffs,omitempty"`
	RecordDiffs      []RecordDiff `json:"record_diffs,omitempty"`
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
func Compare(ctx context.Context, left, right Source, opts ...Option) (*CompareResult, error) {
	o, err := resolveOptions(opts)
	if err != nil {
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
		Match: dL.Equal(dR),
		Left:  dL,
		Right: dR,
	}
	if res.Match {
		return res, nil
	}

	res.DifferingBuckets = diffBuckets(dL, dR)
	if dL.PerQuery != nil && dR.PerQuery != nil {
		res.ContigDiffs = diffPerQuery(dL.PerQuery, dR.PerQuery)
	}
	if o.diffBuckets > 0 && len(left.Paths) > 0 && len(right.Paths) > 0 && len(res.DifferingBuckets) > 0 {
		k := min(o.diffBuckets, len(res.DifferingBuckets))
		targetBuckets := make(map[int]struct{}, k)
		for i := range k {
			targetBuckets[res.DifferingBuckets[i].Bucket] = struct{}{}
		}
		diffs, err := runPass2Diff(ctx, left.Paths, right.Paths, targetBuckets, o)
		if err != nil {
			return nil, err
		}
		res.RecordDiffs = diffs
	}
	return res, nil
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

func diffPerQuery(left, right map[string]ContigSummary) []ContigDiff {
	var diffs []ContigDiff
	for q, l := range left {
		r, ok := right[q]
		if !ok {
			diffs = append(diffs, ContigDiff{Query: q, Kind: "MISSING_RIGHT", CountLeft: l.Count})
			continue
		}
		if l.Count != r.Count {
			diffs = append(diffs, ContigDiff{Query: q, Kind: "COUNT_MISMATCH", CountLeft: l.Count, CountRight: r.Count})
		} else if l.Sum64 != r.Sum64 || l.Bytes != r.Bytes {
			diffs = append(diffs, ContigDiff{Query: q, Kind: "BODY_MISMATCH", CountLeft: l.Count, CountRight: r.Count})
		}
	}
	for q, r := range right {
		if _, ok := left[q]; !ok {
			diffs = append(diffs, ContigDiff{Query: q, Kind: "MISSING_LEFT", CountRight: r.Count})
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
	workers := min(max(o.threads, 1), max(len(tasks), 1))
	perWorker := make([][]extractedRecord, workers)
	var nextTask atomic.Int64
	var firstErr error
	var errOnce sync.Once

	var wg sync.WaitGroup
	for w := range workers {
		wg.Go(func() {
			perWorker[w] = runExtractWorker(ctx, files, tasks, &nextTask, targets, o, &firstErr, &errOnce)
		})
	}
	wg.Wait()
	if err := ctx.Err(); err != nil {
		return nil, err
	}
	if firstErr != nil {
		return nil, firstErr
	}

	grouped := make(map[bucketRecKey][]string)
	for _, list := range perWorker {
		for _, er := range list {
			grouped[er.key] = append(grouped[er.key], er.body)
		}
	}
	return grouped, nil
}

func runExtractWorker(
	ctx context.Context,
	files []inputFile,
	tasks []chunkTask,
	nextTask *atomic.Int64,
	targets map[int]struct{},
	o options,
	firstErr *error,
	errOnce *sync.Once,
) []extractedRecord {
	var out []extractedRecord
	var crlfBuf []byte
	for ctx.Err() == nil {
		idx := int(nextTask.Add(1) - 1)
		if idx >= len(tasks) {
			break
		}
		t := tasks[idx]
		inf := files[t.fileIdx]
		err := scanChunk(ctx, inf, t.start, t.end, o.readBufSize, nil, func(rec []byte) error {
			if o.normalizeCRLF {
				rec = normalizeCRLFBytes(rec, crlfBuf[:0])
				crlfBuf = rec[:0]
			}
			refID, qryID, bucket, err := extractRefQueryAndBucket(rec, o.numBuckets)
			if err != nil {
				return err
			}
			if _, ok := targets[bucket]; !ok {
				return nil
			}
			out = append(out, extractedRecord{
				key:  bucketRecKey{bucket: bucket, ref: string(refID), qry: string(qryID)},
				body: string(rec),
			})
			return nil
		})
		if err != nil {
			errOnce.Do(func() { *firstErr = err })
			return out
		}
	}
	return out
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
	ha, errA := hashRecordCanonical([]byte(a))
	hb, errB := hashRecordCanonical([]byte(b))
	return errA == nil && errB == nil && ha == hb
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
		slices.Sort(ls)
		slices.Sort(rs)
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
