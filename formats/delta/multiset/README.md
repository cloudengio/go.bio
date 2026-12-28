# Package [cloudeng.io/bio/formats/delta/multiset](https://pkg.go.dev/cloudeng.io/bio/formats/delta/multiset?tab=doc)

```go
import cloudeng.io/bio/formats/delta/multiset
```

Package multiset implements a parallel, O(1)-memory streaming multiset-hash
comparator and digest generator for large MUMmer .delta files.

Exploiting the .delta framing invariant that every record after the two-line
file header begins with '>' at a line start, large files are split into
disjoint byte-range chunks and hashed in parallel via io.ReaderAt (pread)
into a 256-bit additive multiset hash (BLAKE3-256 summed mod 2^64 across
four lanes) partitioned into power-of-two sub-buckets.

When two datasets differ, differing sub-buckets localize the discrepancy in
Pass 1, optional per-query contig summaries identify missing or duplicated
queries, and an optional bounded Pass 2 re-scan extracts only the differing
buckets to report exact record-level diffs (ONLY_IN_LEFT, ONLY_IN_RIGHT,
DUPLICATE_LEFT, DUPLICATE_RIGHT, and BODY_DIFF).

## Constants
### DefaultChunkSize, DefaultReadBufferSize
```go
const (
	// DefaultChunkSize is the default byte-range chunk size (64 MiB) used to
	// split large .delta files across worker goroutines.
	DefaultChunkSize = 64 << 20
	// DefaultReadBufferSize is the default per-worker pread buffer size (4 MiB).
	DefaultReadBufferSize = 4 << 20
)
```

### DefaultBuckets, DefaultMaxDiffs
```go
const (
	// DefaultBuckets is the default power-of-two sub-bucket count for Pass 1
	// localization.
	DefaultBuckets = 4096
	// DefaultMaxDiffs is the default cap on Pass 2 exact record diffs.
	DefaultMaxDiffs = 50
)
```

### DigestVersion, HashAlgorithm
```go
const (
	// DigestVersion is the schema version written to .digest.json files.
	DigestVersion = 1
	// HashAlgorithm identifies the 256-bit additive multiset hash.
	HashAlgorithm = "blake3-256-lthash4x64"
)
```



## Functions
### Func WriteDigest
```go
func WriteDigest(w io.Writer, d *Digest) error
```
WriteDigest writes d as formatted JSON to w.



## Types
### Type BucketAcc
```go
type BucketAcc struct {
	Count uint64
	Bytes uint64
	Sum   [4]uint64
}
```
BucketAcc accumulates count, byte size, and 4x64-bit wrapping sums for a
sub-bucket of .delta records.


### Type BucketDiff
```go
type BucketDiff struct {
	Bucket     int    `json:"bucket"`
	CountLeft  uint64 `json:"count_left"`
	CountRight uint64 `json:"count_right"`
	BytesLeft  uint64 `json:"bytes_left"`
	BytesRight uint64 `json:"bytes_right"`
}
```
BucketDiff summarizes a differing sub-bucket from Pass 1.


### Type CompareResult
```go
type CompareResult struct {
	Match            bool         `json:"match"`
	Left             *Digest      `json:"left"`
	Right            *Digest      `json:"right"`
	DifferingBuckets []BucketDiff `json:"differing_buckets,omitempty"`
	ContigDiffs      []ContigDiff `json:"contig_diffs,omitempty"`
	RecordDiffs      []RecordDiff `json:"record_diffs,omitempty"`
}
```
CompareResult holds the Pass 1 digest comparison and optional Pass 2 exact
record diffs.

### Functions

```go
func Compare(ctx context.Context, left, right Source, opts ...Option) (*CompareResult, error)
```
Compare compares two .delta datasets (each given as file paths or a saved
[Digest]).



### Methods

```go
func (r *CompareResult) String() string
```
String returns a human-readable summary of the multiset comparison.




### Type ContigDiff
```go
type ContigDiff struct {
	Query      string `json:"query"`
	Kind       string `json:"kind"` // MISSING_RIGHT, MISSING_LEFT, COUNT_MISMATCH, BODY_MISMATCH
	CountLeft  uint64 `json:"count_left"`
	CountRight uint64 `json:"count_right"`
}
```
ContigDiff summarizes a per-query-contig mismatch found in Pass 1 when
[WithPerQuery] is enabled.


### Type ContigSummary
```go
type ContigSummary struct {
	Count uint64 `json:"count"`
	Bytes uint64 `json:"bytes"`
	Sum64 uint64 `json:"sum64"`
}
```
ContigSummary tracks per-query-contig multiplicity and 64-bit additive hash
in Pass 1.


### Type DiffKind
```go
type DiffKind string
```
DiffKind classifies an exact Pass 2 record-level difference.

### Constants
### DiffOnlyInLeft, DiffOnlyInRight, DiffDuplicateLeft, DiffDuplicateRight, DiffBody
```go
const (
	DiffOnlyInLeft     DiffKind = "ONLY_IN_LEFT"
	DiffOnlyInRight    DiffKind = "ONLY_IN_RIGHT"
	DiffDuplicateLeft  DiffKind = "DUPLICATE_LEFT"
	DiffDuplicateRight DiffKind = "DUPLICATE_RIGHT"
	DiffBody           DiffKind = "BODY_DIFF"
)
```




### Type Digest
```go
type Digest struct {
	Version             int                      `json:"version"`
	Program             delta.Program            `json:"program"`
	Hash                string                   `json:"hash"`
	CanonicalAlignments bool                     `json:"canonical_alignments"`
	NormalizeCRLF       bool                     `json:"normalize_crlf,omitempty"`
	Inputs              []InputInfo              `json:"inputs"`
	TotalRecords        uint64                   `json:"total_records"`
	TotalBytes          uint64                   `json:"total_bytes"`
	SumHex              string                   `json:"sum_hex"`
	XorHex              string                   `json:"xor_hex"`
	NumBuckets          int                      `json:"num_buckets"`
	BucketsB64          string                   `json:"buckets_b64"`
	PerQuery            map[string]ContigSummary `json:"per_query,omitempty"`
	// contains filtered or unexported fields
}
```
Digest holds the serialized multiset hash and bucket accumulators for a
.delta dataset.

### Functions

```go
func ComputeDigest(ctx context.Context, paths []string, opts ...Option) (*Digest, error)
```
ComputeDigest computes a multiset [Digest] across the given .delta files in
parallel using pread byte-range chunking.


```go
func OpenDigest(path string) (d *Digest, err error)
```
OpenDigest reads a [Digest] from path.


```go
func ReadDigest(r io.Reader) (*Digest, error)
```
ReadDigest decodes and validates a [Digest] from r.



### Methods

```go
func (d *Digest) Buckets() []BucketAcc
```
Buckets returns a copy of the decoded bucket accumulators.


```go
func (d *Digest) Equal(o *Digest) bool
```
Equal reports whether d and o represent the exact same multiset of .delta
records (matching program, total records/bytes, global sum/xor, and every
sub-bucket).




### Type InputInfo
```go
type InputInfo struct {
	Path string `json:"path"`
	Size int64  `json:"size"`
}
```
InputInfo records an input .delta file path and byte size in a [Digest].


### Type Option
```go
type Option func(*options)
```
Option configures [ComputeDigest] and [Compare].

### Functions

```go
func WithBuckets(n int) Option
```
WithBuckets sets the power-of-two sub-bucket count for Pass 1 localization.


```go
func WithCanonicalAlignments(canonical bool) Option
```
WithCanonicalAlignments makes hashing invariant to alignment block order
within each >ref qry record.


```go
func WithChunkSize(bytes int64) Option
```
WithChunkSize sets the byte-range chunk size used to split large .delta
files across workers.


```go
func WithDiffBuckets(k int) Option
```
WithDiffBuckets enables Pass 2 exact record diffing across up to k differing
buckets on mismatch.


```go
func WithMaxContigs(n int) Option
```
WithMaxContigs caps the number of distinct query contigs tracked per worker
when [WithPerQuery] is enabled (0 means unlimited).


```go
func WithMaxDiffs(m int) Option
```
WithMaxDiffs caps the number of exact record diffs collected in Pass 2.


```go
func WithNormalizeCRLF(normalize bool) Option
```
WithNormalizeCRLF strips '\r' before '\n' before hashing.


```go
func WithPerQuery(enabled bool) Option
```
WithPerQuery enables per-query-contig summary tracking in Pass 1.


```go
func WithProgress(fn func(Progress)) Option
```
WithProgress registers a callback invoked periodically with byte progress.


```go
func WithReadBufferSize(bytes int64) Option
```
WithReadBufferSize sets the per-worker pread buffer size in bytes.


```go
func WithThreads(n int) Option
```
WithThreads sets the number of parallel reader/hasher worker goroutines.




### Type Progress
```go
type Progress struct {
	Side       string
	BytesRead  int64
	TotalBytes int64
}
```
Progress reports incremental Pass 1 scanning progress.


### Type RecordDiff
```go
type RecordDiff struct {
	Kind       DiffKind `json:"kind"`
	Bucket     int      `json:"bucket"`
	Reference  string   `json:"reference"`
	Query      string   `json:"query"`
	CountLeft  int      `json:"count_left"`
	CountRight int      `json:"count_right"`
	Detail     string   `json:"detail,omitempty"`
}
```
RecordDiff describes an exact record-level difference extracted in Pass 2.


### Type Source
```go
type Source struct {
	Paths  []string
	Digest *Digest
}
```
Source identifies one side of a [Compare] invocation: either a list of
.delta file paths or a precomputed [Digest].

### Functions

```go
func DigestSource(d *Digest) Source
```
DigestSource constructs a [Source] from a precomputed [Digest].


```go
func FileSource(paths ...string) Source
```
FileSource constructs a [Source] from one or more .delta file paths.







