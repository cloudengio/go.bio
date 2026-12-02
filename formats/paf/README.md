# Package [cloudeng.io/bio/formats/paf](https://pkg.go.dev/cloudeng.io/bio/formats/paf?tab=doc)

```go
import cloudeng.io/bio/formats/paf
```

Package paf provides types and streaming parsers for the Pairwise mApping
Format (PAF), a tab-delimited text format used to represent sequence
alignments (e.g., from minimap2).

Large PAF files are parsed using cloudeng.io/algo/container/stream,
overlapping buffered I/O and zero-allocation line parsing in a background
prefetch goroutine with downstream consumption via [NewScanner] or [Iter].

## Constants
### DefaultBatchSize, DefaultBufferSize, DefaultInternCapacity
```go
const (
	// DefaultBatchSize is the default number of PAF records parsed per stream
	// batch.
	DefaultBatchSize = 1024
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
	// DefaultInternCapacity is the default maximum number of distinct sequence
	// names and tag keys cached by a Reader to avoid repeated allocations.
	DefaultInternCapacity = 4096
)
```



## Variables
### ErrTooFewFields, ErrEmptyField, ErrInvalidStrand, ErrInvalidInt, ErrIntOverflow, ErrInvalidMapQ, ErrInvalidCoords, ErrInvalidTag, ErrInvalidTagType, ErrUnexpectedType
```go
ErrTooFewFields = errors.New("fewer than 12 mandatory fields")
ErrEmptyField = errors.New("empty mandatory field")
ErrInvalidStrand = errors.New("invalid strand: expected '+' or '-'")
ErrInvalidInt = errors.New("invalid non-negative integer")
ErrIntOverflow = errors.New("integer overflow")
ErrInvalidMapQ = errors.New("mapping quality out of range [0, 255]")
ErrInvalidCoords = errors.New("invalid coordinates: require start <= end <= length")
ErrInvalidTag = errors.New("invalid optional tag format")
ErrInvalidTagType = errors.New("invalid optional tag type")
ErrUnexpectedType = errors.New("unexpected tag type")

```
Sentinel errors returned (wrapped) by the PAF parsers. Use errors.Is to test
for them.



## Functions
### Func ExprUsesTags
```go
func ExprUsesTags(expr boolexpr.T) bool
```
ExprUsesTags reports whether expr contains an operand (tag or has-tag) that
inspects optional tags. Such expressions never match records parsed with
WithSkipTags(true).

### Func Iter
```go
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error]
```
Iter returns an iterator over the PAF records read from r. If an error
occurs, it is yielded with a zero T as the final element. The iterator is
single-use: since it consumes r, ranging over it a second time continues
from wherever the previous range stopped rather than restarting.

### Func NewFilterParser
```go
func NewFilterParser() *boolexpr.Parser
```
NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
filtering PAF records:
  - qname=<glob>, qname-re=<regexp>: match QueryName. Glob patterns support
    *, ? and [...] (with [!...] for negation) and, unlike path.Match,
    * and ? also match '/', as is common in PacBio and ONT read names.
  - qname-in=<index>: true if QueryName exists in the FASTA index
  - tname=<glob>, tname-re=<regexp>: match TargetName
  - tname-in=<index>: true if TargetName exists in the FASTA index
  - strand=<+|->: match Strand
  - qlen, qstart, qend, tlen, tstart, tend, matches, alen, mapq: integer
    comparisons supporting optional ==, !=, >=, <=, >, < prefixes
  - identity, qcov: floating-point comparisons on alignment identity
    (ResidueMatches/AlignmentBlockLength) and query coverage
    ((QueryEnd-QueryStart)/QueryLength)
  - has-tag=<key>: true if the record has an optional tag with key
  - tag=<key>[:<value>]: match an optional tag by presence, exact value,
    TYPE:VALUE, or comparison (e.g., tag=NM:<=5, tag=tp:P, tag=tp:!=S).
    Ordered comparisons (>=, <=, >, <) require a numeric value and match
    only 'i' and 'f' tags; == and != also apply to non-numeric values.

### Func NewScanner
```go
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T]
```
NewScanner returns a [stream.Scanner] that streams parsed PAF records from
r. Callers must call Close on the returned Scanner when done.

### Func ParseFilter
```go
func ParseFilter(expr string) (boolexpr.T, error)
```
ParseFilter parses a boolean filter expression for PAF records using
[NewFilterParser].



## Types
### Type Option
```go
type Option func(*options)
```
Option configures a PAF Reader, Scanner, or Iter.

### Functions

```go
func WithBatchSize(n int) Option
```
WithBatchSize sets the number of PAF records parsed per stream batch.
Values less than 1 use DefaultBatchSize.


```go
func WithBufferSize(n int) Option
```
WithBufferSize sets the size in bytes of the internal bufio.Reader buffer.
Values less than 1 use DefaultBufferSize.


```go
func WithInternCapacity(n int) Option
```
WithInternCapacity sets the maximum number of distinct sequence names and
tag keys retained in the Reader's string interning table. Zero disables
interning.


```go
func WithPrefetch(n int) Option
```
WithPrefetch sets the number of batches prefetched ahead of consumption.
Zero disables prefetching.


```go
func WithSkipTags(skip bool) Option
```
WithSkipTags disables parsing of optional SAM-style tags when only the 12
mandatory PAF fields are needed.


```go
func WithStreamOptions(opts ...stream.Option) Option
```
WithStreamOptions appends additional stream.Option values to the underlying
stream.Scanner or stream.Iter.


```go
func WithTagKeys(keys ...string) Option
```
WithTagKeys restricts retained optional SAM-style tags to the specified
2-character tag keys (e.g. "de", "dv"), avoiding allocations for unretained
tags on large PAF files. Calling WithTagKeys with no keys discards all tags.




### Type Reader
```go
type Reader struct {
	// contains filtered or unexported fields
}
```
Reader reads and parses PAF records from an io.Reader in batches suitable
for cloudeng.io/algo/container/stream. A Reader is not safe for concurrent
use.

### Functions

```go
func NewReader(r io.Reader, opts ...Option) *Reader
```
NewReader returns a new Reader that reads PAF records from r.



### Methods

```go
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error)
```
PopN implements [stream.PopN] by parsing up to len(items) PAF records from
the underlying reader.




### Type Stats
```go
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`

	Forward int64 `json:"forward"`
	Reverse int64 `json:"reverse"`

	// Alignment types as reported by the minimap2 tp:A tag.
	Primary   int64 `json:"primary"`   // tp:A:P
	Secondary int64 `json:"secondary"` // tp:A:S
	Inversion int64 `json:"inversion"` // tp:A:I or tp:A:i

	MinQueryLength            int64 `json:"min_query_length"`
	MaxQueryLength            int64 `json:"max_query_length"`
	TotalQueryLength          int64 `json:"total_query_length"`
	TotalAlignedQueryBases    int64 `json:"total_aligned_query_bases"`
	TotalAlignedTargetBases   int64 `json:"total_aligned_target_bases"`
	TotalResidueMatches       int64 `json:"total_residue_matches"`
	TotalAlignmentBlockLength int64 `json:"total_alignment_block_length"`
	MinAlignmentLength        int64 `json:"min_alignment_length"`
	MaxAlignmentLength        int64 `json:"max_alignment_length"`
	ZeroLengthAlignments      int64 `json:"zero_length_alignments"`

	MinIdentity float64 `json:"min_identity"`
	MaxIdentity float64 `json:"max_identity"`

	MinMapQ       uint8      `json:"min_mapq"`
	MaxMapQ       uint8      `json:"max_mapq"`
	TotalMapQ     int64      `json:"total_mapq"`
	MapQMissing   int64      `json:"mapq_missing"`
	MapQHistogram [256]int64 `json:"mapq_histogram"`
}
```
Stats holds summary statistics aggregated over a dataset of PAF records.
All fields are accumulated in O(1) memory so Stats can be computed over
arbitrarily large PAF files.

A MappingQuality of 255 denotes a missing value: such records are counted in
MapQMissing and MapQHistogram[255] but are excluded from TotalMapQ, MinMapQ,
MaxMapQ, the MAPQ mean and median, and the CountMapQ* methods. Records
with an AlignmentBlockLength of 0 are counted in ZeroLengthAlignments and
excluded from MinIdentity and MaxIdentity.

### Functions

```go
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error)
```
ComputeStats streams PAF records from r and computes dataset statistics,
optionally filtering records before aggregation.


```go
func ScanStats(ctx context.Context, sc *stream.Scanner[T], opts ...StatsOption) (Stats, error)
```
ScanStats consumes records from sc and computes dataset statistics,
optionally filtering records before aggregation.



### Methods

```go
func (s *Stats) Add(rec T)
```
Add incorporates rec into the statistics.


```go
func (s *Stats) CountMapQAtLeast(minQ uint8) int64
```
CountMapQAtLeast returns the number of included records with minQ <=
MappingQuality < 255; records with a missing MAPQ are excluded.


```go
func (s *Stats) CountMapQBelow(maxQ uint8) int64
```
CountMapQBelow returns the number of included records with MappingQuality <
maxQ; records with a missing MAPQ are excluded.


```go
func (s *Stats) CountMapQBetween(minQ, maxQ uint8) int64
```
CountMapQBetween returns the number of included records with minQ <=
MappingQuality <= maxQ; records with a missing MAPQ are excluded.


```go
func (s *Stats) MapQRecords() int64
```
MapQRecords returns the number of included records with a MappingQuality
other than 255 (missing).


```go
func (s *Stats) MeanAlignmentLength() float64
```
MeanAlignmentLength returns the mean AlignmentBlockLength across all
included records, or 0 if no records were included.


```go
func (s *Stats) MeanIdentity() float64
```
MeanIdentity returns the aggregate alignment identity (TotalResidueMatches /
TotalAlignmentBlockLength), or 0 if TotalAlignmentBlockLength is 0.


```go
func (s *Stats) MeanMapQ() float64
```
MeanMapQ returns the arithmetic mean of MappingQuality across included
records whose MAPQ is not missing (255), or 0 if there are none.


```go
func (s *Stats) MeanQueryLength() float64
```
MeanQueryLength returns the mean QueryLength across all included records,
or 0 if no records were included.


```go
func (s *Stats) MedianMapQ() uint8
```
MedianMapQ returns the (lower) median MappingQuality across included records
whose MAPQ is not missing (255), or 0 if there are none.


```go
func (s *Stats) Merge(other *Stats)
```
Merge combines the statistics from other into s.


```go
func (s *Stats) String() string
```
String returns a human-readable summary of the statistics.




### Type StatsOption
```go
type StatsOption func(*streamutil.StatsOptions[Option])
```
StatsOption configures [ComputeStats] and [ScanStats].

### Functions

```go
func WithFilter(expr boolexpr.T) StatsOption
```
WithFilter applies expr to each record before including it in the
statistics. An empty expression (expr.IsEmpty()) is treated as no filter.


```go
func WithFilterExpr(expr string) StatsOption
```
WithFilterExpr parses expr using [ParseFilter] and applies it to each record
before including it in the statistics. An empty or whitespace-only string is
treated as no filter.


```go
func WithPAFOptions(opts ...Option) StatsOption
```
WithPAFOptions passes additional [Option] values to [NewScanner] when
invoked by [ComputeStats].




### Type T
```go
type T struct {
	QueryName            string
	QueryLength          int64
	QueryStart           int64
	QueryEnd             int64
	Strand               byte // '+' or '-'
	TargetName           string
	TargetLength         int64
	TargetStart          int64
	TargetEnd            int64
	ResidueMatches       int64
	AlignmentBlockLength int64
	MappingQuality       uint8
	Tags                 []Tag
}
```
T represents a single record in a PAF (Pairwise mApping Format) file.

### Functions

```go
func Parse(line string) (T, error)
```
Parse parses a single PAF line string (with or without a trailing \n or
\r\n).


```go
func ParseLine(line []byte) (T, error)
```
ParseLine parses a single PAF line (with or without a trailing \n or \r\n).



### Methods

```go
func (t T) AppendText(b []byte) ([]byte, error)
```
AppendText appends the tab-delimited PAF representation of the record to b
without a trailing newline, implementing encoding.TextAppender.


```go
func (t T) Filter(expr boolexpr.T) bool
```
Filter evaluates expr against the PAF record, returning true if it matches
and false otherwise. Each call allocates a copy of t; callers filtering
many records should instead declare the record outside their loop and call
expr.Eval(&rec) directly.


```go
func (t T) Identity() float64
```
Identity returns the alignment identity, ResidueMatches /
AlignmentBlockLength, or 0 if AlignmentBlockLength is 0.


```go
func (t T) QueryCoverage() float64
```
QueryCoverage returns the fraction of the query covered by the alignment,
(QueryEnd - QueryStart) / QueryLength, or 0 if QueryLength is 0.


```go
func (t T) String() string
```
String formats the record as a tab-delimited PAF line without a trailing
newline.


```go
func (t T) Tag(key string) (Tag, bool)
```
Tag returns the first optional tag with the given key, if present.




### Type Tag
```go
type Tag struct {
	Key   string
	Type  byte
	Value string
}
```
Tag represents an optional SAM-style typed tag (TAG:TYPE:VALUE) on a PAF
record.

### Methods

```go
func (t Tag) Char() (byte, error)
```
Char returns the tag value as a single printable byte. It returns an error
if the tag type is not 'A' or the value is not a single byte.


```go
func (t Tag) Float() (float64, error)
```
Float parses the tag value as a 64-bit floating-point number. It returns an
error if the tag type is not 'f'.


```go
func (t Tag) Int() (int64, error)
```
Int parses the tag value as a signed 64-bit integer. It returns an error if
the tag type is not 'i'.


```go
func (t Tag) String() string
```
String returns the tag formatted as TAG:TYPE:VALUE.







