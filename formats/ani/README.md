# Package [cloudeng.io/bio/formats/ani](https://pkg.go.dev/cloudeng.io/bio/formats/ani?tab=doc)

```go
import cloudeng.io/bio/formats/ani
```

Package ani provides types, streaming parsers, boolean expression filtering,
and dataset statistics for Average Nucleotide Identity (ANI) output formats,
including FastANI, skani, BLAST/MUMmer ANI tables, Mash, and sourmash.

## Constants
### DefaultBatchSize, DefaultBufferSize, DefaultInternCapacity
```go
const (
	// DefaultBatchSize is the default number of ANI records parsed per stream
	// batch.
	DefaultBatchSize = 1024
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
	// DefaultInternCapacity is the default maximum number of distinct genome
	// names cached by a Reader to avoid repeated allocations.
	DefaultInternCapacity = 4096
)
```



## Functions
### Func Iter
```go
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error]
```
Iter returns an iterator over the ANI records read from r. If an error
occurs, it is yielded with a zero T as the final element.

### Func NewFilterParser
```go
func NewFilterParser() *boolexpr.Parser
```
NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
filtering ANI records:
  - query=<glob>, query-re=<regexp>: match Query
  - ref=<glob>, ref-re=<regexp>: match Reference
  - format=<fastani|skani|blast|mummer|mash|sourmash>: match Format
  - ani=[op]<float>: compare ANI percentage (0..100)
  - af-query=[op]<float>, af-ref=[op]<float>: compare alignment fraction (%)
  - dist=[op]<float>: compare Mash distance
  - pvalue=[op]<float>: compare Mash p-value
  - fragments=[op]<int>, total-fragments=[op]<int>: compare FastANI
    fragments
  - hashes=[op]<int>, total-hashes=[op]<int>: compare Mash hashes
  - self=<true|false>: match self-comparisons (Query == Reference)

### Func NewScanner
```go
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T]
```
NewScanner returns a [stream.Scanner] that streams parsed ANI records from
r. Callers must call Close on the returned Scanner when done.

### Func ParseFilter
```go
func ParseFilter(expr string) (boolexpr.T, error)
```
ParseFilter parses a boolean filter expression for ANI records using
[NewFilterParser].



## Types
### Type Format
```go
type Format string
```
Format identifies the ANI tool/file format.

### Constants
### FormatAuto, FormatFastANI, FormatSkani, FormatBLAST, FormatMUMmer, FormatMash, FormatSourmash
```go
const (
	// FormatAuto automatically detects the ANI format from the input.
	FormatAuto Format = "auto"
	// FormatFastANI is the 5-column tab-delimited output of fastANI.
	FormatFastANI Format = "fastani"
	// FormatSkani is the headered tab-delimited output of skani.
	FormatSkani Format = "skani"
	// FormatBLAST is a headered or positional tab-delimited BLAST-based ANI table.
	FormatBLAST Format = "blast"
	// FormatMUMmer is a headered or positional tab-delimited MUMmer-based ANI table.
	FormatMUMmer Format = "mummer"
	// FormatMash is the 5-column tab-delimited output of mash dist.
	FormatMash Format = "mash"
	// FormatSourmash is the CSV output of sourmash search/gather.
	FormatSourmash Format = "sourmash"
)
```



### Functions

```go
func ParseFormat(s string) (Format, error)
```
ParseFormat parses a format name string.




### Type Option
```go
type Option func(*options)
```
Option configures an ANI Reader, Scanner, or Iter.

### Functions

```go
func WithBatchSize(n int) Option
```
WithBatchSize sets the number of ANI records parsed per stream batch.
Values less than 1 use DefaultBatchSize.


```go
func WithBufferSize(n int) Option
```
WithBufferSize sets the size in bytes of the internal bufio.Reader buffer.
Values less than 1 use DefaultBufferSize.


```go
func WithFormat(f Format) Option
```
WithFormat sets the input ANI format. The default is [FormatAuto].


```go
func WithInternCapacity(n int) Option
```
WithInternCapacity sets the maximum number of distinct query and reference
names retained in the Reader's string interning table. Zero disables
interning.


```go
func WithPrefetch(n int) Option
```
WithPrefetch sets the number of batches prefetched ahead of consumption.
Zero disables prefetching.


```go
func WithStreamOptions(opts ...stream.Option) Option
```
WithStreamOptions appends additional stream.Option values to the underlying
stream.Scanner or stream.Iter.




### Type Reader
```go
type Reader struct {
	// contains filtered or unexported fields
}
```
Reader reads and parses ANI records from an io.Reader in batches suitable
for cloudeng.io/algo/container/stream. A Reader is not safe for concurrent
use.

### Functions

```go
func NewReader(r io.Reader, opts ...Option) *Reader
```
NewReader returns a new Reader that reads ANI records from r.



### Methods

```go
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error)
```
PopN implements [stream.PopN] by parsing up to len(items) ANI records from
the underlying reader.




### Type Stats
```go
type Stats struct {
	Records     int64
	FilteredOut int64
	SelfMatches int64

	MinANI   float64
	MaxANI   float64
	TotalANI float64

	MinAlignFractionQuery   float64
	MaxAlignFractionQuery   float64
	TotalAlignFractionQuery float64

	MinAlignFractionRef   float64
	MaxAlignFractionRef   float64
	TotalAlignFractionRef float64

	MinDistance   float64
	MaxDistance   float64
	TotalDistance float64
}
```
Stats holds summary statistics aggregated over a dataset of ANI records in
O(1) memory.

### Functions

```go
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error)
```
ComputeStats streams ANI records from r and computes dataset statistics,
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
func (s *Stats) MeanANI() float64
```
MeanANI returns the arithmetic mean of ANI across all included records.


```go
func (s *Stats) MeanAlignFractionQuery() float64
```
MeanAlignFractionQuery returns the mean query alignment fraction across all
included records.


```go
func (s *Stats) MeanAlignFractionRef() float64
```
MeanAlignFractionRef returns the mean reference alignment fraction across
all included records.


```go
func (s *Stats) MeanDistance() float64
```
MeanDistance returns the mean distance across all included records.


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
type StatsOption func(*statsOptions)
```
StatsOption configures [ComputeStats] and [ScanStats].

### Functions

```go
func WithANIOptions(opts ...Option) StatsOption
```
WithANIOptions passes additional [Option] values to [NewScanner] when
invoked by [ComputeStats].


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




### Type T
```go
type T struct {
	Format             Format
	Query              string
	Reference          string
	ANI                float64 // Normalized percentage in [0, 100]
	AlignFractionQuery float64 // Percentage in [0, 100] if available
	AlignFractionRef   float64 // Percentage in [0, 100] if available
	AlignedFragments   int64   // FastANI aligned fragments
	TotalFragments     int64   // FastANI total query fragments
	Distance           float64 // Mash distance (or 1 - ANI/100)
	PValue             float64 // Mash p-value
	MatchingHashes     int64   // Mash matching hashes
	TotalHashes        int64   // Mash total hashes
	QueryName          string  // Optional display/sequence name (e.g. skani Query_name)
	RefName            string  // Optional display/sequence name (e.g. skani Ref_name)
}
```
T represents a single pairwise ANI comparison record.

### Functions

```go
func ParseLine(format Format, line []byte) (T, error)
```
ParseLine parses a single data line in the specified format. Headered
formats (skani, sourmash) use default column positions when parsed
standalone; use [NewScanner] or [Iter] for full header-driven parsing.



### Methods

```go
func (t T) AppendText(b []byte) ([]byte, error)
```
AppendText appends a tab-delimited representation of the record to b,
implementing encoding.TextAppender.


```go
func (t T) Filter(expr boolexpr.T) bool
```
Filter evaluates expr against the ANI record, returning true if it matches
and false otherwise.


```go
func (t T) String() string
```
String formats the record as a tab-delimited summary line (Query, Reference,
ANI, AlignFractionQuery, AlignFractionRef) without a trailing newline.







