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



## Variables
### ErrTooFewFields, ErrEmptyField, ErrInvalidHeader, ErrHeaderRequired, ErrInvalidNumber, ErrInvalidCSV, ErrUnknownFormat, ErrAmbiguousFormat
```go
ErrTooFewFields = errors.New("too few fields")
ErrEmptyField = errors.New("empty required field")
ErrInvalidHeader = errors.New("invalid header")
ErrHeaderRequired = errors.New("format requires a header line")
ErrInvalidNumber = errors.New("invalid number")
ErrInvalidCSV = errors.New("invalid CSV")
ErrUnknownFormat = errors.New("unknown format")
ErrAmbiguousFormat = errors.New("ambiguous format: the 4th and 5th columns may be fastANI fragment counts or alignment fractions; specify the format explicitly")

```
Sentinel errors returned (wrapped) by the ANI parsers. Use errors.Is to test
for them.



## Functions
### Func Iter
```go
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error]
```
Iter returns an iterator over the ANI records read from r. If an error
occurs, it is yielded with a zero T as the final element. The iterator is
single-use: since it consumes r, ranging over it a second time continues
from wherever the previous range stopped rather than restarting.

### Func NewFilterParser
```go
func NewFilterParser() *boolexpr.Parser
```
NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
filtering ANI records:
  - query=<glob>, query-re=<regexp>: match Query (globs allow * and ? to
    match '/')
  - ref=<glob>, ref-re=<regexp>: match Reference (globs allow * and ? to
    match '/')
  - format=<fastani|skani|blast|mummer|mash|sourmash>: match Format
  - ani=[op]<float>: compare ANI percentage (0..100)
  - af-query=[op]<float>, af-ref=[op]<float>: compare alignment fraction (%)
  - dist=[op]<float>: compare Mash distance
  - pvalue=[op]<float>: compare Mash p-value
  - fragments=[op]<int>, total-fragments=[op]<int>: compare FastANI
    fragments
  - hashes=[op]<int>, total-hashes=[op]<int>: compare Mash hashes
  - self=<true|false>: match self-comparisons (Query == Reference)

The numeric operands never match a record that does not report the metric
(see T.Metrics); for example af-query=<50 does not match Mash records,
which have no alignment fraction.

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
	// FormatAuto detects the ANI format from the first non-comment line of
	// the input. Headered formats (skani, sourmash and BLAST/MUMmer tables
	// with a header) are detected reliably. Headerless 5-column tables are
	// ambiguous: a line whose 4th and 5th columns are integers that are both
	// at most 100 may be either fastANI fragment counts or BLAST/MUMmer
	// alignment fractions, and is rejected with ErrAmbiguousFormat; use an
	// explicit format for such input.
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
func Formats() []Format
```
Formats returns all supported formats, including FormatAuto, in a fixed
order.


```go
func ParseFormat(s string) (Format, error)
```
ParseFormat parses a format name string. The empty string is treated as
FormatAuto.




### Type MetricStats
```go
type MetricStats struct {
	Records int64   `json:"records"`
	Min     float64 `json:"min"`
	Max     float64 `json:"max"`
	Total   float64 `json:"total"`
}
```
MetricStats summarizes a single metric over the records that report it.

### Methods

```go
func (m *MetricStats) Add(v float64)
```
Add incorporates v into the statistics.


```go
func (m MetricStats) MarshalJSON() ([]byte, error)
```
MarshalJSON implements json.Marshaler, adding the mean to the encoded
fields.


```go
func (m MetricStats) Mean() float64
```
Mean returns the arithmetic mean, or 0 if no record reported the metric.


```go
func (m *MetricStats) Merge(other MetricStats)
```
Merge combines the statistics from other into m.




### Type Metrics
```go
type Metrics uint8
```
Metrics is a set of flags recording which metrics a record actually carries.
Formats such as Mash and sourmash do not report alignment fractions,
and headered tables may contain NA values; such metrics are left at zero in
T and are not set in T.Metrics.

### Constants
### MetricANI, MetricAlignFractionQuery, MetricAlignFractionRef, MetricDistance, MetricFragments, MetricPValue, MetricHashes
```go
const (
	// MetricANI is set when T.ANI was reported (or, for Mash, derived from
	// the distance).
	MetricANI Metrics = 1 << iota
	// MetricAlignFractionQuery is set when T.AlignFractionQuery was reported.
	MetricAlignFractionQuery
	// MetricAlignFractionRef is set when T.AlignFractionRef was reported.
	MetricAlignFractionRef
	// MetricDistance is set when T.Distance was reported or derived from ANI.
	MetricDistance
	// MetricFragments is set when T.AlignedFragments and T.TotalFragments
	// were reported.
	MetricFragments
	// MetricPValue is set when T.PValue was reported.
	MetricPValue
	// MetricHashes is set when T.MatchingHashes and T.TotalHashes were
	// reported.
	MetricHashes
)
```



### Methods

```go
func (m Metrics) Has(metrics Metrics) bool
```
Has reports whether all of the metrics in m are set.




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
func WithRawRecords(raw bool) Option
```
WithRawRecords controls whether each record's unparsed input is stored in
T.Raw. It is off by default since it costs an allocation per record.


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
for cloudeng.io/algo/container/stream. Empty lines and lines starting with
'#' are skipped. A Reader is not safe for concurrent use.

### Functions

```go
func NewReader(r io.Reader, opts ...Option) *Reader
```
NewReader returns a new Reader that reads ANI records from r.



### Methods

```go
func (r *Reader) Format() Format
```
Format returns the input format, which for FormatAuto is the detected format
once the first non-comment line has been read.


```go
func (r *Reader) Header() []byte
```
Header returns the lines that preceded the first record: any '#' comment
lines and the format's header line, each terminated by a newline. It is
complete once PopN has returned the first record or reported the end of the
input, and is not modified thereafter. Comment lines that follow the first
record are not included.


```go
func (r *Reader) Iter(ctx context.Context) iter.Seq2[T, error]
```
Iter returns a single-use iterator over the records read by r; see [Iter].


```go
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error)
```
PopN implements [stream.PopN] by parsing up to len(items) ANI records from
the underlying reader.


```go
func (r *Reader) Scanner() *stream.Scanner[T]
```
Scanner returns a [stream.Scanner] that streams the records read by r,
configured with the batch size and stream options r was created with.
Callers must call Close on the returned Scanner when done.




### Type Stats
```go
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`
	SelfMatches int64 `json:"self_matches"`

	ANI                MetricStats `json:"ani"`
	AlignFractionQuery MetricStats `json:"align_fraction_query"`
	AlignFractionRef   MetricStats `json:"align_fraction_ref"`
	Distance           MetricStats `json:"distance"`
}
```
Stats holds summary statistics aggregated over a dataset of ANI records in
O(1) memory. Each metric is summarized only over the records that report it
(see T.Metrics), so that, for example, Mash records, which have no alignment
fraction, do not count as an alignment fraction of zero.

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
	Metrics            Metrics // The metrics present in this record
	// Raw is the unparsed input record without its line ending. It is set
	// only when the record was read with WithRawRecords(true).
	Raw string
}
```
T represents a single pairwise ANI comparison record.

### Functions

```go
func ParseLine(format Format, line []byte) (T, error)
```
ParseLine parses a single data line in the specified format. FastANI,
Mash, skani, BLAST and MUMmer lines are parsed using their default column
positions; FormatSourmash has no positional layout and always returns
ErrHeaderRequired. With FormatAuto the format is detected from line,
and a header line returns ErrInvalidHeader. Use [NewReader], [NewScanner] or
[Iter] for header-driven parsing.



### Methods

```go
func (t T) AppendText(b []byte) ([]byte, error)
```
AppendText appends a normalized, tab-delimited summary of the record to b
without a trailing newline, implementing encoding.TextAppender. The columns
are always Query, Reference, ANI, AlignFractionQuery and AlignFractionRef,
with missing metrics written as NA. This is not the record's original
format; use Raw with WithRawRecords to reproduce the input.


```go
func (t T) Filter(expr boolexpr.T) bool
```
Filter evaluates expr against the ANI record, returning true if it matches
and false otherwise. Callers filtering many records should declare the
record outside their loop and call expr.Eval(&rec) directly to avoid copies.


```go
func (t T) String() string
```
String formats the record as a tab-delimited summary line; see AppendText.







