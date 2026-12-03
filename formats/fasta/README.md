# Package [cloudeng.io/bio/formats/fasta](https://pkg.go.dev/cloudeng.io/bio/formats/fasta?tab=doc)

```go
import cloudeng.io/bio/formats/fasta
```

Package fasta provides types, streaming parsers, boolean expression
filtering, and dataset statistics for FASTA sequence formats (plain and
wrapped nucleotide/protein multi-FASTA, aligned FASTA, and NCBI/UniProt
pipe-delimited headers).

## Constants
### AlphabetAny, AlphabetDNA, AlphabetRNA, AlphabetProtein
```go
const (
	// AlphabetAny accepts any printable non-whitespace ASCII byte (0x21..0x7e).
	AlphabetAny = fastaparse.AlphabetAny
	// AlphabetDNA accepts IUPAC DNA symbols (ACGTNRYSWKMBDHV) and gap characters (-, .).
	AlphabetDNA = fastaparse.AlphabetDNA
	// AlphabetRNA accepts IUPAC RNA symbols (ACGUNRYSWKMBDHV) and gap characters (-, .).
	AlphabetRNA = fastaparse.AlphabetRNA
	// AlphabetProtein accepts IUPAC amino acid symbols (ACDEFGHIKLMNPQRSTVWYBZXUO), stop (*), and gap characters (-, .).
	AlphabetProtein = fastaparse.AlphabetProtein
)
```

### DefaultBatchSize, DefaultBatchBytes, DefaultBufferSize
```go
const (
	// DefaultBatchSize is the default maximum number of FASTA records parsed
	// per stream batch; see also DefaultBatchBytes.
	DefaultBatchSize = 1024
	// DefaultBatchBytes is the default limit on the sequence storage, in
	// bytes, of the records in a stream batch. A batch ends with the record
	// that reaches the limit, so a batch always holds at least one record.
	DefaultBatchBytes = 64 << 20
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
)
```

### DefaultLineWidth
```go
const DefaultLineWidth = 70
```
DefaultLineWidth is the default sequence wrap width used when formatting
FASTA records.



## Variables
### ErrEmptyHeader, ErrUnexpectedSequence, ErrInvalidSymbol, ErrMultipleRecords, ErrUnknownAlphabet
```go
// ErrEmptyHeader indicates a '>' header line with no sequence identifier.
ErrEmptyHeader = fastaparse.ErrEmptyHeader
// ErrUnexpectedSequence indicates sequence data before any '>' header line.
ErrUnexpectedSequence = fastaparse.ErrUnexpectedSequence
// ErrInvalidSymbol indicates a sequence byte disallowed by the configured Alphabet.
ErrInvalidSymbol = fastaparse.ErrInvalidSymbol
// ErrMultipleRecords indicates more than one record in the input to
// ParseRecord.
ErrMultipleRecords = fastaparse.ErrMultipleRecords
// ErrUnknownAlphabet indicates an unrecognised alphabet name.
ErrUnknownAlphabet = fastaparse.ErrUnknownAlphabet

```



## Functions
### Func Iter
```go
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error]
```
Iter returns an iterator over the FASTA records read from r. If an error
occurs, it is yielded with a zero T as the final element. See [Reader] for
the memory used.

### Func NewFilterParser
```go
func NewFilterParser() *boolexpr.Parser
```
NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
filtering FASTA records:
  - id=<glob>, id-re=<regexp>: match sequence ID (globs allow * and ? to
    match '/')
  - id-in=<index>: true if sequence ID exists in the FASTA index
  - desc=<glob>, desc-re=<regexp>: match sequence Description
  - seq-re=<regexp>: match sequence bytes against a regular expression
  - seq-in=<index>, seq-rc-in=<index>: true if sequence (or reverse
    complement) exists in the FASTA index
  - len=[op]<int>: compare sequence length
  - gc=[op]<float>: compare GC fraction in [0, 1]
  - n-count=[op]<int>: compare count of 'N'/'n' bases
  - n-frac=[op]<float>: compare fraction of 'N'/'n' bases in [0, 1]
  - gap-count=[op]<int>: compare count of '-' and '.' gap characters

### Func NewScanner
```go
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T]
```
NewScanner returns a [stream.Scanner] that streams parsed FASTA records from
r. Callers must call Close on the returned Scanner when done. See [Reader]
for the memory used.

### Func ParseFilter
```go
func ParseFilter(expr string) (boolexpr.T, error)
```
ParseFilter parses a boolean filter expression for FASTA records using
[NewFilterParser].



## Types
### Type Alphabet
```go
type Alphabet = fastaparse.Alphabet
```
Alphabet selects sequence character validation performed while parsing.

### Functions

```go
func Alphabets() []Alphabet
```
Alphabets returns all supported alphabets in a fixed order.


```go
func ParseAlphabet(s string) (Alphabet, error)
```
ParseAlphabet parses an alphabet name ("any", "dna", "rna" or "protein",
case-insensitive). The empty string is treated as AlphabetAny.




### Type Counts
```go
type Counts struct {
	A     int64 `json:"a"`
	C     int64 `json:"c"`
	G     int64 `json:"g"`
	T     int64 `json:"t"` // includes T and U
	N     int64 `json:"n"`
	Gap   int64 `json:"gap"` // '-' and '.'
	Other int64 `json:"other"`
	Lower int64 `json:"lower"`
}
```
Counts holds per-symbol summary counts for a FASTA sequence.

### Methods

```go
func (c *Counts) Add(o Counts)
```
Add adds the counts in o to c.


```go
func (c Counts) GCContent() float64
```
GCContent returns the fraction of unambiguous nucleotides (A, C, G and T/U)
that are G or C, in [0, 1], or 0 if there are none. N, other IUPAC ambiguity
codes and gaps are excluded, as is conventional (e.g. seqkit, QUAST),
so that N-rich assemblies are not reported as GC-poor.


```go
func (c Counts) NFraction() float64
```
NFraction returns the fraction of non-gap symbols that are N, in [0, 1],
or 0 if there are none.


```go
func (c Counts) NonGap() int64
```
NonGap returns the number of symbols that are not gaps.




### Type Option
```go
type Option func(*options)
```
Option configures a FASTA Reader, Scanner, or Iter.

### Functions

```go
func WithAlphabet(alpha Alphabet) Option
```
WithAlphabet configures sequence symbol validation while parsing. The
default is [AlphabetAny].


```go
func WithBatchBytes(n int) Option
```
WithBatchBytes sets the limit on the sequence storage, in bytes, of the
records in a stream batch. Values less than 1 use DefaultBatchBytes.


```go
func WithBatchSize(n int) Option
```
WithBatchSize sets the maximum number of FASTA records parsed per stream
batch. Values less than 1 use DefaultBatchSize.


```go
func WithBufferSize(n int) Option
```
WithBufferSize sets the size in bytes of the internal bufio.Reader buffer.
Values less than 1 use DefaultBufferSize.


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


```go
func WithUppercase(uppercase bool) Option
```
WithUppercase normalizes all sequence letters to uppercase while parsing.
By default, case is preserved (e.g., for soft-masked genomes).




### Type Reader
```go
type Reader struct {
	// contains filtered or unexported fields
}
```
Reader reads and parses FASTA records from an io.Reader in batches suitable
for cloudeng.io/algo/container/stream. Empty lines, and lines starting
with ';' or '#', are skipped wherever they occur. A Reader is not safe for
concurrent use.

FASTA records can be very large (a whole chromosome), so a batch is limited
both by record count (WithBatchSize) and by the sequence storage of its
records (WithBatchBytes). The records held by a Scanner or Iter therefore
occupy at most about (prefetch+1) batches of WithBatchBytes, plus the record
being parsed and the size of any single larger record.

### Functions

```go
func NewReader(r io.Reader, opts ...Option) *Reader
```
NewReader returns a new Reader that reads FASTA records from r.



### Methods

```go
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error)
```
PopN implements [stream.PopN] by parsing up to len(items) FASTA records from
the underlying reader. It returns early once the records returned hold the
Reader's batch-bytes limit of sequence storage.




### Type Stats
```go
type Stats struct {
	Records     int64  `json:"records"`
	FilteredOut int64  `json:"filtered_out"`
	TotalBases  int64  `json:"total_bases"`
	MinLength   int64  `json:"min_length"`
	MaxLength   int64  `json:"max_length"`
	Bases       Counts `json:"bases"`
	// contains filtered or unexported fields
}
```
Stats holds summary statistics aggregated over a FASTA dataset.

Sequence lengths are kept as a histogram (length → count) to compute the
median and NX metrics exactly. Its size is the number of distinct lengths,
which is small for assemblies and for fixed-length reads, and at most the
number of records.

### Functions

```go
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error)
```
ComputeStats streams FASTA records from r and computes dataset statistics,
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
func (s *Stats) GCContent() float64
```
GCContent returns the GC fraction across all included records; see
[Counts.GCContent].


```go
func (s *Stats) L50() int64
```
L50 returns the L50 assembly contiguity metric.


```go
func (s *Stats) L90() int64
```
L90 returns the L90 assembly contiguity metric.


```go
func (s *Stats) MeanLength() float64
```
MeanLength returns the arithmetic mean sequence length across all included
records, or 0 if no records were included.


```go
func (s *Stats) MedianLength() float64
```
MedianLength returns the median sequence length across all included records,
the mean of the two middle lengths when the number of records is even,
or 0 if no records were included.


```go
func (s *Stats) Merge(other *Stats)
```
Merge combines the statistics from other into s.


```go
func (s *Stats) N50() int64
```
N50 returns the N50 assembly contiguity metric.


```go
func (s *Stats) N90() int64
```
N90 returns the N90 assembly contiguity metric.


```go
func (s *Stats) NFraction() float64
```
NFraction returns the fraction of non-gap bases across all included records
that are 'N'/'n', in [0, 1].


```go
func (s *Stats) NX(pct int) (nLen int64, lCount int64)
```
NX returns the N<pct> length and L<pct> count (e.g., pct=50 for N50/L50,
pct=90 for N90/L90). N<pct> is the shortest sequence length such that
sequences of length >= N<pct> account for at least pct% of TotalBases,
and L<pct> is the smallest number of sequences that do so.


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
func WithFASTAOptions(opts ...Option) StatsOption
```
WithFASTAOptions passes additional [Option] values to [NewScanner] when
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
	ID          string
	Description string
	Seq         []byte
}
```
T represents a single sequence record in a FASTA file.

### Functions

```go
func ParseRecord(data []byte) (T, error)
```
ParseRecord parses a single FASTA record from data, using the same rules
as [Reader] with its default options. It returns ErrMultipleRecords if data
holds more than one record.



### Methods

```go
func (t T) AppendText(b []byte) ([]byte, error)
```
AppendText appends the FASTA representation wrapped at [DefaultLineWidth]
columns without a trailing newline, implementing encoding.TextAppender.


```go
func (t T) AppendWrapped(b []byte, width int) ([]byte, error)
```
AppendWrapped appends the FASTA representation of t to b, wrapping sequence
lines at width columns (or on a single line if width <= 0), without a
trailing newline. It returns an error if any emitted sequence line would
begin with a FASTA control marker ('>', '#', or ';').


```go
func (t T) BaseCounts() Counts
```
BaseCounts counts nucleotide, ambiguous, gap, and lowercase (soft-masked)
bases in t.Seq in a single pass.


```go
func (t T) Filter(expr boolexpr.T) bool
```
Filter evaluates expr against the FASTA record, returning true if it matches
and false otherwise. Callers filtering many records should declare the
record outside their loop and call expr.Eval(&rec) directly to avoid copies.


```go
func (t T) GCContent() float64
```
GCContent returns the GC fraction of t.Seq; see [Counts.GCContent].


```go
func (t T) GapCount() int64
```
GapCount returns the count of '-' and '.' gap characters in t.Seq.


```go
func (t T) Len() int64
```
Len returns the sequence length in bytes.


```go
func (t T) NCount() int64
```
NCount returns the count of ambiguous 'N'/'n' bases in t.Seq.


```go
func (t T) NFraction() float64
```
NFraction returns the fraction of non-gap bases that are 'N'/'n', in [0, 1].


```go
func (t T) String() string
```
String formats the record in FASTA format wrapped at [DefaultLineWidth]
columns without a trailing newline.







