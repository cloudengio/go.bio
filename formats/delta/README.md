# Package [cloudeng.io/bio/formats/delta](https://pkg.go.dev/cloudeng.io/bio/formats/delta?tab=doc)

```go
import cloudeng.io/bio/formats/delta
```

Package delta provides types, streaming parsers, writers, boolean filtering,
summary statistics, PAF conversion, and pairwise ANI computation for MUMmer
.delta alignment files (produced by nucmer, promer, and delta-filter).

Coordinates in parsed [T] records are normalized to 0-based, half-open
intervals matching PAF conventions, while retaining [Strand], error counts,
and indel delta steps so records can be filtered, written back as canonical
.delta, converted to PAF via [T.ToPAF], or aggregated into pairwise ANI via
[ComputeANI].

## Constants
### DefaultBatchSize, DefaultBufferSize, DefaultInternCapacity
```go
const (
	// DefaultBatchSize is the default number of delta records parsed per stream
	// batch.
	DefaultBatchSize = 1024
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
	// DefaultInternCapacity is the default maximum number of distinct sequence
	// names cached by a Reader to avoid repeated allocations.
	DefaultInternCapacity = 4096
)
```



## Variables
### ErrInvalidHeader, ErrInvalidGroup, ErrTooFewFields, ErrEmptyField, ErrInvalidInt, ErrIntOverflow, ErrInvalidCoords, ErrUnexpectedLine, ErrUnterminatedBlock, ErrInconsistentDelta, ErrUnsupportedPROMER
```go
ErrInvalidHeader = errors.New("invalid delta file header")
ErrInvalidGroup = errors.New("invalid sequence pair header")
ErrTooFewFields = errors.New("fewer than 7 alignment header fields")
ErrEmptyField = errors.New("empty field")
ErrInvalidInt = errors.New("invalid integer")
ErrIntOverflow = errors.New("integer overflow")
ErrInvalidCoords = errors.New("invalid coordinates: require 1 <= start,end <= length")
ErrUnexpectedLine = errors.New("unexpected line outside alignment group or block")
ErrUnterminatedBlock = errors.New("unterminated alignment block before EOF")
ErrInconsistentDelta = errors.New("inconsistent delta steps relative to alignment lengths")
ErrUnsupportedPROMER = errors.New("PAF CIGAR generation is not supported for PROMER delta files")

```
Sentinel errors returned (wrapped) by the delta parser and converter.
Use errors.Is to test for them.



## Functions
### Func ComputeANI
```go
func ComputeANI(ctx context.Context, r io.Reader, opts ...ANIOption) ([]pafani.Result, pafani.Summary, error)
```
ComputeANI parses a MUMmer .delta stream from r and computes pairwise
coverage and ANI using the shared [pafani.Collector] delta-filter and metric
engine.

### Func Iter
```go
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error]
```
Iter returns an iterator over the delta records read from r. If an error
occurs, it is yielded with a zero T as the final element. The iterator is
single-use.

### Func NewFilterParser
```go
func NewFilterParser() *boolexpr.Parser
```
NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
filtering delta alignment records:
  - rname=<glob>, rname-re=<regexp>: match RefName
  - rname-in=<index>: true if RefName exists in the FASTA index
  - qname=<glob>, qname-re=<regexp>: match QueryName
  - qname-in=<index>: true if QueryName exists in the FASTA index
  - strand=<+|->: match alignment strand
  - rlen, rstart, rend, qlen, qstart, qend, errors, sim-errors, stop-codons,
    alen, matches: integer comparisons supporting optional ==, !=, >=, <=,
    >, <
  - identity, qcov, rcov: floating-point comparisons on identity, query
    coverage, and reference coverage

### Func NewScanner
```go
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T]
```
NewScanner returns a [stream.Scanner] that streams parsed delta records from
r. Callers must call Close on the returned Scanner when done.

### Func ParseFilter
```go
func ParseFilter(expr string) (boolexpr.T, error)
```
ParseFilter parses a boolean filter expression for delta records using
[NewFilterParser].

### Func StreamANI
```go
func StreamANI(ctx context.Context, r io.Reader, emit func(pafani.Result) error, opts ...ANIOption) (pafani.Summary, error)
```
StreamANI computes pairwise ANI from r and streams each [pafani.Result] to
emit.



## Types
### Type ANIOption
```go
type ANIOption func(*aniOptions)
```
ANIOption configures [ComputeANI] and [StreamANI].

### Functions

```go
func WithANIDeltaOptions(opts ...Option) ANIOption
```
WithANIDeltaOptions appends [Option] settings passed to [NewScanner].


```go
func WithANIFilter(expr boolexpr.T) ANIOption
```
WithANIFilter applies a pre-parsed delta [boolexpr.T] filter before ANI
aggregation, replacing any expression set by [WithANIFilterExpr].


```go
func WithANIFilterExpr(expr string) ANIOption
```
WithANIFilterExpr parses expr using [ParseFilter] and filters .delta records
before ANI aggregation.


```go
func WithANIOptions(opts ...pafani.Option) ANIOption
```
WithANIOptions forwards [pafani.Option] settings (scoring, tie breaking,
thresholds, sequence lengths, workers, sorting, progress) to the shared
[pafani.Collector]. Note that [pafani.WithFilterExpr] applies only to
PAF streams; use [WithANIFilter] or [WithANIFilterExpr] to filter .delta
records.




### Type Header
```go
type Header struct {
	RefFile   string
	QueryFile string
	Program   Program
}
```
Header holds the two-line prologue at the top of a MUMmer .delta file.

### Methods

```go
func (h Header) AppendText(b []byte) ([]byte, error)
```
AppendText appends the two-line .delta header to b without a trailing
newline.


```go
func (h Header) String() string
```
String formats the header as the two-line .delta prologue without a trailing
newline.




### Type Option
```go
type Option func(*options)
```
Option configures a delta Reader, Scanner, or Iter.

### Functions

```go
func WithBatchSize(n int) Option
```
WithBatchSize sets the number of delta records parsed per stream batch.
Values less than 1 use DefaultBatchSize.


```go
func WithBufferSize(n int) Option
```
WithBufferSize sets the size in bytes of the internal bufio.Reader buffer.
Values less than 1 use DefaultBufferSize.


```go
func WithInternCapacity(n int) Option
```
WithInternCapacity sets the maximum number of distinct sequence names
retained in the Reader's string interning table. Zero disables interning.


```go
func WithPrefetch(n int) Option
```
WithPrefetch sets the number of batches prefetched ahead of consumption.
Zero disables prefetching.


```go
func WithSkipDeltas(skip bool) Option
```
WithSkipDeltas disables retaining the per-block Deltas slice in memory when
only coordinates, strand, errors, alignment length, and identity are needed.
The parser still tracks indel counts and preserves exact alignment block
lengths.


```go
func WithStreamOptions(opts ...stream.Option) Option
```
WithStreamOptions appends additional stream.Option values to the underlying
stream.Scanner or stream.Iter.


```go
func WithStrictDeltas(strict bool) Option
```
WithStrictDeltas enforces that cumulative delta steps in every NUCMER
block match both reference and query coordinate spans (matching paftools.js
delta2paf CIGAR validation). By default, mismatched trailing spans (which
nucmer can occasionally emit at sequence boundaries) are accepted by the
streaming parser and rejected only when building CIGARs via [T.AppendCIGAR]
or [T.ToPAF](true).




### Type Program
```go
type Program string
```
Program identifies the MUMmer alignment tool recorded in a .delta header.

### Constants
### ProgramNUCMER, ProgramPROMER
```go
const (
	// ProgramNUCMER identifies nucleotide alignments written by nucmer.
	ProgramNUCMER Program = "NUCMER"
	// ProgramPROMER identifies 6-frame translated alignments written by promer.
	ProgramPROMER Program = "PROMER"
)
```




### Type Reader
```go
type Reader struct {
	// contains filtered or unexported fields
}
```
Reader reads and parses MUMmer .delta alignment records from an io.Reader in
batches suitable for cloudeng.io/algo/container/stream. A Reader is not safe
for concurrent use.

### Functions

```go
func NewReader(r io.Reader, opts ...Option) *Reader
```
NewReader returns a new Reader that reads .delta records from r.



### Methods

```go
func (r *Reader) Header() Header
```
Header returns the file header parsed by [Reader.ReadHeader] or during
scanning.


```go
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error)
```
PopN implements [stream.PopN] by parsing up to len(items) delta records from
the underlying reader.


```go
func (r *Reader) ReadHeader() (Header, error)
```
ReadHeader parses the two-line .delta prologue if it has not yet been read
and returns it. For empty streams (0 bytes), ReadHeader returns a zero
Header and nil error. Calling ReadHeader before [Reader.Scanner] allows
callers to inspect the header safely without racing against background
prefetching.


```go
func (r *Reader) Scanner() *stream.Scanner[T]
```
Scanner returns a [stream.Scanner] wrapping this Reader. Callers must call
Close on the returned Scanner when done.




### Type Stats
```go
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`

	Forward int64 `json:"forward"`
	Reverse int64 `json:"reverse"`

	NucmerRecords int64 `json:"nucmer_records"`
	PromerRecords int64 `json:"promer_records"`

	MinRefLength              int64 `json:"min_ref_length"`
	MaxRefLength              int64 `json:"max_ref_length"`
	TotalRefLength            int64 `json:"total_ref_length"`
	MinQueryLength            int64 `json:"min_query_length"`
	MaxQueryLength            int64 `json:"max_query_length"`
	TotalQueryLength          int64 `json:"total_query_length"`
	TotalAlignedRefBases      int64 `json:"total_aligned_ref_bases"`
	TotalAlignedQueryBases    int64 `json:"total_aligned_query_bases"`
	TotalResidueMatches       int64 `json:"total_residue_matches"`
	TotalAlignmentBlockLength int64 `json:"total_alignment_block_length"`
	TotalErrors               int64 `json:"total_errors"`
	TotalSimErrors            int64 `json:"total_sim_errors"`
	TotalStopCodons           int64 `json:"total_stop_codons"`
	MinAlignmentLength        int64 `json:"min_alignment_length"`
	MaxAlignmentLength        int64 `json:"max_alignment_length"`
	ZeroLengthAlignments      int64 `json:"zero_length_alignments"`

	MinIdentity float64 `json:"min_identity"`
	MaxIdentity float64 `json:"max_identity"`
}
```
Stats holds summary statistics aggregated over a dataset of MUMmer .delta
alignment blocks. All fields are accumulated in O(1) memory.

### Functions

```go
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error)
```
ComputeStats streams delta records from r and computes dataset statistics,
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
func (s *Stats) MeanAlignmentLength() float64
```
MeanAlignmentLength returns the mean alignment block length, or 0.


```go
func (s *Stats) MeanIdentity() float64
```
MeanIdentity returns the aggregate alignment identity, or 0 if
TotalAlignmentBlockLength is 0.


```go
func (s *Stats) MeanQueryLength() float64
```
MeanQueryLength returns the mean QueryLength across included records, or 0.


```go
func (s *Stats) MeanRefLength() float64
```
MeanRefLength returns the mean RefLength across included records, or 0.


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
func WithDeltaOptions(opts ...Option) StatsOption
```
WithDeltaOptions passes additional [Option] values to [NewScanner] when
invoked by [ComputeStats].


```go
func WithFilter(expr boolexpr.T) StatsOption
```
WithFilter applies expr to each record before including it in statistics.


```go
func WithFilterExpr(expr string) StatsOption
```
WithFilterExpr parses expr using [ParseFilter] and applies it before
computing statistics.




### Type T
```go
type T struct {
	RefName     string
	RefLength   int64
	RefStart    int64
	RefEnd      int64
	QueryName   string
	QueryLength int64
	QueryStart  int64
	QueryEnd    int64
	Strand      byte // '+' or '-'
	RefReversed bool
	Errors      int64
	SimErrors   int64
	StopCodons  int64
	Deltas      []int64
	Program     Program
	// contains filtered or unexported fields
}
```
T represents a single alignment block from a MUMmer .delta file.

RefStart..RefEnd and QueryStart..QueryEnd are normalized to 0-based,
half-open intervals matching PAF conventions, with Strand indicating
relative orientation ('+' or '-'). RefReversed records that the reference
coordinates were descending in the .delta file, as promer writes them for
alignments in a reverse reading frame of the reference (nucmer always writes
them ascending); the query coordinates were descending if Strand differs
from that. [Writer] uses both to write the coordinates back as they were
read.

### Methods

```go
func (t T) ANIBlock() pafani.Block
```
ANIBlock returns the alignment interval formatted for [pafani.Collector].


```go
func (t T) AlignmentBlockLength() int64
```
AlignmentBlockLength returns the total number of alignment columns (matches,
mismatches, and indels) spanned by the block.


```go
func (t T) AppendCIGAR(b []byte) ([]byte, int64, error)
```
AppendCIGAR appends the PAF/SAM CIGAR string (using M, I, D operators
matching paftools.js delta2paf) for this block to b and returns the total
alignment block length.


```go
func (t T) Filter(expr boolexpr.T) bool
```
Filter evaluates expr against the delta alignment record, returning true
if it matches and false otherwise. Callers filtering many records in a
tight loop should declare a record variable outside their loop and call
expr.Eval(&rec) directly to avoid copying t on every call.


```go
func (t T) Identity() float64
```
Identity returns ResidueMatches() / AlignmentBlockLength(), or 0 if the
block length is zero.


```go
func (t T) QueryCoverage() float64
```
QueryCoverage returns the fraction of QueryLength covered by this block.


```go
func (t T) RefCoverage() float64
```
RefCoverage returns the fraction of RefLength covered by this block.


```go
func (t T) ResidueMatches() int64
```
ResidueMatches returns the estimated number of identical residues/bases
aligned in the block (AlignmentBlockLength - Errors, clamped at 0).
For PROMER records, amino-acid Errors are scaled by 3 to nucleotide units.


```go
func (t T) ToPAF(includeCIGAR bool) (paf.T, error)
```
ToPAF converts the delta alignment block into a PAF record matching the
conventions of minimap2's paftools.js delta2paf (0-based coordinates,
MappingQuality 0, NM:i: tag, and optional cg:Z: CIGAR tag).




### Type Writer
```go
type Writer struct {
	// contains filtered or unexported fields
}
```
Writer formats [T] records back into canonical MUMmer .delta format,
grouping consecutive alignments that share the same reference and query pair
under a single '>' header line.

### Functions

```go
func NewWriter(w io.Writer) *Writer
```
NewWriter returns a Writer writing .delta output to w.



### Methods

```go
func (w *Writer) Flush() error
```
Flush flushes any buffered .delta data to the underlying writer.


```go
func (w *Writer) WriteHeader(hdr Header) error
```
WriteHeader writes the two-line .delta file prologue. It must be called
before WriteRecord, or WriteRecord will emit a default NUCMER header.


```go
func (w *Writer) WriteRecord(rec T) error
```
WriteRecord writes rec in .delta format, emitting a new '>' pair header
whenever the reference or query sequence changes.







