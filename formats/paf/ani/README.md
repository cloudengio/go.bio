# Package [cloudeng.io/bio/formats/paf/ani](https://pkg.go.dev/cloudeng.io/bio/formats/paf/ani?tab=doc)

```go
import cloudeng.io/bio/formats/paf/ani
```

Package ani computes pairwise Average Nucleotide Identity (ANI), unique
query/reference coverage, local identity, and global identity from PAF
alignment streams.

For each (reference, query) sequence pair, alignments can optionally:
  - Recompute block matches from minimap2's de:f: or dv:f: divergence tags
    so gap-compressed divergence replaces exact residue-match ratios.
  - Apply MUMmer's delta-filter (-q then -r) weighted longest increasing
    subsequence (LIS) selection to obtain 1-to-1 non-contained alignment
    chains before merging overlapping intervals for unique coverage.
  - Filter incoming PAF records with a cloudeng.io/bio/formats/paf boolean
    expression and threshold output pairs by minimum coverage and identity.

## Constants
### TSVHeader
```go
const TSVHeader = "reference\tquery\tC\tI_local\tI_global\n"
```
TSVHeader is the tab-delimited header written before [Result.AppendTSV]
rows.



## Functions
### Func Compute
```go
func Compute(ctx context.Context, r io.Reader, opts ...Option) ([]Result, Summary, error)
```
Compute parses PAF alignments from r and returns pairwise ANI results and
summary counts.



## Types
### Type Block
```go
type Block struct {
	QStart  int64
	QEnd    int64
	RStart  int64
	REnd    int64
	Matches int64
	Alen    int64
}
```
Block represents a single alignment interval between a (reference, query)
pair.


### Type Option
```go
type Option func(*options)
```
Option configures [Compute] and [Stream].

### Functions

```go
func WithDeltaFilter(apply bool) Option
```
WithDeltaFilter enables MUMmer delta-filter -q -r (1-to-1 LIS block
filtering) per (reference, query) pair. Default is true.


```go
func WithFilter(expr boolexpr.T) Option
```
WithFilter sets a pre-parsed PAF boolean filter expression applied before
aggregation.


```go
func WithFilterExpr(expr string) Option
```
WithFilterExpr parses expr using [paf.ParseFilter] and filters incoming PAF
records before aggregation.


```go
func WithMinCoverage(minCov float64) Option
```
WithMinCoverage sets the minimum unique query coverage C in [0, 1] required
to emit a pair.


```go
func WithMinIdentity(minID float64) Option
```
WithMinIdentity sets the minimum local identity I_local in [0, 1] required
to emit a pair.


```go
func WithPAFOptions(opts ...paf.Option) Option
```
WithPAFOptions appends options passed to [paf.NewScanner].


```go
func WithProgress(fn func(Progress), interval int64) Option
```
WithProgress registers a periodic progress callback invoked every interval
alignments (defaulting to 1,000,000 if interval <= 0).


```go
func WithSelfDiagonals(emit bool) Option
```
WithSelfDiagonals controls whether missing (seq, seq) pairs with 1.0
coverage and identity are emitted when [WithSequences] is provided. Default
is true.


```go
func WithSequences(seqs *SeqTable) Option
```
WithSequences supplies a pre-loaded sequence table (for example from
[OpenSequences] or [SequencesFromIndex]). Only pairs where both reference
and query exist in seqs are retained, and missing self-diagonals are emitted
when [WithSelfDiagonals] is enabled.


```go
func WithSort(sorted bool) Option
```
WithSort controls whether returned results are sorted deterministically by
(Reference, Query). Default is true.


```go
func WithUseDivergence(use bool) Option
```
WithUseDivergence enables using minimap2's de:f: or dv:f: divergence tag
(when present) to estimate block matches as round(Alen * (1 - dv)). Default
is true.


```go
func WithWorkers(n int) Option
```
WithWorkers sets the number of worker goroutines used to compute per-pair
alignments. Values <= 0 default to runtime.NumCPU.




### Type Progress
```go
type Progress struct {
	Alignments int64
	Pairs      int64
}
```
Progress reports incremental parsing progress to callbacks registered with
[WithProgress].


### Type Result
```go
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
```
Result holds the pairwise alignment coverage and identity metrics computed
for a single (Reference, Query) pair.

### Methods

```go
func (r Result) AppendTSV(b []byte) []byte
```
AppendTSV appends the 5-column tab-delimited summary (reference, query, C,
I_local, I_global) to b without a trailing newline.


```go
func (r Result) ToANI() bioani.T
```
ToANI converts r into a normalized cloudeng.io/bio/formats/ani.T record
(expressing ANI and alignment fractions as percentages in [0, 100]).




### Type SeqTable
```go
type SeqTable struct {
	// contains filtered or unexported fields
}
```
SeqTable maps sequence names to dense integer IDs and records sequence
lengths.

### Functions

```go
func OpenSequences(ctx context.Context, path string) (st *SeqTable, err error)
```
OpenSequences loads sequence names and lengths from path, automatically
detecting FASTA index (.fidx), gzipped or plain FASTA, and .fai/.len files.


```go
func ReadFAI(r io.Reader) (*SeqTable, error)
```
ReadFAI reads sequence names and lengths from a .fai or two-column .len
tab-delimited stream.


```go
func ReadFASTALengths(ctx context.Context, r io.Reader) (*SeqTable, error)
```
ReadFASTALengths streams a plain-text FASTA reader and records the ID and
length of every sequence without retaining sequence bytes.


```go
func SequencesFromIndex(idx *index.T) (*SeqTable, error)
```
SequencesFromIndex constructs a [SeqTable] from a pre-built FASTA index.



### Methods

```go
func (st *SeqTable) Len() int
```
Len returns the number of sequences in the table.




### Type Summary
```go
type Summary struct {
	Alignments         int64 `json:"alignments"`
	FilteredOut        int64 `json:"filtered_out"`
	UnknownSeqs        int64 `json:"unknown_seqs"`
	CandidatePairs     int64 `json:"candidate_pairs"`
	SelfDiagonalsAdded int64 `json:"self_diagonals_added"`
	PairsWritten       int64 `json:"pairs_written"`
}
```
Summary reports counts observed while computing pairwise ANI from a PAF
stream.

### Functions

```go
func Stream(ctx context.Context, r io.Reader, emit func(Result) error, opts ...Option) (Summary, error)
```
Stream computes pairwise ANI results from r and passes each [Result] to
emit.







