# Package [cloudeng.io/bio/formats/paf/ani](https://pkg.go.dev/cloudeng.io/bio/formats/paf/ani?tab=doc)

```go
import cloudeng.io/bio/formats/paf/ani
```

Package ani computes pairwise Average Nucleotide Identity (ANI), unique
query/reference coverage, local identity, and global identity from PAF
alignment streams. It implements, and extends, the paf2ani tool of MobMess
(tools/paf2ani).

For each (reference, query) pair, with C the unique coverage of the query
by the pair's alignments, as a fraction of its length, and I_local the
pair's total matches divided by its total alignment length, I_global is C *
I_local. Before they are aggregated, alignments can optionally:
  - Have their matches estimated from minimap2's de:f: or dv:f: divergence
    tag, as round(alen * (1 - divergence)), since minimap2's residue matches
    understate identity for alignments without a CIGAR.
  - Be filtered with a cloudeng.io/bio/formats/paf boolean expression.
  - Be filtered by a delta filter, which keeps the alignments that form
    the best chains along the query (-q) and then along the reference (-r),
    discarding repeats and overlapping alignments.

# Delta filter

The delta filter is named after MUMmer's delta-filter -q -r, and offers two
scorings ([WithScoring]):

  - [ScoringPAF2ANI], the default, is paf2ani's: the alignments of each
    (reference, query) pair are filtered separately, and a chain scores
    the sum of its alignments' matches less, for each pair of consecutive
    alignments that overlap, the overlap times the higher of their
    identities. An alignment cannot follow one that ends at or after its own
    end.
  - [ScoringMUMmer] is delta-filter's: -q chains all of the alignments
    of each query sequence, whichever reference they align to,
    and -r all of those of each reference sequence that -q leaves,
    so that a pair may lose all of its alignments ([Summary.PairsDropped]).
    A chain scores the sum, over its alignments, of the alignment's length
    less its overlap with the previous one, times its identity squared,
    and consecutive alignments may not overlap by more than a percentage
    of either ([WithMaxOverlap], delta-filter -o). Chains whose scores
    are within [WithEpsilon] (delta-filter -e) of the best are all kept.
    The arithmetic is delta-filter's, and the alignments kept are those that
    delta-filter keeps, given the alignments of a delta file converted to
    PAF by paftools.js delta2paf (other than where delta-filter breaks a tie
    at random).

Equally scored alternatives are common, since repeats produce alignments
with the same spans and matches, and both tools break the resulting ties in
ways that depend on the order of their input: paf2ani on the order in which
its threads happen to process the alignments, and delta-filter at random.
[WithTieBreak] selects how ties are broken:

  - [TieOrdered], the default, deterministically, whatever the order of the
    input: it prefers the higher scoring alignment and then the chain whose
    alignments are closest together, as delta-filter does, and then the
    alignment that sorts first by its coordinates.
  - [TieRandom] chooses between equally good chains at random, as
    delta-filter does, reproducibly for a given seed ([WithSeed]).
  - [TieInput] leaves ties to the order of the input, as paf2ani does;
    with [ScoringPAF2ANI] the results are exactly those of paf2ani run with
    a single thread.

The delta filter only selects alignments: [DeltaFilter] reports which of a
slice of records it keeps, so the records kept are in their input order.

# Differences from paf2ani

With [ScoringPAF2ANI] and [TieInput], [Compute] returns paf2ani's results,
except that:
  - A malformed PAF line, tag or sequence-length line is an error, where
    paf2ani skips it.
  - Duplicate sequence names in the FASTA, or sequence-length, file are
    merged, keeping the larger length; paf2ani gives each a separate entry,
    and a self-diagonal.
  - Without a sequence table ([WithSequences]), sequence lengths are taken
    from the PAF records and no self-diagonals are added; paf2ani requires a
    FASTA file.
  - The results are sorted by reference and query ([WithSort]); paf2ani's
    are in no particular order.
  - Minimum coverage and identity must be in [0, 1].
  - Matches and lengths are summed in 64 bits, where paf2ani's 32 bit sums
    can overflow.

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

### Func DeltaFilter
```go
func DeltaFilter(ctx context.Context, recs []paf.T, opts ...Option) ([]bool, error)
```
DeltaFilter reports which of recs the delta filter keeps: kept[i] is true
if recs[i] is kept, so the kept records, taken in order, are in their input
order. The filter is configured by the [WithScoring], [WithTieBreak],
[WithSeed], [WithMaxOverlap], [WithEpsilon], [WithUseDivergence] and
[WithWorkers] options; others are ignored, and the filter is applied whether
or not [WithDeltaFilter] is set.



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
	// contains filtered or unexported fields
}
```
Block represents a single alignment interval between a (reference, query)
pair, in PAF's 0-based, half-open coordinates.


### Type Collector
```go
type Collector struct {
	// contains filtered or unexported fields
}
```
Collector accumulates alignment blocks for (reference, query) pairs and
evaluates pairwise coverage and ANI. It allows callers reading non-PAF
alignment formats (such as MUMmer .delta files) to reuse the same delta
filtering and ANI computation as [Compute].

### Functions

```go
func NewCollector(opts ...Option) (*Collector, error)
```
NewCollector returns a [Collector] configured by opts.



### Methods

```go
func (c *Collector) Add(ref string, refLen int64, qry string, qryLen int64, b Block)
```
Add records a single alignment block between ref (with length refLen) and
qry (with length qryLen). If [WithSequences] was configured, alignments
whose reference or query is absent from the sequence table are counted in
[Summary.UnknownSeqs] and ignored.


```go
func (c *Collector) Compute(ctx context.Context) ([]Result, Summary, error)
```
Compute applies any configured delta filter and returns the pairwise ANI
results and summary counts.


```go
func (c *Collector) Skip()
```
Skip increments the filtered-out alignment counter in the summary.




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
func WithEpsilon(percent float64) Option
```
WithEpsilon sets the score difference, as a percentage of the best score,
within which chains are treated as equivalent with [ScoringMUMmer]
(delta-filter -e). A negative value, the default, keeps only one of the
chains with the best score; otherwise all of the equivalent chains are kept.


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
func WithMaxOverlap(percent float64) Option
```
WithMaxOverlap sets the maximum overlap, as a percentage of the length of
either alignment, of consecutive alignments in a chain with [ScoringMUMmer]
(delta-filter -o). The default is 100.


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
func WithScoring(s Scoring) Option
```
WithScoring selects the delta filter's scoring. The default is
[ScoringPAF2ANI].


```go
func WithSeed(seed uint64) Option
```
WithSeed sets the seed used to break ties at random with [TieRandom].
The default is 1.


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
func WithTieBreak(t TieBreak) Option
```
WithTieBreak selects how the delta filter breaks ties. The default is
[TieOrdered].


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
func (r Result) String() string
```
String returns r formatted by [Result.AppendTSV].


```go
func (r Result) ToANI() bioani.T
```
ToANI converts r into a normalized cloudeng.io/bio/formats/ani.T record
(expressing ANI and alignment fractions as percentages in [0, 100]).




### Type Scoring
```go
type Scoring int
```
Scoring selects how the delta filter scores chains of alignments, and which
alignments compete with each other.

### Constants
### ScoringPAF2ANI, ScoringMUMmer
```go
const (
	// ScoringPAF2ANI is the scoring of MobMess's paf2ani: the alignments of
	// each (reference, query) pair are filtered separately, and a chain
	// scores the sum of its alignments' matches less, for consecutive
	// alignments that overlap, the overlap times the higher of their
	// identities.
	ScoringPAF2ANI Scoring = iota
	// ScoringMUMmer is the scoring of MUMmer's delta-filter -q -r: -q
	// filters all of the alignments of each query sequence, whichever
	// reference they align to, and -r all of those of each reference
	// sequence. A chain scores the sum of each alignment's length, less
	// its overlap with the previous one, times its identity squared;
	// alignments that overlap by more than the maximum overlap
	// ([WithMaxOverlap]) cannot be chained.
	ScoringMUMmer
)
```



### Methods

```go
func (s Scoring) String() string
```
String implements fmt.Stringer.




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
	Alignments     int64 `json:"alignments"`
	FilteredOut    int64 `json:"filtered_out"`
	UnknownSeqs    int64 `json:"unknown_seqs"`
	CandidatePairs int64 `json:"candidate_pairs"`
	// PairsDropped counts the pairs none of whose alignments are kept by
	// the delta filter, which only happens with [ScoringMUMmer].
	PairsDropped       int64 `json:"pairs_dropped"`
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




### Type TieBreak
```go
type TieBreak int
```
TieBreak selects how the delta filter chooses between equally scored
alternatives.

### Constants
### TieOrdered, TieRandom, TieInput
```go
const (
	// TieOrdered breaks ties deterministically: alignments with the same
	// start are ordered by decreasing score, then by their coordinates,
	// matches and length, and only identical alignments by their position
	// in the input; of equally scored chains, the one whose alignments are
	// closest together (MUMmer's diff) is kept, then the one that sorts
	// first. The result does not depend on the order of the input.
	TieOrdered TieBreak = iota
	// TieRandom is TieOrdered, except that one of the equally best chains
	// is chosen at random, as delta-filter does. The choice is reproducible
	// for a given seed ([WithSeed]).
	TieRandom
	// TieInput leaves ties to the order in which the alignments are
	// presented, after an unstable sort by start (and end, or score).
	// With ScoringPAF2ANI it reproduces paf2ani run with a single thread.
	TieInput
)
```



### Methods

```go
func (t TieBreak) String() string
```
String implements fmt.Stringer.







