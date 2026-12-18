# Package [cloudeng.io/bio/formats/compare](https://pkg.go.dev/cloudeng.io/bio/formats/compare?tab=doc)

```go
import cloudeng.io/bio/formats/compare
```

Package compare provides memory-bounded, hash-sharded comparison between two
large pairwise bioinformatics datasets.

It offers two levels of comparison:
  - [ANI]: compares two pairwise ANI/coverage tables produced by tools such
    as fastANI, skani, BLAST, MUMmer, Mash, sourmash, paf ani, or delta ani,
    reporting pair overlap (shared, only-A, only-B, Jaccard), metric
    difference distributions (mean, MAE, RMSE, median/p95/max abs diff,
    Pearson r, Spearman rho), threshold disagreements, and top outliers.
  - [Alignments]: compares two raw pairwise alignment streams in PAF
    and/or MUMmer .delta format (including cross-tool PAF vs .delta) by
    hashing records by (reference, query) into temporary binary shards
    so multi-gigabyte inputs are compared in bounded memory via per-pair
    merged interval Jaccard overlap, strand agreement, coverage deltas,
    and raw block identity differences.

## Constants
### DefaultShards
```go
// DefaultShards is the default number of hash-partitioned temporary shard
// buckets used when comparing large datasets.
const DefaultShards = 64
```



## Types
### Type ANIOption
```go
type ANIOption func(*aniOptions)
```
ANIOption configures [ANI].

### Functions

```go
func WithAFThreshold(pct float64) ANIOption
```
WithAFThreshold sets the |AF_B - AF_A| threshold (percentage points) counted
in ExceedingThreshold. Default is 5.0.


```go
func WithANIFilterA(expr boolexpr.T) ANIOption
```
WithANIFilterA sets a pre-parsed filter expression for dataset A.


```go
func WithANIFilterB(expr boolexpr.T) ANIOption
```
WithANIFilterB sets a pre-parsed filter expression for dataset B.


```go
func WithANIFilterExprA(expr string) ANIOption
```
WithANIFilterExprA sets a boolean filter string applied to dataset A.


```go
func WithANIFilterExprB(expr string) ANIOption
```
WithANIFilterExprB sets a boolean filter string applied to dataset B.


```go
func WithANIFormatA(f ani.Format) ANIOption
```
WithANIFormatA sets the input format for dataset A (default
[ani.FormatAuto]).


```go
func WithANIFormatB(f ani.Format) ANIOption
```
WithANIFormatB sets the input format for dataset B (default
[ani.FormatAuto]).


```go
func WithANIPairCallback(fn func(ANIPair) error) ANIOption
```
WithANIPairCallback invokes fn for every compared pair across A and B.


```go
func WithANIShards(n int) ANIOption
```
WithANIShards sets the number of temporary hash shard buckets (1 disables
temporary files and compares in memory). Default is [DefaultShards].


```go
func WithANITempDir(dir string) ANIOption
```
WithANITempDir sets the parent directory used for temporary shard files.


```go
func WithANIThreshold(pct float64) ANIOption
```
WithANIThreshold sets the |ANI_B - ANI_A| threshold (percentage points)
counted in ExceedingThreshold. Default is 1.0.


```go
func WithANITopOutliers(n int) ANIOption
```
WithANITopOutliers sets the maximum number of disagreement pairs returned in
[ANIResult.TopOutliers]. Default is 20.


```go
func WithANIWorkers(n int) ANIOption
```
WithANIWorkers sets the number of worker goroutines evaluating shards.




### Type ANIPair
```go
type ANIPair struct {
	Reference   string  `json:"reference"`
	Query       string  `json:"query"`
	InA         bool    `json:"in_a"`
	InB         bool    `json:"in_b"`
	ANIA        float64 `json:"ani_a,omitempty"`
	ANIB        float64 `json:"ani_b,omitempty"`
	DiffANI     float64 `json:"diff_ani,omitempty"`
	AFQueryA    float64 `json:"af_query_a,omitempty"`
	AFQueryB    float64 `json:"af_query_b,omitempty"`
	DiffAFQuery float64 `json:"diff_af_query,omitempty"`
	AFRefA      float64 `json:"af_ref_a,omitempty"`
	AFRefB      float64 `json:"af_ref_b,omitempty"`
	DiffAFRef   float64 `json:"diff_af_ref,omitempty"`
	HasANIA     bool    `json:"-"`
	HasANIB     bool    `json:"-"`
	HasAFQueryA bool    `json:"-"`
	HasAFQueryB bool    `json:"-"`
	HasAFRefA   bool    `json:"-"`
	HasAFRefB   bool    `json:"-"`
	// contains filtered or unexported fields
}
```
ANIPair holds the comparison of a single (Reference, Query) pair across two
ANI datasets A and B.


### Type ANIResult
```go
type ANIResult struct {
	RecordsA           int64         `json:"records_a"`
	RecordsB           int64         `json:"records_b"`
	FilteredOutA       int64         `json:"filtered_out_a"`
	FilteredOutB       int64         `json:"filtered_out_b"`
	DuplicatePairsA    int64         `json:"duplicate_pairs_a"`
	DuplicatePairsB    int64         `json:"duplicate_pairs_b"`
	SharedPairs        int64         `json:"shared_pairs"`
	OnlyAPairs         int64         `json:"only_a_pairs"`
	OnlyBPairs         int64         `json:"only_b_pairs"`
	PairJaccard        float64       `json:"pair_jaccard"`
	ANI                MetricSummary `json:"ani"`
	AlignFractionQuery MetricSummary `json:"align_fraction_query"`
	AlignFractionRef   MetricSummary `json:"align_fraction_ref"`
	TopOutliers        []ANIPair     `json:"top_outliers,omitempty"`
}
```
ANIResult holds the summary and top outliers from comparing two ANI
datasets.

### Functions

```go
func ANI(ctx context.Context, rA, rB io.Reader, opts ...ANIOption) (*ANIResult, error)
```
ANI compares two ANI streams rA and rB using bounded-memory hash sharding on
(Reference, Query).



### Methods

```go
func (r *ANIResult) String() string
```
String returns a human-readable summary of the ANI comparison.




### Type AlignFormat
```go
type AlignFormat string
```
AlignFormat identifies the alignment format of a raw alignment stream.

### Constants
### AlignFormatAuto, AlignFormatPAF, AlignFormatDelta
```go
const (
	// AlignFormatAuto inspects the first two lines to distinguish MUMmer
	// .delta headers from PAF records.
	AlignFormatAuto AlignFormat = "auto"
	// AlignFormatPAF parses the input as Pairwise mApping Format (PAF).
	AlignFormatPAF AlignFormat = "paf"
	// AlignFormatDelta parses the input as MUMmer .delta format.
	AlignFormatDelta AlignFormat = "delta"
)
```




### Type AlignOption
```go
type AlignOption func(*alignOptions)
```
AlignOption configures [Alignments].

### Functions

```go
func WithAlignFilterExprA(expr string) AlignOption
```
WithAlignFilterExprA applies a format-appropriate boolean filter expression
to A.


```go
func WithAlignFilterExprB(expr string) AlignOption
```
WithAlignFilterExprB applies a format-appropriate boolean filter expression
to B.


```go
func WithAlignFormatA(f AlignFormat) AlignOption
```
WithAlignFormatA sets the input format for dataset A (default
[AlignFormatAuto]).


```go
func WithAlignFormatB(f AlignFormat) AlignOption
```
WithAlignFormatB sets the input format for dataset B (default
[AlignFormatAuto]).


```go
func WithAlignPairCallback(fn func(AlignPair) error) AlignOption
```
WithAlignPairCallback invokes fn for every compared pair across A and B.


```go
func WithAlignShards(n int) AlignOption
```
WithAlignShards sets the number of hash-partitioned temporary shard buckets
(1 compares in memory without temporary files). Default is [DefaultShards].


```go
func WithAlignTempDir(dir string) AlignOption
```
WithAlignTempDir sets the parent directory used for temporary shard files.


```go
func WithAlignTopOutliers(n int) AlignOption
```
WithAlignTopOutliers sets the maximum number of disagreement pairs in
[AlignResult.TopOutliers] (default 20).


```go
func WithAlignUseDivergence(useDv bool) AlignOption
```
WithAlignUseDivergence controls whether PAF inputs estimate residue matches
from minimap2 de:f: or dv:f: tags when present (default true).


```go
func WithAlignWorkers(n int) AlignOption
```
WithAlignWorkers sets the number of worker goroutines evaluating shards.


```go
func WithCoverageThreshold(t float64) AlignOption
```
WithCoverageThreshold sets the |CovB - CovA| fraction threshold counted in
ExceedingThreshold (default 0.05).


```go
func WithIdentityThreshold(t float64) AlignOption
```
WithIdentityThreshold sets the |IdB - IdA| fraction threshold counted in
ExceedingThreshold (default 0.01).


```go
func WithMinOutlierBases(n int64) AlignOption
```
WithMinOutlierBases ignores shared pairs whose union base span on both query
and reference is below n when selecting [AlignResult.TopOutliers].




### Type AlignPair
```go
type AlignPair struct {
	Reference        string  `json:"reference"`
	Query            string  `json:"query"`
	RefLength        int64   `json:"ref_length,omitempty"`
	QueryLength      int64   `json:"query_length,omitempty"`
	InA              bool    `json:"in_a"`
	InB              bool    `json:"in_b"`
	BlocksA          int64   `json:"blocks_a"`
	BlocksB          int64   `json:"blocks_b"`
	RefSpanA         int64   `json:"ref_span_a"`
	RefSpanB         int64   `json:"ref_span_b"`
	RefSharedBases   int64   `json:"ref_shared_bases"`
	RefUnionBases    int64   `json:"ref_union_bases"`
	RefJaccard       float64 `json:"ref_jaccard"`
	QuerySpanA       int64   `json:"query_span_a"`
	QuerySpanB       int64   `json:"query_span_b"`
	QuerySharedBases int64   `json:"query_shared_bases"`
	QueryUnionBases  int64   `json:"query_union_bases"`
	QueryJaccard     float64 `json:"query_jaccard"`
	RefCovA          float64 `json:"ref_cov_a,omitempty"`
	RefCovB          float64 `json:"ref_cov_b,omitempty"`
	QueryCovA        float64 `json:"query_cov_a,omitempty"`
	QueryCovB        float64 `json:"query_cov_b,omitempty"`
	IdentityA        float64 `json:"identity_a,omitempty"`
	IdentityB        float64 `json:"identity_b,omitempty"`
	StrandA          string  `json:"strand_a,omitempty"`
	StrandB          string  `json:"strand_b,omitempty"`
	// contains filtered or unexported fields
}
```
AlignPair holds the interval and identity comparison of a single (Reference,
Query) pair across two alignment datasets A and B.


### Type AlignResult
```go
type AlignResult struct {
	FormatA                AlignFormat   `json:"format_a"`
	FormatB                AlignFormat   `json:"format_b"`
	RecordsA               int64         `json:"records_a"`
	RecordsB               int64         `json:"records_b"`
	FilteredOutA           int64         `json:"filtered_out_a"`
	FilteredOutB           int64         `json:"filtered_out_b"`
	SharedPairs            int64         `json:"shared_pairs"`
	OnlyAPairs             int64         `json:"only_a_pairs"`
	OnlyBPairs             int64         `json:"only_b_pairs"`
	PairJaccard            float64       `json:"pair_jaccard"`
	StrandAgree            int64         `json:"strand_agree"`
	StrandDisagree         int64         `json:"strand_disagree"`
	GlobalRefSharedBases   int64         `json:"global_ref_shared_bases"`
	GlobalRefUnionBases    int64         `json:"global_ref_union_bases"`
	GlobalRefJaccard       float64       `json:"global_ref_jaccard"`
	GlobalQuerySharedBases int64         `json:"global_query_shared_bases"`
	GlobalQueryUnionBases  int64         `json:"global_query_union_bases"`
	GlobalQueryJaccard     float64       `json:"global_query_jaccard"`
	RefJaccard             ValueSummary  `json:"ref_jaccard"`
	QueryJaccard           ValueSummary  `json:"query_jaccard"`
	QueryCovDiff           MetricSummary `json:"query_cov_diff"`
	RefCovDiff             MetricSummary `json:"ref_cov_diff"`
	IdentityDiff           MetricSummary `json:"identity_diff"`
	TopOutliers            []AlignPair   `json:"top_outliers,omitempty"`
}
```
AlignResult summarizes the base-level and pair-level agreement between two
large raw alignment datasets (PAF and/or MUMmer .delta).

Global*SharedBases / Global*UnionBases / Global*Jaccard are aggregated
across all pairs (shared, only-A, and only-B). RefJaccard, QueryJaccard,
and the Diff summaries are aggregated across shared pairs.

### Functions

```go
func Alignments(ctx context.Context, rA, rB io.Reader, opts ...AlignOption) (*AlignResult, error)
```
Alignments compares two raw pairwise alignment streams rA and rB (each PAF
or MUMmer .delta, auto-detected if configured) using bounded-memory hash
sharding on (Reference, Query).



### Methods

```go
func (r *AlignResult) String() string
```
String returns a human-readable summary of the alignment comparison.




### Type MetricSummary
```go
type MetricSummary struct {
	Count              int64   `json:"count"`
	MeanA              float64 `json:"mean_a"`
	MeanB              float64 `json:"mean_b"`
	MeanDiff           float64 `json:"mean_diff"`
	MAE                float64 `json:"mae"`
	RMSE               float64 `json:"rmse"`
	MinDiff            float64 `json:"min_diff"`
	MaxDiff            float64 `json:"max_diff"`
	MedianAbsDiff      float64 `json:"median_abs_diff"`
	P95AbsDiff         float64 `json:"p95_abs_diff"`
	MaxAbsDiff         float64 `json:"max_abs_diff"`
	PearsonR           float64 `json:"pearson_r"`
	SpearmanRho        float64 `json:"spearman_rho"`
	ExceedingThreshold int64   `json:"exceeding_threshold,omitempty"`
}
```
MetricSummary summarizes differences between two paired metrics across
shared (reference, query) pairs. Diff is defined as (B - A).


### Type ValueSummary
```go
type ValueSummary struct {
	Count  int64   `json:"count"`
	Mean   float64 `json:"mean"`
	Min    float64 `json:"min"`
	Median float64 `json:"median"`
	P05    float64 `json:"p05"`
	P95    float64 `json:"p95"`
	Max    float64 `json:"max"`
}
```
ValueSummary summarizes a single per-pair metric (such as interval Jaccard)
across shared pairs.





