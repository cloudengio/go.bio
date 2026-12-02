# Package [cloudeng.io/bio/formats/internal/streamutil](https://pkg.go.dev/cloudeng.io/bio/formats/internal/streamutil?tab=doc)

```go
import cloudeng.io/bio/formats/internal/streamutil
```

Package streamutil provides the reader and statistics options, and the
filtered scan loop, shared by the streaming format parsers.

## Variables
### ErrEmptyItems
```go
ErrEmptyItems = errors.New("PopN called with an empty items slice")

```
ErrEmptyItems is returned by a PopN implementation called with an empty
items slice.



## Functions
### Func ScanFiltered
```go
func ScanFiltered[R any](ctx context.Context, sc *stream.Scanner[R], expr boolexpr.T, add func(R)) (filteredOut int64, err error)
```
ScanFiltered consumes sc, calling add for each record that matches expr,
or for every record if expr is empty. It returns the number of records that
did not match and the scanner's error, if any.



## Types
### Type ReaderOptions
```go
type ReaderOptions struct {
	BatchSize  int
	BufferSize int
	StreamOpts []stream.Option
}
```
ReaderOptions holds the options common to all of the format readers.

### Methods

```go
func (o *ReaderOptions) AddStreamOptions(opts ...stream.Option)
```
AddStreamOptions appends opts to StreamOpts.


```go
func (o *ReaderOptions) SetBatchSize(n, def int)
```
SetBatchSize sets BatchSize to n, or to def if n is less than 1.


```go
func (o *ReaderOptions) SetBufferSize(n, def int)
```
SetBufferSize sets BufferSize to n, or to def if n is less than 1.


```go
func (o ReaderOptions) StreamOptions() []stream.Option
```
StreamOptions returns the options to pass to stream.NewScanner or
stream.Iter: the batch size followed by StreamOpts, so that a batch size set
via StreamOpts takes precedence.




### Type StatsOptions
```go
type StatsOptions[O any] struct {

	// FormatOpts are passed to the format package's NewScanner by
	// ComputeStats.
	FormatOpts []O
	// contains filtered or unexported fields
}
```
StatsOptions holds the options common to the ComputeStats and ScanStats
functions of the format packages; O is the format package's reader Option
type.

### Functions

```go
func ResolveStatsOptions[O any, F ~func(*StatsOptions[O])](opts []F, parse func(string) (boolexpr.T, error)) (StatsOptions[O], error)
```
ResolveStatsOptions applies opts and parses any expression set by
SetFilterExpr using parse.



### Methods

```go
func (o *StatsOptions[O]) AddFormatOptions(opts ...O)
```
AddFormatOptions appends opts to FormatOpts.


```go
func (o *StatsOptions[O]) Filter() boolexpr.T
```
Filter returns the filter expression; it is empty if there is no filter.


```go
func (o *StatsOptions[O]) SetFilter(expr boolexpr.T)
```
SetFilter sets the filter expression, replacing any set by SetFilterExpr.


```go
func (o *StatsOptions[O]) SetFilterExpr(expr string)
```
SetFilterExpr sets a filter expression to be parsed by Resolve, replacing
any set by SetFilter.







