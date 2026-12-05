# Package [cloudeng.io/bio/cmd/internal/cliutil](https://pkg.go.dev/cloudeng.io/bio/cmd/internal/cliutil?tab=doc)

```go
import cloudeng.io/bio/cmd/internal/cliutil
```

Package cliutil provides shared I/O, gzip detection, atomic output,
signal-handling, filtering and output-format helpers for cmd/paf and
cmd/ani.

## Functions
### Func BuildANIOptions
```go
func BuildANIOptions(ctx context.Context, af *ANIFlags) ([]pafani.Option, error)
```
BuildANIOptions converts af into [pafani.Option] values (excluding filter
expressions, which depend on the alignment format).

### Func CheckDistinct
```go
func CheckDistinct(inPath, outPath string) error
```
CheckDistinct returns an error if outPath names the same file as inPath.

### Func CreateOutput
```go
func CreateOutput(path string) (io.Writer, func(error) error, error)
```
CreateOutput returns a writer for path and a commit callback that must be
called with the error, if any, from writing the output.

For a regular file, or a path that does not exist, the output is written
to a temporary file in the same directory that commit renames into place
only on a nil error, so that a failure never leaves a partial or truncated
output. The temporary file is created with mode 0666, which the operating
system restricts with the process umask, or with the mode of the file being
replaced. If path is a symbolic link, the file it refers to is replaced, not
the link. Any other existing file, such as a named pipe, and any existing
path under /dev, such as /dev/stdout, is opened and written directly.

### Func ErrorMessage
```go
func ErrorMessage(cmdName string, err error) string
```
ErrorMessage prefixes err with cmdName unless it already carries that
prefix.

### Func InputPath
```go
func InputPath(args []string) string
```
InputPath returns the input file named by args, or "" for stdin.

### Func IsStdio
```go
func IsStdio(path string) bool
```
IsStdio reports whether path refers to stdin or stdout.

### Func ListOperands
```go
func ListOperands(out io.Writer, p *boolexpr.Parser) error
```
ListOperands writes the documentation for each of p's operands to out,
one per line.

### Func Main
```go
func Main(cmdName string, create func(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML)
```
Main runs the CLI built by createCLI with signal handling and exit codes:
0 on success or --help, 130 on SIGINT/SIGTERM, and 1 on error.

### Func OpenInput
```go
func OpenInput(defaultIn io.Reader, path string) (io.Reader, func() error, error)
```
OpenInput opens path (or defaultIn when path == "") and transparently wraps
gzip-compressed streams detected via magic bytes. For owned regular files it
uses [stream.NewReader] to overlap I/O, gzip decompression, and downstream
parsing; caller-owned inputs (defaultIn) and non-regular files are not
prefetched because a stalled producer cannot safely be interrupted on early
close.

### Func WithIO
```go
func WithIO(defaultIn io.Reader, defaultOut io.Writer, args []string, outPath string, fn func(in io.Reader, out io.Writer) error) (err error)
```
WithIO opens the input named by args (stdin if none) and the output named
by outPath (defaultOut if empty), calls fn and then closes both. Gzip input
is detected from its magic number. A file output is written to a temporary
file that is renamed into place only if fn succeeds, so that a failure never
leaves a partial or truncated output.

### Func WriteANIResults
```go
func WriteANIResults(out io.Writer, results []pafani.Result, format ANIOutputFormat) error
```
WriteANIResults formats results to out according to format.

### Func WriteJSON
```go
func WriteJSON(out io.Writer, v any) error
```
WriteJSON writes v to out as indented JSON.



## Types
### Type ANIFlags
```go
type ANIFlags struct {
	Fasta         string                      `subcmd:"fasta,,'optional sequence length or index file (.fidx, .fai, .len, or plain/gzipped FASTA)'"`
	Expr          string                      `subcmd:"expr,,optional boolean filter expression applied before computing ANI"`
	MinCoverage   float64                     `subcmd:"min-coverage,0.0,'minimum unique query coverage in [0, 1] to emit a pair'"`
	MinIdentity   float64                     `subcmd:"min-identity,0.0,'minimum local identity in [0, 1] to emit a pair'"`
	DeltaFilter   bool                        `subcmd:"delta-filter,true,apply MUMmer delta-filter -q -r (1-to-1 LIS block filtering) per pair"`
	Scoring       flags.Enum[ANIScoringFlag]  `subcmd:"scoring,paf2ani,'delta filter scoring: paf2ani (each pair separately, as MobMess paf2ani) or mummer (each sequence, as MUMmer delta-filter -q -r)'"`
	Ties          flags.Enum[ANITiesFlag]     `subcmd:"ties,ordered,'how the delta filter breaks ties: ordered (deterministic), random (as delta-filter; see --seed), or input (by input order, as paf2ani with one thread)'"`
	Seed          uint64                      `subcmd:"seed,1,seed for --ties=random"`
	MaxOverlap    float64                     `subcmd:"max-overlap,100,'maximum overlap of chained alignments, as a percentage of either, for --scoring=mummer (delta-filter -o)'"`
	Epsilon       float64                     `subcmd:"epsilon,-1,'score difference, as a percentage, within which chains are equivalent for --scoring=mummer (delta-filter -e); negative keeps one best chain, otherwise all equivalent chains are kept'"`
	SelfDiagonals bool                        `subcmd:"self-diagonals,true,emit missing 1.0 self-diagonals when --fasta is provided"`
	Threads       int                         `subcmd:"threads,0,number of worker goroutines (defaults to CPU count)"`
	Format        flags.Enum[ANIOutputFormat] `subcmd:"format,tsv,'output format: tsv (reference, query, C, I_local, I_global), ani, or json'"`
	Output        string                      `subcmd:"output,,output file path (defaults to stdout)"`
}
```
ANIFlags holds the CLI flags shared between pairwise ANI commands (`paf ani`
and `delta ani`). Callers apply their own format-specific filter parser to
Expr.

### Methods

```go
func (af *ANIFlags) Validate() error
```
Validate checks ANI flag bounds and ensures Output does not collide with
Fasta.




### Type ANIOutputFormat
```go
type ANIOutputFormat string
```
ANIOutputFormat identifies the output format for pairwise ANI commands.

### Constants
### ANIFormatTSV, ANIFormatANI, ANIFormatJSON
```go
const (
	// ANIFormatTSV writes tab-separated reference, query, C, I_local, I_global rows.
	ANIFormatTSV ANIOutputFormat = "tsv"
	// ANIFormatANI writes 4-column query, reference, ANI percentage, covered fraction rows.
	ANIFormatANI ANIOutputFormat = "ani"
	// ANIFormatJSON writes a JSON array of [pafani.Result] values.
	ANIFormatJSON ANIOutputFormat = "json"
)
```



### Methods

```go
func (ANIOutputFormat) EnumValues() map[string]ANIOutputFormat
```
EnumValues implements [flags.EnumValue].




### Type ANIScoringFlag
```go
type ANIScoringFlag pafani.Scoring
```
ANIScoringFlag adapts [pafani.Scoring] for [flags.Enum].

### Methods

```go
func (ANIScoringFlag) EnumValues() map[string]ANIScoringFlag
```
EnumValues implements [flags.EnumValue].




### Type ANITiesFlag
```go
type ANITiesFlag pafani.TieBreak
```
ANITiesFlag adapts [pafani.TieBreak] for [flags.Enum].

### Methods

```go
func (ANITiesFlag) EnumValues() map[string]ANITiesFlag
```
EnumValues implements [flags.EnumValue].




### Type Filter
```go
type Filter[R any] struct {
	// Expr is the expression that records must match.
	Expr boolexpr.T
	// CountOnly writes only the number of matching records.
	CountOnly bool
	// AppendRecord appends the output form of rec, without a trailing
	// newline, to b.
	AppendRecord func(b []byte, rec *R) []byte
	// AppendRecordErr, if non-nil, is used in preference to AppendRecord
	// and may return an error to abort filtering.
	AppendRecordErr func(b []byte, rec *R) ([]byte, error)
	// Header, if not nil, is called once, after the first record has been
	// scanned or the input has been exhausted, and its result is written
	// before any records.
	Header func() []byte
}
```
Filter writes the records of type R that match an expression.

### Methods

```go
func (f Filter[R]) Run(ctx context.Context, sc *stream.Scanner[R], out io.Writer) error
```
Run scans sc and writes the matching records, or their count, to out.
It returns the scanner's error in preference to any write error.




### Type OutputFormat
```go
type OutputFormat string
```
OutputFormat selects how a command writes its results; it is intended for
use with flags.Enum.

### Constants
### OutputText, OutputJSON
```go
const (
	// OutputText selects human-readable text output.
	OutputText OutputFormat = "text"
	// OutputJSON selects indented JSON output.
	OutputJSON OutputFormat = "json"
)
```



### Methods

```go
func (OutputFormat) EnumValues() map[string]OutputFormat
```
EnumValues implements flags.Enum.







