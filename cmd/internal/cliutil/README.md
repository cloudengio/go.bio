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
0 on success or --help, 130 on SIGINT/SIGTERM, the requested code for an
[*ExitError], and 1 on any other error.

### Func MainWithErrorCode
```go
func MainWithErrorCode(cmdName string, create func(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML, errorCode func(args []string) int)
```
MainWithErrorCode is like [Main], except that errorCode, if non-nil, chooses
the exit code for errors (including flag-parsing errors) that are not an
[*ExitError], given the command-line arguments that follow the program name.
This lets a subcommand with its own exit-code contract, such as 0=match,
1=differ, 2=error, report usage errors consistently.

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

### Func OpenTwoInputsAndOutputs
```go
func OpenTwoInputsAndOutputs(defaultIn io.Reader, defaultOut io.Writer, args []string, outPath, pairsOut string,
	fn func(inA, inB io.Reader, out io.Writer, pairsOut *bufio.Writer) error,
) (err error)
```
OpenTwoInputsAndOutputs opens two inputs named in args (supporting '-'
for one stdin input and transparent gzip detection), checks output path
distinctness against both inputs and an optional pairsOut path, creates
atomic writers when file paths are given, and commits them cleanly.

### Func RunAlignCompare
```go
func RunAlignCompare(ctx context.Context, defaultIn io.Reader, defaultOut io.Writer, cf *AlignCompareFlags, args []string) error
```
RunAlignCompare executes a sharded comparison of two raw alignment files
(PAF and/or MUMmer .delta).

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




### Type AlignCompareFlags
```go
type AlignCompareFlags struct {
	FormatA   flags.Enum[AlignFormatFlag] `subcmd:"format-a,auto,'format of first input: auto, paf, or delta'"`
	FormatB   flags.Enum[AlignFormatFlag] `subcmd:"format-b,auto,'format of second input: auto, paf, or delta'"`
	Expr      string                      `subcmd:"expr,,optional boolean filter expression applied to both inputs"`
	ExprA     string                      `subcmd:"expr-a,,optional boolean filter expression for first input (overrides --expr)"`
	ExprB     string                      `subcmd:"expr-b,,optional boolean filter expression for second input (overrides --expr)"`
	UseDv     bool                        `subcmd:"use-dv,true,use minimap2 de:f: or dv:f: divergence tag on PAF inputs when present"`
	CovThresh float64                     `subcmd:"cov-threshold,0.05,'absolute coverage difference threshold in [0, 1] counted in summary'"`
	IDThresh  float64                     `subcmd:"id-threshold,0.01,'absolute identity difference threshold in [0, 1] counted in summary'"`
	MinBases  int64                       `subcmd:"min-bases,0,minimum union base span for reporting top disagreement outliers"`
	Shards    int                         `subcmd:"shards,64,'number of hash-partitioned temporary shard buckets (1 disables disk sharding)'"`
	TempDir   string                      `subcmd:"temp-dir,,directory for temporary shard files (defaults to system temp dir)"`
	Threads   int                         `subcmd:"threads,0,number of worker goroutines (defaults to CPU count)"`
	Top       int                         `subcmd:"top,20,number of top disagreement pairs to report"`
	PairsOut  string                      `subcmd:"pairs-out,,optional TSV file path to write per-pair comparison metrics"`
	Format    flags.Enum[OutputFormat]    `subcmd:"format,text,output format: text or json"`
	Output    string                      `subcmd:"output,,output file path (defaults to stdout)"`
}
```
AlignCompareFlags holds CLI flags for `paf compare` and `delta compare`.

### Methods

```go
func (cf *AlignCompareFlags) Validate() error
```
Validate checks bounds on AlignCompareFlags.




### Type AlignFormatFlag
```go
type AlignFormatFlag compare.AlignFormat
```
AlignFormatFlag adapts [compare.AlignFormat] for [flags.Enum].

### Methods

```go
func (AlignFormatFlag) EnumValues() map[string]AlignFormatFlag
```
EnumValues implements [flags.EnumValue].




### Type ExitError
```go
type ExitError struct {
	Code int
	Err  error
}
```
ExitError requests a specific process exit code from [Main]. If Err is nil
no message is printed, which suits outcomes such as "inputs differ" that are
reported on stdout rather than being failures.

### Methods

```go
func (e *ExitError) Error() string
```


```go
func (e *ExitError) Unwrap() error
```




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







