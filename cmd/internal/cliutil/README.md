# Package [cloudeng.io/bio/cmd/internal/cliutil](https://pkg.go.dev/cloudeng.io/bio/cmd/internal/cliutil?tab=doc)

```go
import cloudeng.io/bio/cmd/internal/cliutil
```

Package cliutil provides shared I/O, gzip detection, atomic output,
signal-handling, filtering and output-format helpers for cmd/paf and
cmd/ani.

## Functions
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

### Func WriteJSON
```go
func WriteJSON(out io.Writer, v any) error
```
WriteJSON writes v to out as indented JSON.



## Types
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







