# Package [cloudeng.io/bio/formats/internal/textstream](https://pkg.go.dev/cloudeng.io/bio/formats/internal/textstream?tab=doc)

```go
import cloudeng.io/bio/formats/internal/textstream
```

Package textstream provides shared line-reading and string-interning helpers
for streaming bioinformatics format parsers.

## Functions
### Func ReadLine
```go
func ReadLine(br *bufio.Reader, lineBuf *[]byte, lineNum *int) (line []byte, eof bool, err error)
```
ReadLine reads the next line from br using lineBuf as fallback storage when
a line exceeds br's buffer size, incrementing *lineNum on each line read.

### Func TrimLineEnding
```go
func TrimLineEnding(line []byte) []byte
```
TrimLineEnding strips a trailing \n and optional preceding \r from line.



## Types
### Type Interner
```go
type Interner struct {
	// contains filtered or unexported fields
}
```
Interner caches distinct byte slices as Go strings up to a fixed capacity to
avoid repeated heap allocations for recurring identifiers.

### Functions

```go
func NewInterner(capacity int) *Interner
```
NewInterner returns a new Interner with the given maximum capacity, or nil
if capacity <= 0.



### Methods

```go
func (in *Interner) Get(b []byte) string
```
Get returns an interned string equal to b, or allocates string(b). It is
safe to call on a nil receiver.


```go
func (in *Interner) GetString(s string) string
```
GetString returns an interned string equal to s. It is safe to call on a nil
receiver.







