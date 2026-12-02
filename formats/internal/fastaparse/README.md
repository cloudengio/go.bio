# Package [cloudeng.io/bio/formats/internal/fastaparse](https://pkg.go.dev/cloudeng.io/bio/formats/internal/fastaparse?tab=doc)

```go
import cloudeng.io/bio/formats/internal/fastaparse
```

Package fastaparse provides shared FASTA alphabet validation,
header/sequence line parsing, and streaming record parsing for formats/fasta
and formats/fasta/index.

## Variables
### ErrEmptyHeader, ErrUnexpectedSequence, ErrInvalidSymbol, ErrMultipleRecords, ErrUnknownAlphabet
```go
// ErrEmptyHeader indicates a '>' header line with no sequence identifier.
ErrEmptyHeader = errors.New("empty sequence identifier")
// ErrUnexpectedSequence indicates sequence data before any '>' header line.
ErrUnexpectedSequence = errors.New("sequence data before header")
// ErrInvalidSymbol indicates a sequence byte disallowed by the configured Alphabet.
ErrInvalidSymbol = errors.New("invalid sequence symbol")
// ErrMultipleRecords indicates more than one record in the input to ParseRecord.
ErrMultipleRecords = errors.New("multiple records")
// ErrUnknownAlphabet indicates an unrecognised alphabet name.
ErrUnknownAlphabet = errors.New("unknown alphabet")

```



## Functions
### Func AppendSeqLine
```go
func AppendSeqLine(dst, src []byte, alpha Alphabet, uppercase bool) ([]byte, error)
```
AppendSeqLine appends non-whitespace sequence bytes from src to dst,
validating against alpha and optionally normalizing lowercase ASCII to
uppercase.

### Func ParseHeaderLine
```go
func ParseHeaderLine(line []byte) (id, desc string, err error)
```
ParseHeaderLine extracts the sequence ID and optional description from a '>'
FASTA header line.

### Func Stream
```go
func Stream(ctx context.Context, r io.Reader, alpha Alphabet, uppercase bool, bufSize int, emit func(id, desc string, seq []byte) error) error
```
Stream reads FASTA records sequentially from r, calling emit for each
record. The seq slice passed to emit is reused between calls; emit must copy
it if retained beyond the callback.

### Func ValidSymbol
```go
func ValidSymbol(alpha Alphabet, b byte) bool
```
ValidSymbol reports whether b is allowed under alpha.



## Types
### Type Alphabet
```go
type Alphabet uint8
```
Alphabet selects sequence character validation performed while parsing.

### Constants
### AlphabetAny, AlphabetDNA, AlphabetRNA, AlphabetProtein
```go
const (
	// AlphabetAny accepts any printable non-whitespace ASCII byte (0x21..0x7e).
	AlphabetAny Alphabet = iota
	// AlphabetDNA accepts IUPAC DNA symbols (ACGTNRYSWKMBDHV) and gap characters (-, .).
	AlphabetDNA
	// AlphabetRNA accepts IUPAC RNA symbols (ACGUNRYSWKMBDHV) and gap characters (-, .).
	AlphabetRNA
	// AlphabetProtein accepts IUPAC amino acid symbols (ACDEFGHIKLMNPQRSTVWYBZXUO), stop (*), and gap characters (-, .).
	AlphabetProtein
)
```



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



### Methods

```go
func (a Alphabet) String() string
```
String returns the alphabet's name as accepted by ParseAlphabet.







