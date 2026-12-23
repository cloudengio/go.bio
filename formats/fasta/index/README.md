# Package [cloudeng.io/bio/formats/fasta/index](https://pkg.go.dev/cloudeng.io/bio/formats/fasta/index?tab=doc)

```go
import cloudeng.io/bio/formats/fasta/index
```

Package index builds and queries compact, high-throughput indexes over FASTA
sequence datasets.

Three indexing modes are supported:
  - [ModeFMIndex] (default): an exact FM-Index built with linear-time SA-IS
    suffix array construction, bit-sliced BWT rank checkpoints accelerated
    by hardware popcount (math/bits.OnesCount64), and bounded-step suffix
    array sampling for O(|Q|) exact sequence/subsequence existence,
    counting, and coordinate locating.
  - [ModeKmer]: a 16-bit Binary Fuse Filter (Graf & Lemire, 2022) populated
    with canonical rolling ntHash k-mers for ultra-compact k-mer existence
    and containment screening (~18 bits per distinct k-mer).
  - [ModeIDOnly]: an exact sequence-ID index accelerated by a 16-bit Binary
    Fuse Filter for O(1) negative filtering.

Package index also provides cloudeng.io/cmdutil/boolexpr operands
so sequence and ID existence checks integrate directly with
filtering in packages such as cloudeng.io/bio/formats/paf and
cloudeng.io/bio/formats/fasta.

## Constants
### DefaultKmerSize
```go
const DefaultKmerSize = 31
```
DefaultKmerSize is the default k-mer length used in [ModeKmer].

### DefaultSASampleRate
```go
const DefaultSASampleRate = 32
```



## Variables
### ErrChecksum
```go
ErrChecksum = errors.New("fasta/index: index file checksum mismatch")

```
ErrChecksum is returned by [Read] when an index's contents do not match its
checksum.



## Functions
### Func ClearCache
```go
func ClearCache()
```
ClearCache clears the weak-pointer cache used by [OpenCached].

### Func IsIndex
```go
func IsIndex(br *bufio.Reader) (bool, error)
```
IsIndex reports whether br starts with an index file, as written by
[T.WriteTo], rather than, for example, FASTA text, without consuming any
of it. It checks only the file signature, not the format version, so that
[Read] can report an unsupported version rather than the caller treating the
index as FASTA.

### Func NewIDOperand
```go
func NewIDOperand[R any](desc string, field func(*R) string) func(name, val string) boolexpr.Operand
```
NewIDOperand returns a [boolexpr.Parser] factory for an operand of the form
<name>=<index-path> that returns true when field(rec) exists as a sequence
ID in the FASTA index at <index-path>.

### Func NewIDOperandWithIndex
```go
func NewIDOperandWithIndex[R any](name, desc string, idx *T, field func(*R) string) boolexpr.Operand
```
NewIDOperandWithIndex returns a [boolexpr.Operand] bound directly to an
already-loaded index *T for use in programmatic [boolexpr.New] expressions.

### Func NewSeqOperand
```go
func NewSeqOperand[R any](desc string, field func(*R) []byte, rc bool) func(name, val string) boolexpr.Operand
```
NewSeqOperand returns a [boolexpr.Parser] factory for an operand of the form
<name>=<index-path> that returns true when field(rec) exists in the FASTA
index at <index-path> (checking reverse complement as well when rc is true).

### Func NewSeqOperandWithIndex
```go
func NewSeqOperandWithIndex[R any](name, desc string, idx *T, field func(*R) []byte, rc bool) boolexpr.Operand
```
NewSeqOperandWithIndex returns a [boolexpr.Operand] bound directly to an
already-loaded index *T for use in programmatic [boolexpr.New] expressions.

### Func ReverseComplement
```go
func ReverseComplement(seq []byte) []byte
```
ReverseComplement returns the reverse complement of seq.



## Types
### Type Entry
```go
type Entry struct {
	ID          string
	Description string
	Offset      uint64
	Length      uint64
}
```
Entry records metadata for a single indexed FASTA sequence.


### Type Match
```go
type Match struct {
	ID                string
	Offset            uint64
	ReverseComplement bool
}
```
Match identifies an occurrence of a query sequence inside an indexed record.


### Type Mode
```go
type Mode uint8
```
Mode selects the indexing data structure built from a FASTA dataset.

### Constants
### ModeFMIndex, ModeKmer, ModeIDOnly
```go
const (
	// ModeFMIndex builds an exact FM-Index (SA-IS + bit-sliced BWT + sampled SA)
	// along with the sequence ID index.
	ModeFMIndex Mode = iota
	// ModeKmer builds a 16-bit Binary Fuse Filter over canonical ntHash k-mers
	// along with the sequence ID index. Only k-mers made up entirely of
	// A, C, G, T or U (in either case, with U treated as T) are indexed;
	// k-mers containing N, IUPAC ambiguity codes, gaps or any other byte are
	// skipped, both when building and when querying.
	ModeKmer
	// ModeIDOnly builds only the sequence ID index and metadata table.
	ModeIDOnly
)
```



### Functions

```go
func Modes() []Mode
```
Modes returns all supported indexing modes in a fixed order.


```go
func ParseMode(s string) (Mode, error)
```
ParseMode parses an indexing mode name ("fm", "fmindex", "kmer", or "id").



### Methods

```go
func (m Mode) String() string
```
String returns the mode name ("fm", "kmer", or "id").




### Type Option
```go
type Option func(*options)
```
Option configures [Build].

### Functions

```go
func WithAlphabet(alpha fastaparse.Alphabet) Option
```
WithAlphabet configures sequence validation during [Build].


```go
func WithBufferSize(n int) Option
```
WithBufferSize sets the read buffer size used during [Build].


```go
func WithKmerSize(k int) Option
```
WithKmerSize sets the k-mer length for [ModeKmer] (default
[DefaultKmerSize]). Values less than 1 fail validation in [Build] when
[ModeKmer] is selected.


```go
func WithMode(m Mode) Option
```
WithMode selects the indexing mode (default [ModeFMIndex]).


```go
func WithSASampleRate(rate int) Option
```
WithSASampleRate sets the suffix-array sampling rate for coordinate locating
in [ModeFMIndex]. Must be 0 (disable Locate) or a power of 2 (default 32).


```go
func WithUppercase(uppercase bool) Option
```
WithUppercase controls whether sequences are uppercased before indexing
(default true, enabling case-insensitive lookups across soft-masked FASTA).
[ModeKmer] is always case-insensitive since it only indexes A/C/G/T/U.




### Type T
```go
type T struct {
	// contains filtered or unexported fields
}
```
T is an in-memory sequence and ID index built from a FASTA dataset. T is
safe for concurrent read/lookup calls once built or loaded.

### Functions

```go
func Build(ctx context.Context, r io.Reader, opts ...Option) (*T, error)
```
Build reads FASTA records from r and constructs a FASTA index.


```go
func Open(path string) (*T, error)
```
Open reads an index from path.


```go
func OpenCached(path string) (*T, error)
```
OpenCached loads the index at path, sharing the in-memory *T across callers
(such as multiple operands in the same boolexpr) via weak pointers until GC.


```go
func Read(r io.Reader) (*T, error)
```
Read deserializes an index written by [T.WriteTo] from r. It verifies the
index's checksum and structure, returning an error rather than an index that
could misbehave when queried.



### Methods

```go
func (t *T) Contains(seq []byte) bool
```
Contains reports whether seq exists in the index. In [ModeFMIndex],
this is exact subsequence existence; in [ModeKmer], it checks whether all
of the indexed (A/C/G/T/U-only) k-mers of seq are present in the Binary
Fuse Filter. Always returns false in [ModeIDOnly], for empty queries,
and for queries containing bytes outside 0x21..0x7e.


```go
func (t *T) ContainsKmers(seq []byte, k int, minFraction float64) (hits, total int, ok bool)
```
ContainsKmers evaluates k-mer containment of seq against the index on the
forward strand, returning the matching k-mer count, total k-mers tested,
and whether hits/total >= minFraction. In [ModeKmer], the index's own
k-mer size is always used, only A/C/G/T/U-only k-mers are tested, and both
strands are matched via canonical hashing. In [ModeFMIndex], k defaults to
[DefaultKmerSize] unless k > 0 is passed.


```go
func (t *T) ContainsKmersRC(seq []byte, k int, minFraction float64) (hits, total int, ok bool)
```
ContainsKmersRC behaves like [T.ContainsKmers], except that in [ModeFMIndex]
a k-mer counts as a hit if either it or its reverse complement appears in
the index.


```go
func (t *T) ContainsRC(seq []byte) bool
```
ContainsRC reports whether seq or its reverse complement exists in the
index.


```go
func (t *T) Count(seq []byte) int64
```
Count returns the exact number of occurrences of seq in [ModeFMIndex] (or
0/1 in [ModeKmer]).


```go
func (t *T) CountRC(seq []byte) int64
```
CountRC returns the total occurrences of seq and its reverse complement
(avoiding double-counting palindromic sequences).


```go
func (t *T) Entries() iter.Seq[Entry]
```
Entries returns an iterator over all indexed sequence entries in input
order.


```go
func (t *T) HasID(id string) bool
```
HasID reports whether id is present in the indexed FASTA dataset.


```go
func (t *T) Info(id string) (Entry, bool)
```
Info returns metadata for the first indexed record with the given ID.


```go
func (t *T) KmerSize() int
```
KmerSize returns the configured k-mer size (for [ModeKmer]).


```go
func (t *T) Locate(seq []byte, limit int) []Match
```
Locate returns up to limit exact hit locations (or all hits if limit <= 0)
for seq in [ModeFMIndex]. Returns nil if SA sampling was disabled or mode is
not [ModeFMIndex]. Note that a short query can occur a very large number of
times, so callers should normally pass a limit.


```go
func (t *T) LocateRC(seq []byte, limit int) []Match
```
LocateRC returns up to limit exact hit locations (or all hits if limit <= 0)
on both forward and reverse complement strands in [ModeFMIndex].


```go
func (t *T) Mode() Mode
```
Mode returns the indexing mode used to build t.


```go
func (t *T) NumSeqs() int
```
NumSeqs returns the number of indexed FASTA records.


```go
func (t *T) SASampleRate() int
```
SASampleRate returns the suffix-array sample rate of a [ModeFMIndex] index,
or 0 if it has none, in which case [T.Locate] and [T.LocateRC] return nil.


```go
func (t *T) Save(path string) error
```
Save writes the index atomically to path. The file is created with mode 0644
and synced to stable storage before being renamed into place.


```go
func (t *T) TotalBases() int64
```
TotalBases returns the total sequence length across all indexed records.


```go
func (t *T) WriteTo(w io.Writer) (int64, error)
```
WriteTo serializes the index in a compact binary format to w. The data is
followed by a CRC-32C (Castagnoli) checksum of everything before it.







