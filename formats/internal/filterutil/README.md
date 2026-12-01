# Package [cloudeng.io/bio/formats/internal/filterutil](https://pkg.go.dev/cloudeng.io/bio/formats/internal/filterutil?tab=doc)

```go
import cloudeng.io/bio/formats/internal/filterutil
```

Package filterutil provides shared boolexpr operand implementations for
bioinformatics record types.

## Functions
### Func CompareOrdered
```go
func CompareOrdered[N Number](lhs, rhs N, op CmpOp) bool
```
CompareOrdered compares lhs and rhs using op.

### Func ExtractRecord
```go
func ExtractRecord[R any](v any) (*R, bool)
```
ExtractRecord returns a pointer to the record held by v, avoiding a value
copy of R when v is already *R.

### Func GlobToRegexp
```go
func GlobToRegexp(g string) (string, error)
```
GlobToRegexp converts a glob pattern into an anchored regular expression in
which * and ? match any byte, including '/'.

### Func NewFloatOperand
```go
func NewFloatOperand[R any](desc string, field func(*R) float64) func(name, val string) boolexpr.Operand
```
NewFloatOperand returns an operand factory performing ordered float64
comparisons.

### Func NewGlobOperand
```go
func NewGlobOperand[R any](desc string, field func(*R) string) func(name, val string) boolexpr.Operand
```
NewGlobOperand returns an operand factory matching field against a glob
pattern (supporting '/' inside * and ?).

### Func NewIntOperand
```go
func NewIntOperand[R any](desc string, field func(*R) int64) func(name, val string) boolexpr.Operand
```
NewIntOperand returns an operand factory performing ordered int64
comparisons.

### Func NewOptionalFloatOperand
```go
func NewOptionalFloatOperand[R any](desc string, field func(*R) (float64, bool)) func(name, val string) boolexpr.Operand
```
NewOptionalFloatOperand is like NewFloatOperand for a field that a record
may not carry: field returns false when the value is missing, in which case
the operand never matches, whatever the comparison.

### Func NewOptionalIntOperand
```go
func NewOptionalIntOperand[R any](desc string, field func(*R) (int64, bool)) func(name, val string) boolexpr.Operand
```
NewOptionalIntOperand is like NewIntOperand for a field that a record may
not carry: field returns false when the value is missing, in which case the
operand never matches, whatever the comparison.

### Func NewRegexpOperand
```go
func NewRegexpOperand[R any](desc string, field func(*R) string) func(name, val string) boolexpr.Operand
```
NewRegexpOperand returns an operand factory matching field against a regular
expression.



## Types
### Type BaseOperand
```go
type BaseOperand[R any] struct {
	Name string
	Val  string
	Doc  string
}
```
BaseOperand provides shared Needs, Document, and String implementations for
operands operating on record type R.

### Methods

```go
func (b BaseOperand[R]) Document() string
```
Document returns the operand usage description.


```go
func (b BaseOperand[R]) Needs(typ reflect.Type) bool
```
Needs returns true if typ is R or *R.


```go
func (b BaseOperand[R]) String() string
```
String returns name=val.




### Type CmpOp
```go
type CmpOp int
```
CmpOp identifies an ordered comparison operator.

### Constants
### CmpEq, CmpNe, CmpGe, CmpLe, CmpGt, CmpLt
```go
const (
	CmpEq CmpOp = iota
	CmpNe
	CmpGe
	CmpLe
	CmpGt
	CmpLt
)
```



### Functions

```go
func ParseCmpPrefix(s string) (CmpOp, string)
```
ParseCmpPrefix extracts an optional comparison prefix (==, !=, >=, <=, >,
<) from s, defaulting to CmpEq.




### Type Number
```go
type Number interface{ int64 | float64 }
```
Number is the set of numeric types supported by the comparison operands.





