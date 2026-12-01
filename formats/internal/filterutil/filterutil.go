// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package filterutil provides shared boolexpr operand implementations for
// bioinformatics record types.
package filterutil

import (
	"fmt"
	"reflect"
	"regexp"
	"strconv"
	"strings"

	"cloudeng.io/cmdutil/boolexpr"
)

// ExtractRecord returns a pointer to the record held by v, avoiding a value
// copy of R when v is already *R.
func ExtractRecord[R any](v any) (*R, bool) {
	switch rec := v.(type) {
	case *R:
		return rec, rec != nil
	case R:
		return &rec, true
	default:
		return nil, false
	}
}

// BaseOperand provides shared Needs, Document, and String implementations for
// operands operating on record type R.
type BaseOperand[R any] struct {
	Name string
	Val  string
	Doc  string
}

// Needs returns true if typ is R or *R.
func (b BaseOperand[R]) Needs(typ reflect.Type) bool {
	return typ == reflect.TypeFor[R]() || typ == reflect.TypeFor[*R]()
}

// Document returns the operand usage description.
func (b BaseOperand[R]) Document() string { return b.Doc }

// String returns name=val.
func (b BaseOperand[R]) String() string { return b.Name + "=" + b.Val }

// CmpOp identifies an ordered comparison operator.
type CmpOp int

const (
	CmpEq CmpOp = iota
	CmpNe
	CmpGe
	CmpLe
	CmpGt
	CmpLt
)

// ParseCmpPrefix extracts an optional comparison prefix (==, !=, >=, <=, >, <)
// from s, defaulting to CmpEq.
func ParseCmpPrefix(s string) (CmpOp, string) {
	switch {
	case strings.HasPrefix(s, ">="):
		return CmpGe, s[2:]
	case strings.HasPrefix(s, "<="):
		return CmpLe, s[2:]
	case strings.HasPrefix(s, "!="):
		return CmpNe, s[2:]
	case strings.HasPrefix(s, "=="):
		return CmpEq, s[2:]
	case strings.HasPrefix(s, ">"):
		return CmpGt, s[1:]
	case strings.HasPrefix(s, "<"):
		return CmpLt, s[1:]
	default:
		return CmpEq, s
	}
}

// CompareOrdered compares lhs and rhs using op.
func CompareOrdered[N int64 | float64](lhs, rhs N, op CmpOp) bool {
	switch op {
	case CmpEq:
		return lhs == rhs
	case CmpNe:
		return lhs != rhs
	case CmpGe:
		return lhs >= rhs
	case CmpLe:
		return lhs <= rhs
	case CmpGt:
		return lhs > rhs
	case CmpLt:
		return lhs < rhs
	default:
		return false
	}
}

// GlobToRegexp converts a glob pattern into an anchored regular expression in
// which * and ? match any byte, including '/'.
func GlobToRegexp(g string) (string, error) {
	var sb strings.Builder
	sb.WriteString(`^(?s:`)
	for i := 0; i < len(g); i++ {
		switch c := g[i]; c {
		case '*':
			sb.WriteString(`.*`)
		case '?':
			sb.WriteString(`.`)
		case '\\':
			if i+1 >= len(g) {
				return "", fmt.Errorf("trailing escape in %q", g)
			}
			i++
			sb.WriteString(regexp.QuoteMeta(g[i : i+1]))
		case '[':
			class, end, err := globClass(g, i)
			if err != nil {
				return "", err
			}
			sb.WriteString(class)
			i = end
		default:
			sb.WriteString(regexp.QuoteMeta(string(c)))
		}
	}
	sb.WriteString(`)$`)
	return sb.String(), nil
}

func globClass(g string, i int) (string, int, error) {
	var sb strings.Builder
	sb.WriteByte('[')
	j := i + 1
	if j < len(g) && (g[j] == '!' || g[j] == '^') {
		sb.WriteByte('^')
		j++
	}
	first := j
	for ; j < len(g); j++ {
		switch c := g[j]; {
		case c == ']' && j > first:
			sb.WriteByte(']')
			return sb.String(), j, nil
		case c == '[' && j+1 < len(g) && g[j+1] == ':':
			end := strings.Index(g[j+2:], ":]")
			if end < 0 {
				return "", 0, fmt.Errorf("unterminated character class name in %q", g)
			}
			sb.WriteString(g[j : j+2+end+2])
			j += 2 + end + 1
		case c == '\\' || c == '[' || c == ']' || c == '^':
			sb.WriteByte('\\')
			sb.WriteByte(c)
		default:
			sb.WriteByte(c)
		}
	}
	return "", 0, fmt.Errorf("unterminated '[' in %q", g)
}

type regexpOperand[R any] struct {
	BaseOperand[R]
	field func(*R) string
	glob  bool
	re    *regexp.Regexp
}

// NewGlobOperand returns an operand factory matching field against a glob
// pattern (supporting '/' inside * and ?).
func NewGlobOperand[R any](desc string, field func(*R) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return regexpOperand[R]{
			BaseOperand: BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  name + "=<glob> matches " + desc + " against a glob pattern",
			},
			field: field,
			glob:  true,
		}
	}
}

// NewRegexpOperand returns an operand factory matching field against a regular
// expression.
func NewRegexpOperand[R any](desc string, field func(*R) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return regexpOperand[R]{
			BaseOperand: BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  name + "=<regexp> matches " + desc + " against a regular expression",
			},
			field: field,
		}
	}
}

func (op regexpOperand[R]) Prepare() (boolexpr.Operand, error) {
	kind, expr := "regexp", op.Val
	if op.glob {
		kind = "glob"
	}
	if op.Val == "" {
		return nil, fmt.Errorf("%s: empty %s pattern", op.Name, kind)
	}
	if op.glob {
		var err error
		if expr, err = GlobToRegexp(op.Val); err != nil {
			return nil, fmt.Errorf("%s: invalid glob %q: %w", op.Name, op.Val, err)
		}
	}
	re, err := regexp.Compile(expr)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid %s %q: %w", op.Name, kind, op.Val, err)
	}
	op.re = re
	return op, nil
}

func (op regexpOperand[R]) Eval(v any) bool {
	rec, ok := ExtractRecord[R](v)
	if !ok {
		return false
	}
	return op.re.MatchString(op.field(rec))
}

type intOperand[R any] struct {
	BaseOperand[R]
	field func(*R) int64
	op    CmpOp
	rhs   int64
}

// NewIntOperand returns an operand factory performing ordered int64 comparisons.
func NewIntOperand[R any](desc string, field func(*R) int64) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return intOperand[R]{
			BaseOperand: BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  name + "=[==|!=|>=|<=|>|<]<int> compares " + desc,
			},
			field: field,
		}
	}
}

func (op intOperand[R]) Prepare() (boolexpr.Operand, error) {
	cmp, numStr := ParseCmpPrefix(op.Val)
	v, err := strconv.ParseInt(numStr, 10, 64)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid integer %q: %w", op.Name, op.Val, err)
	}
	op.op = cmp
	op.rhs = v
	return op, nil
}

func (op intOperand[R]) Eval(v any) bool {
	rec, ok := ExtractRecord[R](v)
	if !ok {
		return false
	}
	return CompareOrdered(op.field(rec), op.rhs, op.op)
}

type floatOperand[R any] struct {
	BaseOperand[R]
	field func(*R) float64
	op    CmpOp
	rhs   float64
}

// NewFloatOperand returns an operand factory performing ordered float64
// comparisons.
func NewFloatOperand[R any](desc string, field func(*R) float64) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return floatOperand[R]{
			BaseOperand: BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  name + "=[==|!=|>=|<=|>|<]<float> compares " + desc,
			},
			field: field,
		}
	}
}

func (op floatOperand[R]) Prepare() (boolexpr.Operand, error) {
	cmp, numStr := ParseCmpPrefix(op.Val)
	v, err := strconv.ParseFloat(numStr, 64)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid float %q: %w", op.Name, op.Val, err)
	}
	op.op = cmp
	op.rhs = v
	return op, nil
}

func (op floatOperand[R]) Eval(v any) bool {
	rec, ok := ExtractRecord[R](v)
	if !ok {
		return false
	}
	return CompareOrdered(op.field(rec), op.rhs, op.op)
}
