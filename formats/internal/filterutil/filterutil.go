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
func CompareOrdered[N Number](lhs, rhs N, op CmpOp) bool {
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

// Number is the set of numeric types supported by the comparison operands.
type Number interface{ int64 | float64 }

type numOperand[R any, N Number] struct {
	BaseOperand[R]
	field func(*R) (N, bool)
	kind  string
	op    CmpOp
	rhs   N
}

func newNumOperand[R any, N Number](kind, desc string, field func(*R) (N, bool)) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return numOperand[R, N]{
			BaseOperand: BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  name + "=[==|!=|>=|<=|>|<]<" + kind + "> compares " + desc,
			},
			field: field,
			kind:  kind,
		}
	}
}

// NewIntOperand returns an operand factory performing ordered int64 comparisons.
func NewIntOperand[R any](desc string, field func(*R) int64) func(name, val string) boolexpr.Operand {
	return newNumOperand[R]("int", desc, func(r *R) (int64, bool) { return field(r), true })
}

// NewFloatOperand returns an operand factory performing ordered float64
// comparisons.
func NewFloatOperand[R any](desc string, field func(*R) float64) func(name, val string) boolexpr.Operand {
	return newNumOperand[R]("float", desc, func(r *R) (float64, bool) { return field(r), true })
}

// NewOptionalIntOperand is like NewIntOperand for a field that a record may
// not carry: field returns false when the value is missing, in which case
// the operand never matches, whatever the comparison.
func NewOptionalIntOperand[R any](desc string, field func(*R) (int64, bool)) func(name, val string) boolexpr.Operand {
	return newNumOperand[R]("int", desc, field)
}

// NewOptionalFloatOperand is like NewFloatOperand for a field that a record
// may not carry: field returns false when the value is missing, in which
// case the operand never matches, whatever the comparison.
func NewOptionalFloatOperand[R any](desc string, field func(*R) (float64, bool)) func(name, val string) boolexpr.Operand {
	return newNumOperand[R]("float", desc, field)
}

func (op numOperand[R, N]) Prepare() (boolexpr.Operand, error) {
	cmp, numStr := ParseCmpPrefix(op.Val)
	var rhs N
	switch p := any(&rhs).(type) {
	case *int64:
		v, err := strconv.ParseInt(numStr, 10, 64)
		if err != nil {
			return nil, fmt.Errorf("%s: invalid integer %q: %w", op.Name, op.Val, err)
		}
		*p = v
	case *float64:
		v, err := strconv.ParseFloat(numStr, 64)
		if err != nil {
			return nil, fmt.Errorf("%s: invalid float %q: %w", op.Name, op.Val, err)
		}
		*p = v
	}
	op.op = cmp
	op.rhs = rhs
	return op, nil
}

func (op numOperand[R, N]) Eval(v any) bool {
	rec, ok := ExtractRecord[R](v)
	if !ok {
		return false
	}
	lhs, ok := op.field(rec)
	return ok && CompareOrdered(lhs, op.rhs, op.op)
}
