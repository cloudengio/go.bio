// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf

import (
	"fmt"
	"reflect"
	"regexp"
	"strconv"
	"strings"

	"cloudeng.io/cmdutil/boolexpr"
)

var (
	tType    = reflect.TypeFor[T]()
	tPtrType = reflect.TypeFor[*T]()
	tagType  = reflect.TypeFor[Tag]()
)

// ExprUsesTags reports whether expr contains an operand (tag or has-tag) that
// inspects optional tags. Such expressions never match records parsed with
// WithSkipTags(true).
func ExprUsesTags(expr boolexpr.T) bool {
	return expr.NeedsType(tagType)
}

// Filter evaluates expr against the PAF record, returning true if it matches
// and false otherwise. Each call allocates a copy of t; callers filtering
// many records should instead declare the record outside their loop and call
// expr.Eval(&rec) directly.
func (t T) Filter(expr boolexpr.T) bool {
	return expr.Eval(&t)
}

// NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
// filtering PAF records:
//   - qname=<glob>, qname-re=<regexp>: match QueryName. Glob patterns support
//     *, ? and [...] (with [!...] for negation) and, unlike path.Match, *
//     and ? also match '/', as is common in PacBio and ONT read names.
//   - tname=<glob>, tname-re=<regexp>: match TargetName
//   - strand=<+|->: match Strand
//   - qlen, qstart, qend, tlen, tstart, tend, matches, alen, mapq: integer
//     comparisons supporting optional ==, !=, >=, <=, >, < prefixes
//   - identity, qcov: floating-point comparisons on alignment identity
//     (ResidueMatches/AlignmentBlockLength) and query coverage
//     ((QueryEnd-QueryStart)/QueryLength)
//   - has-tag=<key>: true if the record has an optional tag with key
//   - tag=<key>[:<value>]: match an optional tag by presence, exact value,
//     TYPE:VALUE, or comparison (e.g., tag=NM:<=5, tag=tp:P, tag=tp:!=S).
//     Ordered comparisons (>=, <=, >, <) require a numeric value and match
//     only 'i' and 'f' tags; == and != also apply to non-numeric values.
func NewFilterParser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("qname", newGlobOperand("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("qname-re", newRegexpOperand("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("tname", newGlobOperand("target name", func(r *T) string { return r.TargetName }))
	p.RegisterOperand("tname-re", newRegexpOperand("target name", func(r *T) string { return r.TargetName }))
	p.RegisterOperand("strand", newStrandOperand)

	p.RegisterOperand("qlen", newIntOperand("QueryLength", func(r *T) int64 { return r.QueryLength }))
	p.RegisterOperand("qstart", newIntOperand("QueryStart", func(r *T) int64 { return r.QueryStart }))
	p.RegisterOperand("qend", newIntOperand("QueryEnd", func(r *T) int64 { return r.QueryEnd }))
	p.RegisterOperand("tlen", newIntOperand("TargetLength", func(r *T) int64 { return r.TargetLength }))
	p.RegisterOperand("tstart", newIntOperand("TargetStart", func(r *T) int64 { return r.TargetStart }))
	p.RegisterOperand("tend", newIntOperand("TargetEnd", func(r *T) int64 { return r.TargetEnd }))
	p.RegisterOperand("matches", newIntOperand("ResidueMatches", func(r *T) int64 { return r.ResidueMatches }))
	p.RegisterOperand("alen", newIntOperand("AlignmentBlockLength", func(r *T) int64 { return r.AlignmentBlockLength }))
	p.RegisterOperand("mapq", newIntOperand("MappingQuality", func(r *T) int64 { return int64(r.MappingQuality) }))

	p.RegisterOperand("identity", newFloatOperand("alignment identity (matches/alen)", (*T).Identity))
	p.RegisterOperand("qcov", newFloatOperand("query coverage ((qend-qstart)/qlen)", (*T).QueryCoverage))

	p.RegisterOperand("has-tag", newHasTagOperand)
	p.RegisterOperand("tag", newTagOperand)
	return p
}

var defaultFilterParser = NewFilterParser()

// ParseFilter parses a boolean filter expression for PAF records using
// [NewFilterParser].
func ParseFilter(expr string) (boolexpr.T, error) {
	return defaultFilterParser.Parse(expr)
}

// extractRecord returns a pointer to the record held by v, avoiding a copy
// of T for each operand evaluated.
func extractRecord(v any) (*T, bool) {
	switch rec := v.(type) {
	case *T:
		return rec, rec != nil
	case T:
		return &rec, true
	default:
		return nil, false
	}
}

type baseOperand struct {
	name string
	val  string
	doc  string
}

func (b baseOperand) Needs(typ reflect.Type) bool { return typ == tType || typ == tPtrType }
func (b baseOperand) Document() string            { return b.doc }
func (b baseOperand) String() string              { return b.name + "=" + b.val }

func newGlobOperand(desc string, field func(*T) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return regexpOperand{
			baseOperand: baseOperand{
				name: name,
				val:  val,
				doc:  name + "=<glob> matches " + desc + " against a glob pattern",
			},
			field: field,
			glob:  true,
		}
	}
}

// globToRegexp converts a glob pattern into an anchored regular expression
// in which * and ? match any byte, including '/'.
func globToRegexp(g string) (string, error) {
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

// globClass converts the bracket expression that starts at g[i] == '[' into
// a regexp character class, returning it and the index of the closing ']'.
// It supports negation with '!' or '^', a literal ']' as the first member,
// ranges and POSIX classes such as [:alpha:].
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

type regexpOperand struct {
	baseOperand
	field func(*T) string
	glob  bool
	re    *regexp.Regexp
}

func newRegexpOperand(desc string, field func(*T) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return regexpOperand{
			baseOperand: baseOperand{
				name: name,
				val:  val,
				doc:  name + "=<regexp> matches " + desc + " against a regular expression",
			},
			field: field,
		}
	}
}

func (op regexpOperand) Prepare() (boolexpr.Operand, error) {
	kind, expr := "regexp", op.val
	if op.glob {
		kind = "glob"
	}
	if op.val == "" {
		return nil, fmt.Errorf("%s: empty %s pattern", op.name, kind)
	}
	if op.glob {
		var err error
		if expr, err = globToRegexp(op.val); err != nil {
			return nil, fmt.Errorf("%s: invalid glob %q: %w", op.name, op.val, err)
		}
	}
	re, err := regexp.Compile(expr)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid %s %q: %w", op.name, kind, op.val, err)
	}
	op.re = re
	return op, nil
}

func (op regexpOperand) Eval(v any) bool {
	rec, ok := extractRecord(v)
	if !ok {
		return false
	}
	return op.re.MatchString(op.field(rec))
}

type strandOperand struct {
	baseOperand
	strand byte
}

func newStrandOperand(name, val string) boolexpr.Operand {
	return strandOperand{
		baseOperand: baseOperand{
			name: name,
			val:  val,
			doc:  name + "=<+|-> matches the alignment strand",
		},
	}
}

func (op strandOperand) Prepare() (boolexpr.Operand, error) {
	if op.val != "+" && op.val != "-" {
		return nil, fmt.Errorf("%s: invalid strand %q, expected '+' or '-'", op.name, op.val)
	}
	op.strand = op.val[0]
	return op, nil
}

func (op strandOperand) Eval(v any) bool {
	rec, ok := extractRecord(v)
	return ok && rec.Strand == op.strand
}

type cmpOp int

const (
	cmpEq cmpOp = iota
	cmpNe
	cmpGe
	cmpLe
	cmpGt
	cmpLt
)

func parseCmpPrefix(s string) (cmpOp, string) {
	switch {
	case strings.HasPrefix(s, ">="):
		return cmpGe, s[2:]
	case strings.HasPrefix(s, "<="):
		return cmpLe, s[2:]
	case strings.HasPrefix(s, "!="):
		return cmpNe, s[2:]
	case strings.HasPrefix(s, "=="):
		return cmpEq, s[2:]
	case strings.HasPrefix(s, ">"):
		return cmpGt, s[1:]
	case strings.HasPrefix(s, "<"):
		return cmpLt, s[1:]
	default:
		return cmpEq, s
	}
}

func compareOrdered[N int64 | float64](lhs, rhs N, op cmpOp) bool {
	switch op {
	case cmpEq:
		return lhs == rhs
	case cmpNe:
		return lhs != rhs
	case cmpGe:
		return lhs >= rhs
	case cmpLe:
		return lhs <= rhs
	case cmpGt:
		return lhs > rhs
	case cmpLt:
		return lhs < rhs
	default:
		return false
	}
}

type intOperand struct {
	baseOperand
	field func(*T) int64
	op    cmpOp
	rhs   int64
}

func newIntOperand(desc string, field func(*T) int64) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return intOperand{
			baseOperand: baseOperand{
				name: name,
				val:  val,
				doc:  name + "=[==|!=|>=|<=|>|<]<int> compares " + desc,
			},
			field: field,
		}
	}
}

func (op intOperand) Prepare() (boolexpr.Operand, error) {
	cmp, numStr := parseCmpPrefix(op.val)
	v, err := strconv.ParseInt(numStr, 10, 64)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid integer %q: %w", op.name, op.val, err)
	}
	op.op = cmp
	op.rhs = v
	return op, nil
}

func (op intOperand) Eval(v any) bool {
	rec, ok := extractRecord(v)
	if !ok {
		return false
	}
	return compareOrdered(op.field(rec), op.rhs, op.op)
}

type floatOperand struct {
	baseOperand
	field func(*T) float64
	op    cmpOp
	rhs   float64
}

func newFloatOperand(desc string, field func(*T) float64) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return floatOperand{
			baseOperand: baseOperand{
				name: name,
				val:  val,
				doc:  name + "=[==|!=|>=|<=|>|<]<float> compares " + desc,
			},
			field: field,
		}
	}
}

func (op floatOperand) Prepare() (boolexpr.Operand, error) {
	cmp, numStr := parseCmpPrefix(op.val)
	v, err := strconv.ParseFloat(numStr, 64)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid float %q: %w", op.name, op.val, err)
	}
	op.op = cmp
	op.rhs = v
	return op, nil
}

func (op floatOperand) Eval(v any) bool {
	rec, ok := extractRecord(v)
	if !ok {
		return false
	}
	return compareOrdered(op.field(rec), op.rhs, op.op)
}

// newHasTagOperand returns a tagOperand that only tests for the presence of
// a tag; it is equivalent to tag=<key> but rejects a value.
func newHasTagOperand(name, val string) boolexpr.Operand {
	return tagOperand{
		baseOperand: baseOperand{
			name: name,
			val:  val,
			doc:  name + "=<key> matches if the optional tag is present",
		},
		presenceOnly: true,
	}
}

type tagOperand struct {
	baseOperand
	presenceOnly bool
	key          string
	hasVal       bool
	wantVal      string // value with any comparison prefix removed
	cmp          cmpOp
	hasInt       bool
	wantInt      int64
	hasFloat     bool
	wantFlt      float64
}

// Needs reports that, in addition to T, a tagOperand needs the record's
// optional tags; see ExprUsesTags.
func (op tagOperand) Needs(typ reflect.Type) bool {
	return typ == tagType || op.baseOperand.Needs(typ)
}

func newTagOperand(name, val string) boolexpr.Operand {
	return tagOperand{
		baseOperand: baseOperand{
			name: name,
			val:  val,
			doc:  name + "=<key>[:[==|!=|>=|<=|>|<]<value>] matches an optional tag by presence, value, or comparison",
		},
	}
}

func isOrdered(c cmpOp) bool {
	return c == cmpGe || c == cmpLe || c == cmpGt || c == cmpLt
}

func (op tagOperand) Prepare() (boolexpr.Operand, error) {
	key, rest, hasColon := strings.Cut(op.val, ":")
	if len(key) != 2 {
		return nil, fmt.Errorf("%s: tag key %q must be 2 characters", op.name, key)
	}
	op.key = key
	if !hasColon {
		return op, nil
	}
	if op.presenceOnly {
		return nil, fmt.Errorf("%s: unexpected value in %q, use tag=<key>:<value>", op.name, op.val)
	}
	op.hasVal = true
	op.cmp, op.wantVal = parseCmpPrefix(rest)
	if iv, err := strconv.ParseInt(op.wantVal, 10, 64); err == nil {
		op.hasInt, op.wantInt = true, iv
	}
	if fv, err := strconv.ParseFloat(op.wantVal, 64); err == nil {
		op.hasFloat, op.wantFlt = true, fv
	}
	if isOrdered(op.cmp) && !op.hasFloat {
		return nil, fmt.Errorf("%s: ordered comparison requires a numeric value: %q", op.name, op.val)
	}
	return op, nil
}

func (op tagOperand) Eval(v any) bool {
	rec, ok := extractRecord(v)
	if !ok {
		return false
	}
	tag, found := rec.Tag(op.key)
	if !found {
		return false
	}
	if !op.hasVal {
		return true
	}
	if op.hasFloat {
		switch tag.Type {
		case 'i':
			iv, err := tag.Int()
			if err != nil {
				return false
			}
			if op.hasInt {
				return compareOrdered(iv, op.wantInt, op.cmp)
			}
			return compareOrdered(float64(iv), op.wantFlt, op.cmp)
		case 'f':
			fv, err := tag.Float()
			return err == nil && compareOrdered(fv, op.wantFlt, op.cmp)
		}
	}
	if isOrdered(op.cmp) {
		return false
	}
	match := tag.Value == op.wantVal || string(tag.Type)+":"+tag.Value == op.wantVal
	return match == (op.cmp == cmpEq)
}
