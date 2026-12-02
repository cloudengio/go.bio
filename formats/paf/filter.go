// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf

import (
	"fmt"
	"reflect"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

var tagType = reflect.TypeFor[Tag]()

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
//   - qname-in=<index>: true if QueryName exists in the FASTA index
//   - tname=<glob>, tname-re=<regexp>: match TargetName
//   - tname-in=<index>: true if TargetName exists in the FASTA index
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
	p.RegisterOperand("qname", filterutil.NewGlobOperand[T]("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("qname-re", filterutil.NewRegexpOperand[T]("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("qname-in", index.NewIDOperand[T]("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("tname", filterutil.NewGlobOperand[T]("target name", func(r *T) string { return r.TargetName }))
	p.RegisterOperand("tname-re", filterutil.NewRegexpOperand[T]("target name", func(r *T) string { return r.TargetName }))
	p.RegisterOperand("tname-in", index.NewIDOperand[T]("target name", func(r *T) string { return r.TargetName }))
	p.RegisterOperand("strand", newStrandOperand)

	p.RegisterOperand("qlen", filterutil.NewIntOperand[T]("QueryLength", func(r *T) int64 { return r.QueryLength }))
	p.RegisterOperand("qstart", filterutil.NewIntOperand[T]("QueryStart", func(r *T) int64 { return r.QueryStart }))
	p.RegisterOperand("qend", filterutil.NewIntOperand[T]("QueryEnd", func(r *T) int64 { return r.QueryEnd }))
	p.RegisterOperand("tlen", filterutil.NewIntOperand[T]("TargetLength", func(r *T) int64 { return r.TargetLength }))
	p.RegisterOperand("tstart", filterutil.NewIntOperand[T]("TargetStart", func(r *T) int64 { return r.TargetStart }))
	p.RegisterOperand("tend", filterutil.NewIntOperand[T]("TargetEnd", func(r *T) int64 { return r.TargetEnd }))
	p.RegisterOperand("matches", filterutil.NewIntOperand[T]("ResidueMatches", func(r *T) int64 { return r.ResidueMatches }))
	p.RegisterOperand("alen", filterutil.NewIntOperand[T]("AlignmentBlockLength", func(r *T) int64 { return r.AlignmentBlockLength }))
	p.RegisterOperand("mapq", filterutil.NewIntOperand[T]("MappingQuality", func(r *T) int64 { return int64(r.MappingQuality) }))

	p.RegisterOperand("identity", filterutil.NewFloatOperand[T]("alignment identity (matches/alen)", (*T).Identity))
	p.RegisterOperand("qcov", filterutil.NewFloatOperand[T]("query coverage ((qend-qstart)/qlen)", (*T).QueryCoverage))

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

type strandOperand struct {
	filterutil.BaseOperand[T]
	strand byte
}

func newStrandOperand(name, val string) boolexpr.Operand {
	return strandOperand{
		BaseOperand: filterutil.BaseOperand[T]{
			Name: name,
			Val:  val,
			Doc:  name + "=<+|-> matches the alignment strand",
		},
	}
}

func (op strandOperand) Prepare() (boolexpr.Operand, error) {
	if op.Val != "+" && op.Val != "-" {
		return nil, fmt.Errorf("%s: invalid strand %q, expected '+' or '-'", op.Name, op.Val)
	}
	op.strand = op.Val[0]
	return op, nil
}

func (op strandOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[T](v)
	return ok && rec.Strand == op.strand
}

// newHasTagOperand returns a tagOperand that only tests for the presence of
// a tag; it is equivalent to tag=<key> but rejects a value.
func newHasTagOperand(name, val string) boolexpr.Operand {
	return tagOperand{
		BaseOperand: filterutil.BaseOperand[T]{
			Name: name,
			Val:  val,
			Doc:  name + "=<key> matches if the optional tag is present",
		},
		presenceOnly: true,
	}
}

type tagOperand struct {
	filterutil.BaseOperand[T]
	presenceOnly bool
	key          string
	hasVal       bool
	wantVal      string // value with any comparison prefix removed
	cmp          filterutil.CmpOp
	hasInt       bool
	wantInt      int64
	hasFloat     bool
	wantFlt      float64
}

// Needs reports that, in addition to T, a tagOperand needs the record's
// optional tags; see ExprUsesTags.
func (op tagOperand) Needs(typ reflect.Type) bool {
	return typ == tagType || op.BaseOperand.Needs(typ)
}

func newTagOperand(name, val string) boolexpr.Operand {
	return tagOperand{
		BaseOperand: filterutil.BaseOperand[T]{
			Name: name,
			Val:  val,
			Doc:  name + "=<key>[:[==|!=|>=|<=|>|<]<value>] matches an optional tag by presence, value, or comparison",
		},
	}
}

func isOrdered(c filterutil.CmpOp) bool {
	return c == filterutil.CmpGe || c == filterutil.CmpLe || c == filterutil.CmpGt || c == filterutil.CmpLt
}

func (op tagOperand) Prepare() (boolexpr.Operand, error) {
	key, rest, hasColon := strings.Cut(op.Val, ":")
	if len(key) != 2 {
		return nil, fmt.Errorf("%s: tag key %q must be 2 characters", op.Name, key)
	}
	op.key = key
	if !hasColon {
		return op, nil
	}
	if op.presenceOnly {
		return nil, fmt.Errorf("%s: unexpected value in %q, use tag=<key>:<value>", op.Name, op.Val)
	}
	op.hasVal = true
	op.cmp, op.wantVal = filterutil.ParseCmpPrefix(rest)
	if iv, err := strconv.ParseInt(op.wantVal, 10, 64); err == nil {
		op.hasInt, op.wantInt = true, iv
	}
	if fv, err := strconv.ParseFloat(op.wantVal, 64); err == nil {
		op.hasFloat, op.wantFlt = true, fv
	}
	if isOrdered(op.cmp) && !op.hasFloat {
		return nil, fmt.Errorf("%s: ordered comparison requires a numeric value: %q", op.Name, op.Val)
	}
	return op, nil
}

func (op tagOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[T](v)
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
				return filterutil.CompareOrdered(iv, op.wantInt, op.cmp)
			}
			return filterutil.CompareOrdered(float64(iv), op.wantFlt, op.cmp)
		case 'f':
			fv, err := tag.Float()
			return err == nil && filterutil.CompareOrdered(fv, op.wantFlt, op.cmp)
		}
	}
	if isOrdered(op.cmp) {
		return false
	}
	match := tag.Value == op.wantVal || string(tag.Type)+":"+tag.Value == op.wantVal
	return match == (op.cmp == filterutil.CmpEq)
}
