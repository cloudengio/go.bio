// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"fmt"
	"strconv"

	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

// Filter evaluates expr against the ANI record, returning true if it matches
// and false otherwise. Callers filtering many records should declare the
// record outside their loop and call expr.Eval(&rec) directly to avoid copies.
func (t T) Filter(expr boolexpr.T) bool {
	return expr.Eval(&t)
}

// NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
// filtering ANI records:
//   - query=<glob>, query-re=<regexp>: match Query (globs allow * and ? to match '/')
//   - ref=<glob>, ref-re=<regexp>: match Reference (globs allow * and ? to match '/')
//   - format=<fastani|skani|blast|mummer|mash|sourmash>: match Format
//   - ani=[op]<float>: compare ANI percentage (0..100)
//   - af-query=[op]<float>, af-ref=[op]<float>: compare alignment fraction (%)
//   - dist=[op]<float>: compare Mash distance
//   - pvalue=[op]<float>: compare Mash p-value
//   - fragments=[op]<int>, total-fragments=[op]<int>: compare FastANI fragments
//   - hashes=[op]<int>, total-hashes=[op]<int>: compare Mash hashes
//   - self=<true|false>: match self-comparisons (Query == Reference)
func NewFilterParser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("query", filterutil.NewGlobOperand[T]("query", func(r *T) string { return r.Query }))
	p.RegisterOperand("query-re", filterutil.NewRegexpOperand[T]("query", func(r *T) string { return r.Query }))
	p.RegisterOperand("ref", filterutil.NewGlobOperand[T]("reference", func(r *T) string { return r.Reference }))
	p.RegisterOperand("ref-re", filterutil.NewRegexpOperand[T]("reference", func(r *T) string { return r.Reference }))
	p.RegisterOperand("format", newFormatOperand)

	p.RegisterOperand("ani", filterutil.NewFloatOperand[T]("ANI percentage", func(r *T) float64 { return r.ANI }))
	p.RegisterOperand("af-query", filterutil.NewFloatOperand[T]("query alignment fraction (%)", func(r *T) float64 { return r.AlignFractionQuery }))
	p.RegisterOperand("af-ref", filterutil.NewFloatOperand[T]("reference alignment fraction (%)", func(r *T) float64 { return r.AlignFractionRef }))
	p.RegisterOperand("dist", filterutil.NewFloatOperand[T]("Mash distance", func(r *T) float64 { return r.Distance }))
	p.RegisterOperand("pvalue", filterutil.NewFloatOperand[T]("Mash p-value", func(r *T) float64 { return r.PValue }))

	p.RegisterOperand("fragments", filterutil.NewIntOperand[T]("aligned fragments", func(r *T) int64 { return r.AlignedFragments }))
	p.RegisterOperand("total-fragments", filterutil.NewIntOperand[T]("total fragments", func(r *T) int64 { return r.TotalFragments }))
	p.RegisterOperand("hashes", filterutil.NewIntOperand[T]("matching hashes", func(r *T) int64 { return r.MatchingHashes }))
	p.RegisterOperand("total-hashes", filterutil.NewIntOperand[T]("total hashes", func(r *T) int64 { return r.TotalHashes }))

	p.RegisterOperand("self", newSelfOperand)
	return p
}

var defaultFilterParser = NewFilterParser()

// ParseFilter parses a boolean filter expression for ANI records using
// [NewFilterParser].
func ParseFilter(expr string) (boolexpr.T, error) {
	return defaultFilterParser.Parse(expr)
}

type formatOperand struct {
	filterutil.BaseOperand[T]
	format Format
}

func newFormatOperand(name, val string) boolexpr.Operand {
	return formatOperand{
		BaseOperand: filterutil.BaseOperand[T]{
			Name: name,
			Val:  val,
			Doc:  name + "=<fastani|skani|blast|mummer|mash|sourmash> matches the record format",
		},
	}
}

func (op formatOperand) Prepare() (boolexpr.Operand, error) {
	f, err := ParseFormat(op.Val)
	if err != nil || f == FormatAuto {
		return nil, fmt.Errorf("%s: invalid format %q", op.Name, op.Val)
	}
	op.format = f
	return op, nil
}

func (op formatOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[T](v)
	return ok && rec.Format == op.format
}

type selfOperand struct {
	filterutil.BaseOperand[T]
	want bool
}

func newSelfOperand(name, val string) boolexpr.Operand {
	return selfOperand{
		BaseOperand: filterutil.BaseOperand[T]{
			Name: name,
			Val:  val,
			Doc:  name + "=<true|false> matches self-comparisons (Query == Reference)",
		},
	}
}

func (op selfOperand) Prepare() (boolexpr.Operand, error) {
	b, err := strconv.ParseBool(op.Val)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid bool %q: %w", op.Name, op.Val, err)
	}
	op.want = b
	return op, nil
}

func (op selfOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[T](v)
	return ok && (rec.Query == rec.Reference) == op.want
}
