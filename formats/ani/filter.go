// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"fmt"
	"strconv"
	"strings"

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
//
// The numeric operands never match a record that does not report the
// metric (see T.Metrics); for example af-query=<50 does not match Mash
// records, which have no alignment fraction.
func NewFilterParser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("query", filterutil.NewGlobOperand[T]("query", func(r *T) string { return r.Query }))
	p.RegisterOperand("query-re", filterutil.NewRegexpOperand[T]("query", func(r *T) string { return r.Query }))
	p.RegisterOperand("ref", filterutil.NewGlobOperand[T]("reference", func(r *T) string { return r.Reference }))
	p.RegisterOperand("ref-re", filterutil.NewRegexpOperand[T]("reference", func(r *T) string { return r.Reference }))
	p.RegisterOperand("format", newFormatOperand)

	p.RegisterOperand("ani", optionalFloat("ANI percentage", MetricANI, func(r *T) float64 { return r.ANI }))
	p.RegisterOperand("af-query", optionalFloat("query alignment fraction (%)", MetricAlignFractionQuery, func(r *T) float64 { return r.AlignFractionQuery }))
	p.RegisterOperand("af-ref", optionalFloat("reference alignment fraction (%)", MetricAlignFractionRef, func(r *T) float64 { return r.AlignFractionRef }))
	p.RegisterOperand("dist", optionalFloat("Mash distance", MetricDistance, func(r *T) float64 { return r.Distance }))
	p.RegisterOperand("pvalue", optionalFloat("Mash p-value", MetricPValue, func(r *T) float64 { return r.PValue }))

	p.RegisterOperand("fragments", optionalInt("aligned fragments", MetricFragments, func(r *T) int64 { return r.AlignedFragments }))
	p.RegisterOperand("total-fragments", optionalInt("total fragments", MetricFragments, func(r *T) int64 { return r.TotalFragments }))
	p.RegisterOperand("hashes", optionalInt("matching hashes", MetricHashes, func(r *T) int64 { return r.MatchingHashes }))
	p.RegisterOperand("total-hashes", optionalInt("total hashes", MetricHashes, func(r *T) int64 { return r.TotalHashes }))

	p.RegisterOperand("self", newSelfOperand)
	return p
}

func optionalFloat(desc string, m Metrics, field func(*T) float64) func(name, val string) boolexpr.Operand {
	return filterutil.NewOptionalFloatOperand(desc, func(r *T) (float64, bool) {
		return field(r), r.Metrics.Has(m)
	})
}

func optionalInt(desc string, m Metrics, field func(*T) int64) func(name, val string) boolexpr.Operand {
	return filterutil.NewOptionalIntOperand(desc, func(r *T) (int64, bool) {
		return field(r), r.Metrics.Has(m)
	})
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
			Doc:  name + "=<" + formatNames("|") + "> matches the record format",
		},
	}
}

// formatNames returns the names of the concrete (non-auto) formats joined
// by sep.
func formatNames(sep string) string {
	names := make([]string, 0, len(formats))
	for _, f := range formats {
		if f != FormatAuto {
			names = append(names, string(f))
		}
	}
	return strings.Join(names, sep)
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
