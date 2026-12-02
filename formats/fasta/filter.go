// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

import (
	"fmt"
	"regexp"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

// Filter evaluates expr against the FASTA record, returning true if it matches
// and false otherwise. Callers filtering many records should declare the
// record outside their loop and call expr.Eval(&rec) directly to avoid copies.
func (t T) Filter(expr boolexpr.T) bool {
	return expr.Eval(&t)
}

// NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
// filtering FASTA records:
//   - id=<glob>, id-re=<regexp>: match sequence ID (globs allow * and ? to match '/')
//   - id-in=<index>: true if sequence ID exists in the FASTA index
//   - desc=<glob>, desc-re=<regexp>: match sequence Description
//   - seq-re=<regexp>: match sequence bytes against a regular expression
//   - seq-in=<index>, seq-rc-in=<index>: true if sequence (or reverse complement) exists in the FASTA index
//   - len=[op]<int>: compare sequence length
//   - gc=[op]<float>: compare GC fraction in [0, 1]
//   - n-count=[op]<int>: compare count of 'N'/'n' bases
//   - n-frac=[op]<float>: compare fraction of 'N'/'n' bases in [0, 1]
//   - gap-count=[op]<int>: compare count of '-' and '.' gap characters
func NewFilterParser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("id", filterutil.NewGlobOperand[T]("sequence ID", func(r *T) string { return r.ID }))
	p.RegisterOperand("id-re", filterutil.NewRegexpOperand[T]("sequence ID", func(r *T) string { return r.ID }))
	p.RegisterOperand("id-in", index.NewIDOperand[T]("sequence ID", func(r *T) string { return r.ID }))
	p.RegisterOperand("desc", filterutil.NewGlobOperand[T]("description", func(r *T) string { return r.Description }))
	p.RegisterOperand("desc-re", filterutil.NewRegexpOperand[T]("description", func(r *T) string { return r.Description }))
	p.RegisterOperand("seq-re", newSeqRegexpOperand)
	p.RegisterOperand("seq-in", index.NewSeqOperand[T]("sequence", func(r *T) []byte { return r.Seq }, false))
	p.RegisterOperand("seq-rc-in", index.NewSeqOperand[T]("sequence", func(r *T) []byte { return r.Seq }, true))

	p.RegisterOperand("len", filterutil.NewIntOperand[T]("sequence length", func(r *T) int64 { return r.Len() }))
	p.RegisterOperand("gc", filterutil.NewFloatOperand[T]("GC content fraction", func(r *T) float64 { return r.GCContent() }))
	p.RegisterOperand("n-count", filterutil.NewIntOperand[T]("N base count", func(r *T) int64 { return r.NCount() }))
	p.RegisterOperand("n-frac", filterutil.NewFloatOperand[T]("N base fraction", func(r *T) float64 { return r.NFraction() }))
	p.RegisterOperand("gap-count", filterutil.NewIntOperand[T]("gap character count", func(r *T) int64 { return r.GapCount() }))
	return p
}

var defaultFilterParser = NewFilterParser()

// ParseFilter parses a boolean filter expression for FASTA records using
// [NewFilterParser].
func ParseFilter(expr string) (boolexpr.T, error) {
	return defaultFilterParser.Parse(expr)
}

type seqRegexpOperand struct {
	filterutil.BaseOperand[T]
	re *regexp.Regexp
}

func newSeqRegexpOperand(name, val string) boolexpr.Operand {
	return seqRegexpOperand{
		BaseOperand: filterutil.BaseOperand[T]{
			Name: name,
			Val:  val,
			Doc:  name + "=<regexp> matches sequence data against a regular expression",
		},
	}
}

func (op seqRegexpOperand) Prepare() (boolexpr.Operand, error) {
	if op.Val == "" {
		return nil, fmt.Errorf("%s: empty regular expression", op.Name)
	}
	re, err := regexp.Compile(op.Val)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid regexp %q: %w", op.Name, op.Val, err)
	}
	op.re = re
	return op, nil
}

func (op seqRegexpOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[T](v)
	if !ok {
		return false
	}
	return op.re.Match(rec.Seq)
}
