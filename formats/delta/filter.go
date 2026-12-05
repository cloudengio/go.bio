// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package delta

import (
	"fmt"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

// Filter evaluates expr against the delta alignment record, returning true if it
// matches and false otherwise. Callers filtering many records in a tight loop
// should declare a record variable outside their loop and call expr.Eval(&rec)
// directly to avoid copying t on every call.
func (t T) Filter(expr boolexpr.T) bool {
	return expr.Eval(&t)
}

// NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
// filtering delta alignment records:
//   - rname=<glob>, rname-re=<regexp>: match RefName
//   - rname-in=<index>: true if RefName exists in the FASTA index
//   - qname=<glob>, qname-re=<regexp>: match QueryName
//   - qname-in=<index>: true if QueryName exists in the FASTA index
//   - strand=<+|->: match alignment strand
//   - rlen, rstart, rend, qlen, qstart, qend, errors, sim-errors, stop-codons,
//     alen, matches: integer comparisons supporting optional ==, !=, >=, <=, >, <
//   - identity, qcov, rcov: floating-point comparisons on identity, query
//     coverage, and reference coverage
func NewFilterParser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("rname", filterutil.NewGlobOperand[T]("reference name", func(r *T) string { return r.RefName }))
	p.RegisterOperand("rname-re", filterutil.NewRegexpOperand[T]("reference name", func(r *T) string { return r.RefName }))
	p.RegisterOperand("rname-in", index.NewIDOperand[T]("reference name", func(r *T) string { return r.RefName }))
	p.RegisterOperand("qname", filterutil.NewGlobOperand[T]("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("qname-re", filterutil.NewRegexpOperand[T]("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("qname-in", index.NewIDOperand[T]("query name", func(r *T) string { return r.QueryName }))
	p.RegisterOperand("strand", newStrandOperand)

	p.RegisterOperand("rlen", filterutil.NewIntOperand[T]("RefLength", func(r *T) int64 { return r.RefLength }))
	p.RegisterOperand("rstart", filterutil.NewIntOperand[T]("RefStart", func(r *T) int64 { return r.RefStart }))
	p.RegisterOperand("rend", filterutil.NewIntOperand[T]("RefEnd", func(r *T) int64 { return r.RefEnd }))
	p.RegisterOperand("qlen", filterutil.NewIntOperand[T]("QueryLength", func(r *T) int64 { return r.QueryLength }))
	p.RegisterOperand("qstart", filterutil.NewIntOperand[T]("QueryStart", func(r *T) int64 { return r.QueryStart }))
	p.RegisterOperand("qend", filterutil.NewIntOperand[T]("QueryEnd", func(r *T) int64 { return r.QueryEnd }))
	p.RegisterOperand("errors", filterutil.NewIntOperand[T]("Errors", func(r *T) int64 { return r.Errors }))
	p.RegisterOperand("sim-errors", filterutil.NewIntOperand[T]("SimErrors", func(r *T) int64 { return r.SimErrors }))
	p.RegisterOperand("stop-codons", filterutil.NewIntOperand[T]("StopCodons", func(r *T) int64 { return r.StopCodons }))
	p.RegisterOperand("alen", filterutil.NewIntOperand[T]("AlignmentBlockLength", func(r *T) int64 { return r.AlignmentBlockLength() }))
	p.RegisterOperand("matches", filterutil.NewIntOperand[T]("ResidueMatches", func(r *T) int64 { return r.ResidueMatches() }))

	p.RegisterOperand("identity", filterutil.NewFloatOperand[T]("alignment identity (matches/alen)", (*T).Identity))
	p.RegisterOperand("qcov", filterutil.NewFloatOperand[T]("query coverage ((qend-qstart)/qlen)", (*T).QueryCoverage))
	p.RegisterOperand("rcov", filterutil.NewFloatOperand[T]("reference coverage ((rend-rstart)/rlen)", (*T).RefCoverage))
	return p
}

var defaultFilterParser = NewFilterParser()

// ParseFilter parses a boolean filter expression for delta records using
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
