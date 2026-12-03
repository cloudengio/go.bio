// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package graphml

import (
	"fmt"
	"math"
	"regexp"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

// FilterOption configures [NewFilterParser].
type FilterOption func(*filterConfig)

type filterConfig struct {
	sep string
}

// WithFilterSeparator sets the delimiter used by attr-contains and member-in
// operands (default "|").
func WithFilterSeparator(sep string) FilterOption {
	return func(c *filterConfig) {
		if sep != "" {
			c.sep = sep
		}
	}
}

// Filter evaluates expr against the GraphML record. Callers filtering many
// records should declare a single Record outside their loop and pass &rec to
// expr.Eval directly to avoid per-record interface copies.
func (r Record) Filter(expr boolexpr.T) bool {
	return expr.Eval(&r)
}

// NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
// filtering GraphML [Record] values:
//   - kind=<node|edge>: match element kind
//   - id=<glob>, id-re=<regexp>, id-in=<fidx>: match Node.ID or Edge.ID
//   - source=<glob>, source-re=<regexp>, source-in=<fidx>: match Edge.Source
//   - target=<glob>, target-re=<regexp>, target-in=<fidx>: match Edge.Target
//   - endpoint=<glob>, endpoint-re=<regexp>, endpoint-in=<fidx>: match either Edge.Source or Edge.Target
//   - directed=<true|false>: match edge directedness
//   - has-attr=<name>: true if the element carries attribute name (by attr.name or key id)
//   - attr=<name>[:[==|!=|>=|<=|>|<]<value>]: match attribute by presence, string equality, or numeric comparison
//   - attr-glob=<name>:<glob>, attr-re=<name>:<regexp>: match attribute value by glob or regexp
//   - attr-contains=<name>:<item>: match delimited item inside an attribute (default sep "|")
//   - attr-in=<name>:<fidx>: true if attribute value exists in the FASTA index
//   - member-in=<name>:<fidx>: true if any delimited item of attribute exists in the FASTA index
func NewFilterParser(opts ...FilterOption) *boolexpr.Parser {
	cfg := filterConfig{sep: "|"}
	for _, fn := range opts {
		fn(&cfg)
	}

	p := boolexpr.NewParser()
	p.RegisterOperand("kind", newKindOperand)
	p.RegisterOperand("id", filterutil.NewGlobOperand[Record]("element ID", func(r *Record) string { return r.ID() }))
	p.RegisterOperand("id-re", filterutil.NewRegexpOperand[Record]("element ID", func(r *Record) string { return r.ID() }))
	p.RegisterOperand("id-in", index.NewIDOperand[Record]("element ID", func(r *Record) string { return r.ID() }))

	p.RegisterOperand("source", newEdgeGlobOperand("source node ID", func(e Edge) string { return e.Source }))
	p.RegisterOperand("source-re", newEdgeRegexpOperand("source node ID", func(e Edge) string { return e.Source }))
	p.RegisterOperand("source-in", index.NewIDOperand[Record]("edge source ID", func(r *Record) string {
		if r.Kind != KindEdge {
			return ""
		}
		return r.Edge.Source
	}))

	p.RegisterOperand("target", newEdgeGlobOperand("target node ID", func(e Edge) string { return e.Target }))
	p.RegisterOperand("target-re", newEdgeRegexpOperand("target node ID", func(e Edge) string { return e.Target }))
	p.RegisterOperand("target-in", index.NewIDOperand[Record]("edge target ID", func(r *Record) string {
		if r.Kind != KindEdge {
			return ""
		}
		return r.Edge.Target
	}))

	p.RegisterOperand("endpoint", newEndpointPatternOperand(true))
	p.RegisterOperand("endpoint-re", newEndpointPatternOperand(false))
	p.RegisterOperand("endpoint-in", newEndpointIndexOperand)
	p.RegisterOperand("directed", newDirectedOperand)

	p.RegisterOperand("has-attr", newHasAttrOperand)
	p.RegisterOperand("attr", newAttrOperand)
	p.RegisterOperand("attr-glob", newAttrPatternOperand(true))
	p.RegisterOperand("attr-re", newAttrPatternOperand(false))
	p.RegisterOperand("attr-contains", newAttrContainsOperand(cfg.sep))
	p.RegisterOperand("attr-in", newAttrIndexOperand(false, ""))
	p.RegisterOperand("member-in", newAttrIndexOperand(true, cfg.sep))
	return p
}

var defaultFilterParser = NewFilterParser()

// ParseFilter parses a boolean filter expression for GraphML records using
// [NewFilterParser].
func ParseFilter(expr string) (boolexpr.T, error) {
	return defaultFilterParser.Parse(expr)
}

type kindOperand struct {
	filterutil.BaseOperand[Record]
	kind Kind
}

func newKindOperand(name, val string) boolexpr.Operand {
	return kindOperand{
		BaseOperand: filterutil.BaseOperand[Record]{
			Name: name,
			Val:  val,
			Doc:  name + "=<node|edge> matches the element kind",
		},
	}
}

func (op kindOperand) Prepare() (boolexpr.Operand, error) {
	switch strings.ToLower(strings.TrimSpace(op.Val)) {
	case "node", "nodes":
		op.kind = KindNode
	case "edge", "edges":
		op.kind = KindEdge
	default:
		return nil, fmt.Errorf("%s: invalid kind %q, expected node or edge", op.Name, op.Val)
	}
	return op, nil
}

func (op kindOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	return ok && rec.Kind == op.kind
}

type edgePatternOperand struct {
	filterutil.BaseOperand[Record]
	field func(Edge) string
	glob  bool
	both  bool
	re    *regexp.Regexp
}

func newEdgeGlobOperand(desc string, field func(Edge) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return edgePatternOperand{
			BaseOperand: filterutil.BaseOperand[Record]{
				Name: name,
				Val:  val,
				Doc:  name + "=<glob> matches edge " + desc,
			},
			field: field,
			glob:  true,
		}
	}
}

func newEdgeRegexpOperand(desc string, field func(Edge) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return edgePatternOperand{
			BaseOperand: filterutil.BaseOperand[Record]{
				Name: name,
				Val:  val,
				Doc:  name + "=<regexp> matches edge " + desc,
			},
			field: field,
		}
	}
}

func newEndpointPatternOperand(glob bool) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		kind := "regexp"
		if glob {
			kind = "glob"
		}
		return edgePatternOperand{
			BaseOperand: filterutil.BaseOperand[Record]{
				Name: name,
				Val:  val,
				Doc:  name + "=<" + kind + "> matches either edge source or target ID",
			},
			glob: glob,
			both: true,
		}
	}
}

func compilePattern(name, raw string, glob bool) (*regexp.Regexp, error) {
	kind := "regexp"
	if glob {
		kind = "glob"
	}
	if raw == "" {
		return nil, fmt.Errorf("%s: empty %s pattern", name, kind)
	}
	expr := raw
	if glob {
		var err error
		expr, err = filterutil.GlobToRegexp(raw)
		if err != nil {
			return nil, fmt.Errorf("%s: invalid glob %q: %w", name, raw, err)
		}
	}
	re, err := regexp.Compile(expr)
	if err != nil {
		return nil, fmt.Errorf("%s: invalid %s %q: %w", name, kind, raw, err)
	}
	return re, nil
}

func (op edgePatternOperand) Prepare() (boolexpr.Operand, error) {
	re, err := compilePattern(op.Name, op.Val, op.glob)
	if err != nil {
		return nil, err
	}
	op.re = re
	return op, nil
}

func (op edgePatternOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	if !ok || rec.Kind != KindEdge {
		return false
	}
	if op.both {
		return op.re.MatchString(rec.Edge.Source) || op.re.MatchString(rec.Edge.Target)
	}
	return op.re.MatchString(op.field(rec.Edge))
}

type endpointIndexOperand struct {
	filterutil.BaseOperand[Record]
	idx *index.T
}

func newEndpointIndexOperand(name, val string) boolexpr.Operand {
	return endpointIndexOperand{
		BaseOperand: filterutil.BaseOperand[Record]{
			Name: name,
			Val:  val,
			Doc:  name + "=<index> matches edges where either source or target exists in the FASTA index",
		},
	}
}

func (op endpointIndexOperand) Prepare() (boolexpr.Operand, error) {
	if op.Val == "" {
		return nil, fmt.Errorf("%s: empty index path", op.Name)
	}
	idx, err := index.OpenCached(op.Val)
	if err != nil {
		return nil, fmt.Errorf("%s: %w", op.Name, err)
	}
	op.idx = idx
	return op, nil
}

func (op endpointIndexOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	if !ok || rec.Kind != KindEdge || op.idx == nil {
		return false
	}
	return op.idx.HasID(rec.Edge.Source) || op.idx.HasID(rec.Edge.Target)
}

type directedOperand struct {
	filterutil.BaseOperand[Record]
	want bool
}

func newDirectedOperand(name, val string) boolexpr.Operand {
	return directedOperand{
		BaseOperand: filterutil.BaseOperand[Record]{
			Name: name,
			Val:  val,
			Doc:  name + "=<true|false> matches directed or undirected edges",
		},
	}
}

func (op directedOperand) Prepare() (boolexpr.Operand, error) {
	b, err := strconv.ParseBool(strings.TrimSpace(op.Val))
	if err != nil {
		return nil, fmt.Errorf("%s: invalid boolean %q", op.Name, op.Val)
	}
	op.want = b
	return op, nil
}

func (op directedOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	return ok && rec.Kind == KindEdge && rec.Directed == op.want
}

type attrOperand struct {
	filterutil.BaseOperand[Record]
	presenceOnly bool
	key          string
	hasVal       bool
	wantVal      string
	cmp          filterutil.CmpOp
	hasFloat     bool
	wantFloat    float64
}

func newHasAttrOperand(name, val string) boolexpr.Operand {
	return attrOperand{
		BaseOperand: filterutil.BaseOperand[Record]{
			Name: name,
			Val:  val,
			Doc:  name + "=<attr> matches if the element carries attribute <attr>",
		},
		presenceOnly: true,
	}
}

func newAttrOperand(name, val string) boolexpr.Operand {
	return attrOperand{
		BaseOperand: filterutil.BaseOperand[Record]{
			Name: name,
			Val:  val,
			Doc:  name + "=<attr>[:[==|!=|>=|<=|>|<]<value>] matches attribute presence, string value, or numeric comparison",
		},
	}
}

func isOrderedCmp(c filterutil.CmpOp) bool {
	return c == filterutil.CmpGe || c == filterutil.CmpLe || c == filterutil.CmpGt || c == filterutil.CmpLt
}

func (op attrOperand) Prepare() (boolexpr.Operand, error) {
	key, rest, hasColon := strings.Cut(op.Val, ":")
	if key == "" {
		return nil, fmt.Errorf("%s: empty attribute name in %q", op.Name, op.Val)
	}
	op.key = key
	if !hasColon {
		return op, nil
	}
	if op.presenceOnly {
		return nil, fmt.Errorf("%s: unexpected value in %q, use attr=<name>:<value>", op.Name, op.Val)
	}
	op.hasVal = true
	op.cmp, op.wantVal = filterutil.ParseCmpPrefix(rest)
	if fv, err := strconv.ParseFloat(op.wantVal, 64); err == nil && !math.IsNaN(fv) {
		op.hasFloat, op.wantFloat = true, fv
	}
	if isOrderedCmp(op.cmp) && !op.hasFloat {
		return nil, fmt.Errorf("%s: ordered comparison requires a numeric value: %q", op.Name, op.Val)
	}
	return op, nil
}

func (op attrOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	if !ok {
		return false
	}
	attr, found := rec.Attr(op.key)
	if !found {
		return false
	}
	if !op.hasVal {
		return true
	}
	if op.hasFloat {
		if fv, err := attr.Float(); err == nil && !math.IsNaN(fv) {
			return filterutil.CompareOrdered(fv, op.wantFloat, op.cmp)
		}
	}
	if isOrderedCmp(op.cmp) {
		return false
	}
	return (attr.Value == op.wantVal) == (op.cmp == filterutil.CmpEq)
}

type attrPatternOperand struct {
	filterutil.BaseOperand[Record]
	key  string
	glob bool
	re   *regexp.Regexp
}

func newAttrPatternOperand(glob bool) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		kind := "regexp"
		if glob {
			kind = "glob"
		}
		return attrPatternOperand{
			BaseOperand: filterutil.BaseOperand[Record]{
				Name: name,
				Val:  val,
				Doc:  name + "=<attr>:<" + kind + "> matches an attribute value against a " + kind,
			},
			glob: glob,
		}
	}
}

func (op attrPatternOperand) Prepare() (boolexpr.Operand, error) {
	key, pat, ok := strings.Cut(op.Val, ":")
	if !ok || key == "" {
		return nil, fmt.Errorf("%s: expected <attr>:<pattern>, got %q", op.Name, op.Val)
	}
	re, err := compilePattern(op.Name, pat, op.glob)
	if err != nil {
		return nil, err
	}
	op.key = key
	op.re = re
	return op, nil
}

func (op attrPatternOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	if !ok {
		return false
	}
	val, found := rec.Value(op.key)
	return found && op.re.MatchString(val)
}

type attrContainsOperand struct {
	filterutil.BaseOperand[Record]
	key  string
	sep  string
	item string
}

func newAttrContainsOperand(sep string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return attrContainsOperand{
			BaseOperand: filterutil.BaseOperand[Record]{
				Name: name,
				Val:  val,
				Doc:  name + "=<attr>:<item> matches if delimiter-separated attribute <attr> contains <item>",
			},
			sep: sep,
		}
	}
}

func (op attrContainsOperand) Prepare() (boolexpr.Operand, error) {
	key, item, ok := strings.Cut(op.Val, ":")
	if !ok || key == "" || item == "" {
		return nil, fmt.Errorf("%s: expected <attr>:<item>, got %q", op.Name, op.Val)
	}
	op.key = key
	op.item = item
	return op, nil
}

func (op attrContainsOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	if !ok {
		return false
	}
	val, found := rec.Value(op.key)
	if !found || val == "" {
		return false
	}
	for tok := range strings.SplitSeq(val, op.sep) {
		if strings.TrimSpace(tok) == op.item {
			return true
		}
	}
	return false
}

type attrIndexOperand struct {
	filterutil.BaseOperand[Record]
	key   string
	split bool
	sep   string
	idx   *index.T
}

func newAttrIndexOperand(split bool, sep string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		doc := name + "=<attr>:<index> matches if attribute <attr> exists in the FASTA index"
		if split {
			doc = name + "=<attr>:<index> matches if any delimited member of <attr> exists in the FASTA index"
		}
		return attrIndexOperand{
			BaseOperand: filterutil.BaseOperand[Record]{
				Name: name,
				Val:  val,
				Doc:  doc,
			},
			split: split,
			sep:   sep,
		}
	}
}

func (op attrIndexOperand) Prepare() (boolexpr.Operand, error) {
	key, path, ok := strings.Cut(op.Val, ":")
	if !ok || key == "" || path == "" {
		return nil, fmt.Errorf("%s: expected <attr>:<index>, got %q", op.Name, op.Val)
	}
	idx, err := index.OpenCached(path)
	if err != nil {
		return nil, fmt.Errorf("%s: %w", op.Name, err)
	}
	op.key = key
	op.idx = idx
	return op, nil
}

func (op attrIndexOperand) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[Record](v)
	if !ok || op.idx == nil {
		return false
	}
	val, found := rec.Value(op.key)
	if !found || val == "" {
		return false
	}
	if !op.split {
		return op.idx.HasID(val)
	}
	for tok := range strings.SplitSeq(val, op.sep) {
		id := strings.TrimSpace(tok)
		if id != "" && op.idx.HasID(id) {
			return true
		}
	}
	return false
}
