// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package filterutil_test

import (
	"reflect"
	"regexp"
	"testing"

	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

type rec struct {
	Name  string
	N     int64
	F     float64
	HasF  bool
	Other string
}

func newParser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("name", filterutil.NewGlobOperand[rec]("name", func(r *rec) string { return r.Name }))
	p.RegisterOperand("name-re", filterutil.NewRegexpOperand[rec]("name", func(r *rec) string { return r.Name }))
	p.RegisterOperand("n", filterutil.NewIntOperand[rec]("n", func(r *rec) int64 { return r.N }))
	p.RegisterOperand("f", filterutil.NewFloatOperand[rec]("f", func(r *rec) float64 { return r.F }))
	p.RegisterOperand("opt-f", filterutil.NewOptionalFloatOperand[rec]("f", func(r *rec) (float64, bool) { return r.F, r.HasF }))
	p.RegisterOperand("opt-n", filterutil.NewOptionalIntOperand[rec]("n", func(r *rec) (int64, bool) { return r.N, r.HasF }))
	return p
}

func TestOperands(t *testing.T) {
	p := newParser()
	r := rec{Name: "m64011/1/ccs", N: 10, F: 0.5, HasF: true}
	missing := rec{Name: "x", N: 10, F: 0.5}
	for _, tc := range []struct {
		expr             string
		want, wantAbsent bool
	}{
		{"name=m64011*", true, false},
		{"name=*/1/*", true, false},
		{"name=m64011", false, false},
		{"name-re='^m6'", true, false},
		{"n=10", true, true},
		{"n=!=10", false, false},
		{"n=>=10", true, true},
		{"n=<10", false, false},
		{"n=>9", true, true},
		{"n=<=9", false, false},
		{"f=0.5", true, true},
		{"f===0.5", true, true},
		{"opt-f=<1", true, false},
		{"opt-f=!=7", true, false},
		{"opt-n=10", true, false},
	} {
		expr, err := p.Parse(tc.expr)
		if err != nil {
			t.Fatalf("Parse(%q): %v", tc.expr, err)
		}
		if got := expr.Eval(&r); got != tc.want {
			t.Errorf("%q: got %v, want %v", tc.expr, got, tc.want)
		}
		if got := expr.Eval(missing); got != tc.wantAbsent {
			t.Errorf("%q on missing: got %v, want %v", tc.expr, got, tc.wantAbsent)
		}
		if expr.Eval("wrong type") || expr.Eval((*rec)(nil)) {
			t.Errorf("%q: matched a wrong type or nil pointer", tc.expr)
		}
	}

	for _, op := range p.ListOperands() {
		if op.Document() == "" || op.String() == "" || !op.Needs(reflect.TypeFor[rec]()) || !op.Needs(reflect.TypeFor[*rec]()) || op.Needs(reflect.TypeFor[string]()) {
			t.Errorf("operand %T: bad Document/String/Needs", op)
		}
	}

	for _, bad := range []string{"name=", "name=[", "name-re=", "name-re=[", "n=x", "n=1.5", "f=x", "opt-f=x", "opt-n=1.5"} {
		if _, err := p.Parse(bad); err == nil {
			t.Errorf("Parse(%q): expected error", bad)
		}
	}
}

func TestParseCmpPrefix(t *testing.T) {
	for _, tc := range []struct {
		in   string
		op   filterutil.CmpOp
		rest string
	}{
		{"5", filterutil.CmpEq, "5"},
		{"==5", filterutil.CmpEq, "5"},
		{"!=5", filterutil.CmpNe, "5"},
		{">=5", filterutil.CmpGe, "5"},
		{"<=5", filterutil.CmpLe, "5"},
		{">5", filterutil.CmpGt, "5"},
		{"<5", filterutil.CmpLt, "5"},
	} {
		op, rest := filterutil.ParseCmpPrefix(tc.in)
		if op != tc.op || rest != tc.rest {
			t.Errorf("ParseCmpPrefix(%q) = %v, %q", tc.in, op, rest)
		}
	}
	if filterutil.CompareOrdered[int64](1, 2, filterutil.CmpOp(99)) {
		t.Error("unknown CmpOp should not match")
	}
}

func TestGlobToRegexp(t *testing.T) {
	for _, tc := range []struct {
		glob    string
		matches []string
		rejects []string
	}{
		{"*", []string{"", "a/b", "a\nb"}, nil},
		{"a?c", []string{"abc", "a/c"}, []string{"ac", "abbc"}},
		{"a.c", []string{"a.c"}, []string{"abc"}},
		{`a\*`, []string{"a*"}, []string{"ab"}},
		{"[abc]x", []string{"ax", "cx"}, []string{"dx"}},
		{"[!abc]x", []string{"dx"}, []string{"ax"}},
		{"[^abc]x", []string{"dx"}, []string{"ax"}},
		{"[]a]", []string{"]", "a"}, []string{"b"}},
		{"[[:digit:]]x", []string{"1x"}, []string{"ax"}},
		{`[a\]`, []string{"a", `\`}, []string{"b"}},
		{"[a^]", []string{"^"}, []string{"b"}},
		{"(x)+", []string{"(x)+"}, []string{"x"}},
	} {
		expr, err := filterutil.GlobToRegexp(tc.glob)
		if err != nil {
			t.Fatalf("GlobToRegexp(%q): %v", tc.glob, err)
		}
		re := regexp.MustCompile(expr)
		for _, m := range tc.matches {
			if !re.MatchString(m) {
				t.Errorf("%q (%s) should match %q", tc.glob, expr, m)
			}
		}
		for _, m := range tc.rejects {
			if re.MatchString(m) {
				t.Errorf("%q (%s) should not match %q", tc.glob, expr, m)
			}
		}
	}
	for _, bad := range []string{`a\`, "[abc", "[!", "[[:alpha", "[]"} {
		if _, err := filterutil.GlobToRegexp(bad); err == nil {
			t.Errorf("GlobToRegexp(%q): expected error", bad)
		}
	}
}
