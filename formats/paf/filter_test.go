// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf_test

import (
	"context"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/paf"
)

func TestFilter(t *testing.T) {
	ctx := context.Background()
	var records []paf.T
	for rec, err := range paf.Iter(ctx, strings.NewReader(samplePAF)) {
		if err != nil {
			t.Fatal(err)
		}
		records = append(records, rec)
	}
	if len(records) != 3 {
		t.Fatalf("got %d records, want 3", len(records))
	}

	tests := []struct {
		expr string
		want []bool
	}{
		{"qname=read1", []bool{true, false, false}},
		{"qname=read*", []bool{true, true, true}},
		{"qname-re='^read[12]$'", []bool{true, true, false}},
		{"tname=chr1", []bool{true, false, true}},
		{"tname-re='chr[23]'", []bool{false, true, false}},
		{"strand=+", []bool{true, false, true}},
		{"strand=-", []bool{false, true, false}},
		{"qlen=>=500", []bool{true, true, false}},
		{"qlen=>500", []bool{true, false, false}},
		{"qstart=0", []bool{false, true, false}},
		{"qend=<=500", []bool{false, true, true}},
		{"tlen===500000", []bool{true, false, true}},
		{"tstart=<1000", []bool{true, false, false}},
		{"tend=!=2500", []bool{true, false, true}},
		{"matches=>=490", []bool{true, true, false}},
		{"alen=>500", []bool{true, false, false}},
		{"mapq=>=60 && mapq=<255", []bool{true, false, false}},
		{"mapq=255 || mapq=0", []bool{false, true, true}},
		{"identity=>=0.97", []bool{false, true, false}},
		{"qcov=>=0.98", []bool{true, true, false}},
		{"has-tag=cg", []bool{true, false, false}},
		{"tag=cg", []bool{true, false, false}},
		{"tag=tp:P", []bool{true, false, false}},
		{"tag=tp:A:P", []bool{true, false, false}},
		{"tag=NM:<=10", []bool{false, true, false}},
		{"tag=dv:<0.02", []bool{true, false, false}},
		{"tname=chr1 && mapq=>=30 && !strand=-", []bool{true, false, false}},
		{"(tname=chr1 && mapq=0) || tag=NM:10", []bool{false, true, true}},
		{"tag=tp:!=P", []bool{false, false, false}},
		{"tag=NM:!=10", []bool{false, false, false}},
		{"tag=NM:<10.5", []bool{false, true, false}},
		{"tag=cg:!=1M", []bool{true, false, false}},
		{"qname=read[!2]", []bool{true, false, true}},
		{"qname=read?", []bool{true, true, true}},
		{"", []bool{false, false, false}},
	}

	for _, tc := range tests {
		expr, err := paf.ParseFilter(tc.expr)
		if err != nil {
			t.Fatalf("ParseFilter(%q) failed: %v", tc.expr, err)
		}
		for i, rec := range records {
			if got := rec.Filter(expr); got != tc.want[i] {
				t.Errorf("expr %q on record %d: got %v, want %v", tc.expr, i, got, tc.want[i])
			}
		}
	}
}

func TestFilterPointerAndTypeChecks(t *testing.T) {
	rec, err := paf.Parse("read1\t1000\t0\t1000\t+\tchr1\t5000\t0\t1000\t950\t1000\t60\ttp:A:P")
	if err != nil {
		t.Fatal(err)
	}
	expr, err := paf.ParseFilter("qname=read1 && qlen=1000 && identity=>0.9 && has-tag=tp && tag=tp:P")
	if err != nil {
		t.Fatal(err)
	}
	if !expr.Needs(rec) || !expr.Needs(&rec) {
		t.Fatal("expected expr.Needs to return true for paf.T and *paf.T")
	}
	if expr.Needs("not a paf record") {
		t.Fatal("expected expr.Needs to return false for string")
	}
	if !expr.Eval(&rec) {
		t.Fatal("expected expr.Eval(&rec) to return true")
	}
	var nilPtr *paf.T
	if expr.Eval(nilPtr) {
		t.Fatal("expected expr.Eval((*paf.T)(nil)) to return false")
	}
	if expr.Eval("wrong type") {
		t.Fatal("expected expr.Eval(string) to return false")
	}
	// Zero-length divisions should return 0 rather than NaN/Inf.
	zeroRec := paf.T{QueryName: "z", Strand: '+', TargetName: "t"}
	zeroExpr, err := paf.ParseFilter("identity=0 && qcov=0")
	if err != nil {
		t.Fatal(err)
	}
	if !zeroRec.Filter(zeroExpr) {
		t.Fatal("expected zero-length record to have identity=0 and qcov=0")
	}
}

func TestFilterParserDocsAndErrors(t *testing.T) {
	p := paf.NewFilterParser()
	ops := p.ListOperands()
	if len(ops) == 0 {
		t.Fatal("expected registered operands")
	}
	for _, op := range ops {
		if op.Document() == "" || op.String() == "" {
			t.Errorf("operand %T has empty Document() or String()", op)
		}
		if !op.Needs(reflect.TypeFor[paf.T]()) {
			t.Errorf("operand %s does not Need paf.T", op.String())
		}
	}

	badExprs := []string{
		"qname=",
		"qname=[",
		"qname-re=",
		"qname-re=[",
		"strand=*",
		"qlen=abc",
		"identity=abc",
		"has-tag=x",
		"has-tag=NM:10",
		"tag=x",
		"tag=tp:>=P",
		"qname=read\\",
		"qname=read[]",
		"qname=read[[:alpha]",
		"qname=read[[:nope:]]",
		"unknown=1",
	}
	for _, expr := range badExprs {
		if _, err := paf.ParseFilter(expr); err == nil {
			t.Errorf("ParseFilter(%q): expected error, got nil", expr)
		}
	}
}

func TestFilterGlobMatchesSlash(t *testing.T) {
	rec, err := paf.Parse("m64011_190830_220126/1/ccs\t1000\t0\t1000\t+\tchrUn/alt\t5000\t0\t1000\t950\t1000\t60")
	if err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		expr string
		want bool
	}{
		{"qname=m64011*", true},
		{"qname=m64011_*/ccs", true},
		{"qname=*/1/*", true},
		{"qname=m64011", false},
		{"tname=chrUn?alt", true},
		{"tname=chr[A-Z]n/*", true},
		{"qname=m64011_190830_220126/1/ccs.", false},
		{`qname=m64011_190830_220126/1/cc\s`, true},
		{"qname=m64011[]_]*", true},
		{"qname=m[[:digit:]][[:digit:]]011*", true},
		{"qname=m[^0-9]*", false},
		{"tname=chrUn[!/]alt", false},
	} {
		expr, err := paf.ParseFilter(tc.expr)
		if err != nil {
			t.Fatalf("ParseFilter(%q): %v", tc.expr, err)
		}
		if got := rec.Filter(expr); got != tc.want {
			t.Errorf("%q: got %v, want %v", tc.expr, got, tc.want)
		}
	}
}

func TestExprUsesTags(t *testing.T) {
	for _, tc := range []struct {
		expr string
		want bool
	}{
		{"qname=read1", false},
		{"mapq=>=30 && strand=+", false},
		{"tag=NM:<=5", true},
		{"has-tag=tp", true},
		{"qname=read1 || !has-tag=cg", true},
	} {
		expr, err := paf.ParseFilter(tc.expr)
		if err != nil {
			t.Fatalf("ParseFilter(%q): %v", tc.expr, err)
		}
		if got := paf.ExprUsesTags(expr); got != tc.want {
			t.Errorf("ExprUsesTags(%q) = %v, want %v", tc.expr, got, tc.want)
		}
	}
}

func TestFilterWithFASTAIndex(t *testing.T) {
	ctx := context.Background()
	idx, err := index.Build(ctx, strings.NewReader(">chr1\nACGT\n>read2\nTTAA\n"), index.WithMode(index.ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	idxPath := filepath.Join(t.TempDir(), "ref.fidx")
	if err := idx.Save(idxPath); err != nil {
		t.Fatal(err)
	}

	exprT, err := paf.ParseFilter("tname-in=" + idxPath)
	if err != nil {
		t.Fatal(err)
	}
	exprQ, err := paf.ParseFilter("qname-in=" + idxPath)
	if err != nil {
		t.Fatal(err)
	}

	r1 := paf.T{QueryName: "read1", TargetName: "chr1"}
	r2 := paf.T{QueryName: "read2", TargetName: "chr2"}
	if !r1.Filter(exprT) || r1.Filter(exprQ) {
		t.Fatalf("unexpected index filter match on r1")
	}
	if r2.Filter(exprT) || !r2.Filter(exprQ) {
		t.Fatalf("unexpected index filter match on r2")
	}
}
