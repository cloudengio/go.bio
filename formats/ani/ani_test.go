// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani_test

import (
	"context"
	"errors"
	"math"
	"reflect"
	"strings"
	"testing"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/ani"
)

const (
	fastANIData = "" +
		"q1.fa\tref1.fa\t98.5\t490\t500\n" +
		"q1.fa\tq1.fa\t100.0\t500\t500\n"

	skaniData = "" +
		"Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n" +
		"genomes/ecoli/ref1.fa\tgenomes/ecoli/q1.fa\t97.25\t88.5\t91.0\tcontig_r1\tcontig_q1\n" +
		"genomes/other/ref2.fa\tgenomes/ecoli/q1.fa\t82.10\t40.0\t45.0\tcontig_r2\tcontig_q1\n"

	blastHeaderData = "" +
		"Query\tReference\tANI\tAF1->2\tAF2->1\n" +
		"g1\tg2\t96.4\t80.0\t79.5\n"

	mummerHeaderData = "" +
		"GENOME1\tGENOME2\tANI1->2\tANI2->1\tAF1->2\tAF2->1\n" +
		"g1\tg2\t96.0\t96.5\t85.0\t84.0\n"

	mashData = "" +
		"ref1.fa\tq1.fa\t0.025\t1e-100\t850/1000\n" +
		"ref2.fa\tq1.fa\t0.15\t0.001\t200/1000\n"

	sourmashData = "" +
		"similarity,name,filename,md5,query_filename,query_name,query_md5,ani\n" +
		"0.95,ref1,ref1.fa,abc,q1.fa,q1,def,0.985\n" +
		"0.50,ref2,ref2.fa,ghi,q1.fa,q1,def,0.88\n"
)

func readAllANI(t *testing.T, data string, opts ...ani.Option) []ani.T {
	t.Helper()
	var got []ani.T
	for rec, err := range ani.Iter(context.Background(), strings.NewReader(data), opts...) {
		if err != nil {
			t.Fatalf("Iter error: %v", err)
		}
		got = append(got, rec)
	}
	return got
}

func TestParseFastANIAndMash(t *testing.T) {
	got := readAllANI(t, fastANIData, ani.WithFormat(ani.FormatAuto), ani.WithBatchSize(1))
	if len(got) != 2 || got[0].Format != ani.FormatFastANI {
		t.Fatalf("unexpected fastani result: %+v", got)
	}
	if got[0].Query != "q1.fa" || got[0].Reference != "ref1.fa" || got[0].ANI != 98.5 || math.Abs(got[0].AlignFractionQuery-98.0) > 1e-9 {
		t.Fatalf("unexpected fastani record: %+v", got[0])
	}

	mash := readAllANI(t, mashData, ani.WithFormat(ani.FormatAuto))
	if len(mash) != 2 || mash[0].Format != ani.FormatMash {
		t.Fatalf("unexpected mash result: %+v", mash)
	}
	if math.Abs(mash[0].ANI-97.5) > 1e-9 || mash[0].MatchingHashes != 850 || mash[0].TotalHashes != 1000 {
		t.Fatalf("unexpected mash record: %+v", mash[0])
	}
}

func TestParseSkaniBlastMummerSourmash(t *testing.T) {
	sk := readAllANI(t, skaniData)
	if len(sk) != 2 || sk[0].Format != ani.FormatSkani || sk[0].RefName != "contig_r1" {
		t.Fatalf("unexpected skani result: %+v", sk)
	}

	bl := readAllANI(t, blastHeaderData, ani.WithFormat(ani.FormatBLAST))
	if len(bl) != 1 || bl[0].Format != ani.FormatBLAST || bl[0].ANI != 96.4 {
		t.Fatalf("unexpected blast result: %+v", bl)
	}

	mu := readAllANI(t, mummerHeaderData, ani.WithFormat(ani.FormatMUMmer))
	if len(mu) != 1 || math.Abs(mu[0].ANI-96.25) > 1e-9 {
		t.Fatalf("unexpected mummer result: %+v", mu)
	}

	sm := readAllANI(t, sourmashData)
	if len(sm) != 2 || sm[0].Format != ani.FormatSourmash || math.Abs(sm[0].ANI-98.5) > 1e-9 {
		t.Fatalf("unexpected sourmash result: %+v", sm)
	}
}

func TestAppendTextRoundTrip(t *testing.T) {
	// Normalized output from AppendText (both 3-col Mash/BLAST and float 5-col)
	// must parse back cleanly under FormatAuto.
	for _, src := range []struct {
		name string
		data string
	}{
		{"fastani", fastANIData},
		{"skani", skaniData},
		{"mash", mashData},
		{"sourmash", sourmashData},
	} {
		t.Run(src.name, func(t *testing.T) {
			orig := readAllANI(t, src.data)
			var sb strings.Builder
			for _, rec := range orig {
				sb.WriteString(rec.String())
				sb.WriteByte('\n')
			}
			rt := readAllANI(t, sb.String())
			if len(rt) != len(orig) {
				t.Fatalf("round-trip count = %d, want %d", len(rt), len(orig))
			}
			for i := range orig {
				if rt[i].Query != orig[i].Query || rt[i].Reference != orig[i].Reference || math.Abs(rt[i].ANI-orig[i].ANI) > 1e-3 {
					t.Fatalf("record %d mismatch: got %+v, want %+v", i, rt[i], orig[i])
				}
			}
		})
	}
}

func TestHeaderValidationAndNAHandling(t *testing.T) {
	// Genome literally named "NA" must be kept, while metric "NA" is ignored.
	sk := "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\nNA\tq1\t0\tNA\tNA\n"
	recs := readAllANI(t, sk)
	if len(recs) != 1 || recs[0].Reference != "NA" || recs[0].Query != "q1" || recs[0].Distance != 1.0 {
		t.Fatalf("unexpected record: %+v", recs)
	}

	// Missing required columns in header must fail.
	badHdr := "foo\tbar\tbaz\n1\t2\t3\n"
	sc := ani.NewScanner(strings.NewReader(badHdr), ani.WithFormat(ani.FormatSkani))
	defer sc.Close()
	if sc.Scan(context.Background()) {
		t.Fatal("expected Scan to fail on invalid skani header")
	}
	if sc.Err() == nil {
		t.Fatal("expected error for invalid skani header")
	}
}

func TestParseLineAndScannerOptions(t *testing.T) {
	ctx := context.Background()

	rec, err := ani.ParseLine(ani.FormatFastANI, []byte("q1\tref1\t99.1\t100\t100\r\n"))
	if err != nil {
		t.Fatal(err)
	}
	if rec.ANI != 99.1 {
		t.Fatalf("ANI = %v, want 99.1", rec.ANI)
	}

	sk, err := ani.ParseLine(ani.FormatSkani, []byte("ref1\tq1\t95.5\t80.0\t85.0\trname\tqname"))
	if err != nil || sk.RefName != "rname" || sk.QueryName != "qname" {
		t.Fatalf("skani positional failed: %+v, %v", sk, err)
	}
	bl, err := ani.ParseLine(ani.FormatBLAST, []byte("q1\tref1\t94.2\t70.0\t75.0"))
	if err != nil || bl.AlignFractionQuery != 70.0 || bl.AlignFractionRef != 75.0 {
		t.Fatalf("blast positional failed: %+v, %v", bl, err)
	}

	if _, err := ani.ParseFormat("unknown"); err == nil {
		t.Fatal("expected error for unknown format")
	}
	for _, s := range []string{"auto", "fastani", "skani", "blast", "mummer", "mash", "sourmash"} {
		if _, err := ani.ParseFormat(s); err != nil {
			t.Fatalf("ParseFormat(%q) failed: %v", s, err)
		}
	}

	sc := ani.NewScanner(strings.NewReader("\n"+fastANIData),
		ani.WithPrefetch(0),
		ani.WithBufferSize(16),
		ani.WithInternCapacity(1),
		ani.WithStreamOptions(stream.WithBatchSize(1)),
	)
	defer sc.Close()
	var n int
	for sc.Scan(ctx) {
		n++
	}
	if err := sc.Err(); err != nil || n != 2 {
		t.Fatalf("Scanner n=%d err=%v", n, err)
	}
}

type errReader struct {
	data string
	pos  int
	err  error
}

func (e *errReader) Read(p []byte) (int, error) {
	if e.pos >= len(e.data) {
		return 0, e.err
	}
	n := copy(p, e.data[e.pos:])
	e.pos += n
	return n, nil
}

func TestReaderErrors(t *testing.T) {
	ctx := context.Background()

	// Empty input.
	if got := readAllANI(t, ""); len(got) != 0 {
		t.Fatalf("expected 0 records on empty input, got %d", len(got))
	}

	// Mid-stream parse error includes line number and yields earlier record.
	bad := "q1\tref1\t98.5\t490\t500\nbadline\n"
	var got []ani.T
	var gotErr error
	for rec, err := range ani.Iter(ctx, strings.NewReader(bad), ani.WithBatchSize(4)) {
		if err != nil {
			gotErr = err
			break
		}
		got = append(got, rec)
	}
	if len(got) != 1 || gotErr == nil || !strings.Contains(gotErr.Error(), "line 2") {
		t.Fatalf("got=%d err=%v", len(got), gotErr)
	}

	// I/O error.
	boom := errors.New("read error")
	sc := ani.NewScanner(&errReader{data: "q1\tref1\t98.5\t490\t500\n", err: boom})
	defer sc.Close()
	for sc.Scan(ctx) {
	}
	if !errors.Is(sc.Err(), boom) {
		t.Fatalf("expected %v, got %v", boom, sc.Err())
	}

	// Empty PopN slice and cancelled context.
	rd := ani.NewReader(strings.NewReader(fastANIData))
	if _, _, err := rd.PopN(ctx, nil); err == nil {
		t.Fatal("expected error for empty PopN slice")
	}
	cctx, cancel := context.WithCancel(ctx)
	cancel()
	if _, _, err := rd.PopN(cctx, make([]ani.T, 1)); !errors.Is(err, context.Canceled) {
		t.Fatalf("expected context.Canceled, got %v", err)
	}
}

func TestFilter(t *testing.T) {
	records := readAllANI(t, fastANIData)
	mashRec, err := ani.ParseLine(ani.FormatMash, []byte("ref1.fa\tq1.fa\t0.02\t1e-50\t800/1000"))
	if err != nil {
		t.Fatal(err)
	}
	records = append(records, mashRec)

	tests := []struct {
		expr string
		want []bool
	}{
		{"query=q1*", []bool{true, true, true}},
		{"query-re='^q1\\.fa$'", []bool{true, true, true}},
		{"ref=ref1*", []bool{true, false, true}},
		{"ref-re='^q1'", []bool{false, true, false}},
		{"format=fastani", []bool{true, true, false}},
		{"format=mash", []bool{false, false, true}},
		{"ani=>=98", []bool{true, true, true}},
		{"ani=>99", []bool{false, true, false}},
		{"af-query=>=90", []bool{true, true, false}},
		{"dist=<0.025", []bool{true, true, true}},
		{"pvalue=<1e-10 && hashes=>=800", []bool{false, false, true}},
		{"fragments=>=495 || total-hashes=1000", []bool{false, true, true}},
		{"total-fragments=500 && self=false", []bool{true, false, false}},
		{"self=true", []bool{false, true, false}},
	}

	for _, tc := range tests {
		expr, err := ani.ParseFilter(tc.expr)
		if err != nil {
			t.Fatalf("ParseFilter(%q) failed: %v", tc.expr, err)
		}
		for i, rec := range records {
			if got := rec.Filter(expr); got != tc.want[i] {
				t.Errorf("expr %q on record %d: got %v, want %v", tc.expr, i, got, tc.want[i])
			}
		}
		if !expr.Needs(records[0]) || !expr.Needs(&records[0]) {
			t.Errorf("expr %q Needs failed", tc.expr)
		}
	}
}

func TestFilterPathGlobsAndErrors(t *testing.T) {
	sk := readAllANI(t, skaniData)
	pathExpr, err := ani.ParseFilter("query=*ecoli* && ref=*other*")
	if err != nil {
		t.Fatal(err)
	}
	if sk[0].Filter(pathExpr) || !sk[1].Filter(pathExpr) {
		t.Fatalf("glob matching with '/' failed on skani paths")
	}

	for _, op := range ani.NewFilterParser().ListOperands() {
		if op.Document() == "" || !op.Needs(reflect.TypeFor[ani.T]()) {
			t.Errorf("operand %s invalid", op.String())
		}
	}
	for _, bad := range []string{"query=", "query=[", "query-re=", "query-re=[", "format=auto", "ani=abc", "fragments=abc", "self=maybe"} {
		if _, err := ani.ParseFilter(bad); err == nil {
			t.Errorf("ParseFilter(%q): expected error", bad)
		}
	}
}

func TestStats(t *testing.T) {
	ctx := context.Background()

	s, err := ani.ComputeStats(ctx, strings.NewReader(fastANIData), ani.WithFilterExpr("self=false"))
	if err != nil {
		t.Fatal(err)
	}
	if s.Records != 1 || s.FilteredOut != 1 || s.SelfMatches != 0 {
		t.Fatalf("unexpected filtered stats: %+v", s)
	}
	if math.Abs(s.ANI.Mean()-98.5) > 1e-9 || !strings.Contains(s.String(), "filtered out: 1") {
		t.Fatalf("unexpected String/MeanANI: %s", s.String())
	}

	sc := ani.NewScanner(strings.NewReader(skaniData))
	defer sc.Close()
	sAll, err := ani.ScanStats(ctx, sc)
	if err != nil {
		t.Fatal(err)
	}
	if sAll.Records != 2 || math.Abs(sAll.ANI.Mean()-89.675) > 1e-9 {
		t.Fatalf("unexpected skani stats: %+v", sAll)
	}

	var merged ani.Stats
	merged.Merge(&s)
	merged.Merge(&sAll)
	if merged.Records != 3 || merged.FilteredOut != 1 {
		t.Fatalf("unexpected merged stats: %+v", merged)
	}
}
