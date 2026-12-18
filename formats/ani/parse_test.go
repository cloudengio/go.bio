// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani_test

import (
	"context"
	"errors"
	"math"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/ani"
)

func readAllErr(data string, opts ...ani.Option) ([]ani.T, error) {
	var got []ani.T
	for rec, err := range ani.Iter(context.Background(), strings.NewReader(data), opts...) {
		if err != nil {
			return got, err
		}
		got = append(got, rec)
	}
	return got, nil
}

func TestAutoDetectFiveColumns(t *testing.T) {
	for _, tc := range []struct {
		line    string
		want    ani.Format
		wantErr error
	}{
		{"q1\tr1\t98.5\t490\t500", ani.FormatFastANI, nil},
		{"q1\tr1\t98.5\t90.0\t92.0", ani.FormatBLAST, nil},
		{"q1\tr1\t98.5\t95\t90", ani.FormatBLAST, nil}, // aligned > total
		{"q1\tr1\t98.5\t0\t0", ani.FormatBLAST, nil},   // total == 0
		{"q1\tr1\t98.5\t90\t92", "", ani.ErrAmbiguousFormat},
		{"q1\tr1\t98.5\t90\t92\textra", ani.FormatBLAST, nil},
		{"q1\tr1\t0.02\t1e-5\t80/100", ani.FormatMash, nil},
	} {
		got, err := readAllErr(tc.line + "\n")
		if tc.wantErr != nil {
			if !errors.Is(err, tc.wantErr) {
				t.Errorf("%q: got err %v, want %v", tc.line, err, tc.wantErr)
			}
			continue
		}
		if err != nil || len(got) != 1 || got[0].Format != tc.want {
			t.Errorf("%q: got %+v, %v, want format %v", tc.line, got, err, tc.want)
		}
	}
	// The ambiguous line is accepted with an explicit format.
	got, err := readAllErr("q1\tr1\t98.5\t90\t92\n", ani.WithFormat(ani.FormatBLAST))
	if err != nil || len(got) != 1 || got[0].AlignFractionQuery != 90 || got[0].AlignFractionRef != 92 {
		t.Fatalf("explicit blast: %+v, %v", got, err)
	}
}

func TestCommentsAndHeader(t *testing.T) {
	data := "# blast ani table\n#\tmore\nQuery\tReference\tANI\n# after header\nq1\tr1\t98.5\n# trailing\nq2\tr1\t97.0\n"
	rd := ani.NewReader(strings.NewReader(data), ani.WithRawRecords(true))
	var got []ani.T
	for rec, err := range rd.Iter(context.Background()) {
		if err != nil {
			t.Fatal(err)
		}
		got = append(got, rec)
	}
	if len(got) != 2 || got[0].Raw != "q1\tr1\t98.5" || got[1].Raw != "q2\tr1\t97.0" {
		t.Fatalf("unexpected records: %+v", got)
	}
	if want := "# blast ani table\n#\tmore\nQuery\tReference\tANI\n# after header\n"; string(rd.Header()) != want {
		t.Fatalf("Header() = %q, want %q", rd.Header(), want)
	}
	if rd.Format() != ani.FormatBLAST {
		t.Fatalf("Format() = %v", rd.Format())
	}

	// Without WithRawRecords, Raw is not set.
	plain := readAllANI(t, "# c\nq1\tr1\t98.5\n")
	if len(plain) != 1 || plain[0].Raw != "" {
		t.Fatalf("unexpected: %+v", plain)
	}
}

func TestSourmashCSV(t *testing.T) {
	data := "intersect_bp,match_containment_ani,average_containment_ani,name,query_name\n" +
		"100,0.90,0.95,\"ref, \"\"one\"\"\",q1\n" +
		"200,0.80,0.85,\"multi\nline\",q1\n"
	got, err := readAllErr(data, ani.WithRawRecords(true))
	if err != nil {
		t.Fatal(err)
	}
	if len(got) != 2 {
		t.Fatalf("got %d records", len(got))
	}
	if got[0].Reference != `ref, "one"` || got[0].Query != "q1" || math.Abs(got[0].ANI-95) > 1e-9 {
		t.Fatalf("record 0: %+v", got[0])
	}
	if got[1].Reference != "multi\nline" || math.Abs(got[1].ANI-85) > 1e-9 || got[1].Raw != "200,0.80,0.85,\"multi\nline\",q1" {
		t.Fatalf("record 1: %+v", got[1])
	}
	if got[0].Metrics.Has(ani.MetricAlignFractionQuery) || !got[0].Metrics.Has(ani.MetricANI|ani.MetricDistance) {
		t.Fatalf("unexpected metrics: %b", got[0].Metrics)
	}

	// Only match_containment_ani: it is used as the ANI.
	got, err = readAllErr("match_containment_ani,name,query_name\n0.9,r,q\n")
	if err != nil || len(got) != 1 || math.Abs(got[0].ANI-90) > 1e-9 {
		t.Fatalf("match_containment only: %+v, %v", got, err)
	}
}

func TestInvalidCSV(t *testing.T) {
	for _, bad := range []string{
		"ani,name,query_name\n0.9,\"r,q\n",
		"ani,name,query_name\n0.9,\"r\"x,q\n",
	} {
		if _, err := readAllErr(bad); !errors.Is(err, ani.ErrInvalidCSV) {
			t.Errorf("%q: got %v, want ErrInvalidCSV", bad, err)
		}
	}
}

func TestBidirectionalANI(t *testing.T) {
	for _, tc := range []struct {
		data string
		want float64
	}{
		{"GENOME1\tGENOME2\tANI2->1\tANI1->2\ng1\tg2\t96.5\t96.0\n", 96.25},
		{"GENOME1\tGENOME2\tANI1->2\tANI2->1\ng1\tg2\t0\t90\n", 45},
		{"GENOME1\tGENOME2\tANI1->2\tANI2->1\ng1\tg2\tNA\t90\n", 90},
	} {
		got := readAllANI(t, tc.data, ani.WithFormat(ani.FormatMUMmer))
		if len(got) != 1 || math.Abs(got[0].ANI-tc.want) > 1e-9 {
			t.Errorf("%q: got %+v, want ANI %v", tc.data, got, tc.want)
		}
	}
}

func TestMissingMetrics(t *testing.T) {
	ctx := context.Background()
	s, err := ani.ComputeStats(ctx, strings.NewReader(mashData))
	if err != nil {
		t.Fatal(err)
	}
	if s.AlignFractionQuery.Records != 0 || s.ANI.Records != 2 || !strings.Contains(s.String(), "af_query: n/a") {
		t.Fatalf("unexpected mash stats: %s", s.String())
	}

	// A row whose ANI is NA counts as a record but not towards ANI/distance.
	sk := "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n" +
		"r1\tq1\tNA\t50\tNA\nr2\tq1\t90\t60\t70\n"
	s, err = ani.ComputeStats(ctx, strings.NewReader(sk))
	if err != nil {
		t.Fatal(err)
	}
	if s.Records != 2 || s.ANI.Records != 1 || s.ANI.Min != 90 || s.Distance.Records != 1 ||
		s.AlignFractionRef.Records != 2 || s.AlignFractionQuery.Records != 1 || s.AlignFractionQuery.Min != 70 {
		t.Fatalf("unexpected skani stats: %+v", s)
	}
}

func TestMissingMetricFilters(t *testing.T) {
	// Filters never match a missing metric.
	recs := readAllANI(t, mashData)
	for _, expr := range []string{"af-query=<50", "af-ref=>=0", "fragments=0"} {
		e, err := ani.ParseFilter(expr)
		if err != nil {
			t.Fatal(err)
		}
		if recs[0].Filter(e) {
			t.Errorf("%q matched a mash record", expr)
		}
	}
	fa := readAllANI(t, fastANIData)
	for _, expr := range []string{"pvalue=<1", "hashes=>=0"} {
		e, err := ani.ParseFilter(expr)
		if err != nil {
			t.Fatal(err)
		}
		if fa[0].Filter(e) {
			t.Errorf("%q matched a fastANI record", expr)
		}
	}
}

func TestAppendTextMissingMetrics(t *testing.T) {
	recs := readAllANI(t, mashData)
	// AppendText writes NA for missing metrics and always has 5 columns.
	if got, want := recs[0].String(), "q1.fa\tref1.fa\t97.5000\tNA\tNA"; got != want {
		t.Errorf("String() = %q, want %q", got, want)
	}
}

func TestParseSentinelErrors(t *testing.T) {
	for _, tc := range []struct {
		format ani.Format
		line   string
		want   error
	}{
		{ani.FormatFastANI, "q1\tr1\t98.5\t490", ani.ErrTooFewFields},
		{ani.FormatFastANI, "\tr1\t98.5\t490\t500", ani.ErrEmptyField},
		{ani.FormatFastANI, "q1\tr1\tx\t490\t500", ani.ErrInvalidNumber},
		{ani.FormatFastANI, "q1\tr1\t98\tx\t500", ani.ErrInvalidNumber},
		{ani.FormatMash, "r\tq\t0.1\t0.2\t10", ani.ErrInvalidNumber},
		{ani.FormatMash, "r\tq\t0.1\t0.2\tx/10", ani.ErrInvalidNumber},
		{ani.FormatBLAST, "q1\tr1", ani.ErrTooFewFields},
		{ani.FormatBLAST, "q1\tr1\t98\tbad", ani.ErrInvalidNumber},
		{ani.FormatSkani, "r\tq\t98\t1", ani.ErrTooFewFields},
		{ani.FormatSourmash, "0.9,r,q", ani.ErrHeaderRequired},
		{ani.FormatAuto, "Ref_file\tQuery_file\tANI", ani.ErrInvalidHeader},
		{ani.FormatAuto, "q1\tr1\t98.5\t90\t92", ani.ErrAmbiguousFormat},
		{ani.Format("bogus"), "q1\tr1\t98.5", ani.ErrUnknownFormat},
	} {
		if _, err := ani.ParseLine(tc.format, []byte(tc.line)); !errors.Is(err, tc.want) {
			t.Errorf("ParseLine(%v, %q): got %v, want %v", tc.format, tc.line, err, tc.want)
		}
	}
	if _, err := ani.ParseFormat("bogus"); !errors.Is(err, ani.ErrUnknownFormat) {
		t.Errorf("ParseFormat: got %v", err)
	}
	if _, err := readAllErr("foo\tbar\tbaz\n", ani.WithFormat(ani.FormatSkani)); !errors.Is(err, ani.ErrInvalidHeader) {
		t.Errorf("bad header: got %v", err)
	}
}

func TestFormats(t *testing.T) {
	fs := ani.Formats()
	if len(fs) != 7 || fs[0] != ani.FormatAuto {
		t.Fatalf("Formats() = %v", fs)
	}
	for _, f := range fs {
		if got, err := ani.ParseFormat(strings.ToUpper(string(f))); err != nil || got != f {
			t.Errorf("ParseFormat(%q) = %v, %v", f, got, err)
		}
	}
	fs[0] = "mutated"
	if ani.Formats()[0] != ani.FormatAuto {
		t.Fatal("Formats() returned shared storage")
	}
}

func TestPAFANITSVHeader(t *testing.T) {
	input := "reference\tquery\tC\tI_local\tI_global\nref1\tq1\t0.850000\t0.985000\t0.837250\n"
	got, err := readAllErr(input)
	if err != nil {
		t.Fatalf("readAllErr failed: %v", err)
	}
	if len(got) != 1 {
		t.Fatalf("got %d records, want 1", len(got))
	}
	r := got[0]
	if r.Reference != "ref1" || r.Query != "q1" {
		t.Fatalf("unexpected names: %+v", r)
	}
	if math.Abs(r.ANI-98.5) > 1e-6 || math.Abs(r.AlignFractionQuery-85.0) > 1e-6 {
		t.Fatalf("unexpected scaled metrics: %+v", r)
	}
}

func BenchmarkReader(b *testing.B) {
	for _, bc := range []struct {
		name, header, line string
	}{
		{"fastani", "", "q1.fa\tref1.fa\t98.5\t490\t500\n"},
		{"sourmash", "similarity,name,filename,md5,query_filename,query_name,query_md5,ani\n", "0.95,ref1,ref1.fa,abc,q1.fa,q1,def,0.985\n"},
	} {
		b.Run(bc.name, func(b *testing.B) {
			data := bc.header + strings.Repeat(bc.line, 10000)
			b.SetBytes(int64(len(data)))
			b.ReportAllocs()
			ctx := context.Background()
			for b.Loop() {
				for _, err := range ani.Iter(ctx, strings.NewReader(data)) {
					if err != nil {
						b.Fatal(err)
					}
				}
			}
		})
	}
}
