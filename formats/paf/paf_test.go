// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf_test

import (
	"context"
	"errors"
	"io"
	"reflect"
	"strings"
	"testing"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/paf"
)

const samplePAF = "" +
	"read1\t1000\t10\t990\t+\tchr1\t500000\t100\t1080\t950\t980\t60\ttp:A:P\tcm:i:120\tdv:f:0.0123\tcg:Z:980M\n" +
	"read2\t500\t0\t500\t-\tchr2\t300000\t2000\t2500\t490\t500\t255\tNM:i:10\n" +
	"read3\t250\t5\t245\t+\tchr1\t500000\t5000\t5240\t230\t240\t0\n"

func TestParseAndFormat(t *testing.T) {
	lines := strings.Split(strings.TrimSuffix(samplePAF, "\n"), "\n")
	want := []paf.T{
		{
			QueryName:            "read1",
			QueryLength:          1000,
			QueryStart:           10,
			QueryEnd:             990,
			Strand:               '+',
			TargetName:           "chr1",
			TargetLength:         500000,
			TargetStart:          100,
			TargetEnd:            1080,
			ResidueMatches:       950,
			AlignmentBlockLength: 980,
			MappingQuality:       60,
			Tags: []paf.Tag{
				{Key: "tp", Type: 'A', Value: "P"},
				{Key: "cm", Type: 'i', Value: "120"},
				{Key: "dv", Type: 'f', Value: "0.0123"},
				{Key: "cg", Type: 'Z', Value: "980M"},
			},
		},
		{
			QueryName:            "read2",
			QueryLength:          500,
			QueryStart:           0,
			QueryEnd:             500,
			Strand:               '-',
			TargetName:           "chr2",
			TargetLength:         300000,
			TargetStart:          2000,
			TargetEnd:            2500,
			ResidueMatches:       490,
			AlignmentBlockLength: 500,
			MappingQuality:       255,
			Tags: []paf.Tag{
				{Key: "NM", Type: 'i', Value: "10"},
			},
		},
		{
			QueryName:            "read3",
			QueryLength:          250,
			QueryStart:           5,
			QueryEnd:             245,
			Strand:               '+',
			TargetName:           "chr1",
			TargetLength:         500000,
			TargetStart:          5000,
			TargetEnd:            5240,
			ResidueMatches:       230,
			AlignmentBlockLength: 240,
			MappingQuality:       0,
		},
	}

	for i, line := range lines {
		got, err := paf.Parse(line + "\r\n")
		if err != nil {
			t.Fatalf("line %d: Parse failed: %v", i, err)
		}
		if !reflect.DeepEqual(got, want[i]) {
			t.Fatalf("line %d: got %+v, want %+v", i, got, want[i])
		}
		if got.String() != line {
			t.Fatalf("line %d: String() = %q, want %q", i, got.String(), line)
		}
	}
}

func TestTagAccessors(t *testing.T) {
	line := strings.Split(strings.TrimSuffix(samplePAF, "\n"), "\n")[0]
	rec, err := paf.ParseLine([]byte(line))
	if err != nil {
		t.Fatal(err)
	}
	if tag, ok := rec.Tag("tp"); !ok || tag.String() != "tp:A:P" {
		t.Fatalf("Tag(tp) = %+v, %v", tag, ok)
	} else if ch, err := tag.Char(); err != nil || ch != 'P' {
		t.Fatalf("Char() = %q, %v", ch, err)
	}
	if tag, ok := rec.Tag("cm"); !ok {
		t.Fatal("missing cm tag")
	} else if v, err := tag.Int(); err != nil || v != 120 {
		t.Fatalf("Int() = %d, %v", v, err)
	}
	if tag, ok := rec.Tag("dv"); !ok {
		t.Fatal("missing dv tag")
	} else if v, err := tag.Float(); err != nil || v != 0.0123 {
		t.Fatalf("Float() = %v, %v", v, err)
	}
	if _, ok := rec.Tag("missing"); ok {
		t.Fatal("expected missing tag to return false")
	}
}

func TestTagTypeErrors(t *testing.T) {
	if _, err := (paf.Tag{Key: "tp", Type: 'A', Value: "P"}).Int(); err == nil {
		t.Fatal("expected error for Int() on 'A' tag")
	}
	if _, err := (paf.Tag{Key: "cm", Type: 'i', Value: "1"}).Float(); err == nil {
		t.Fatal("expected error for Float() on 'i' tag")
	}
	if _, err := (paf.Tag{Key: "cm", Type: 'i', Value: "1"}).Char(); err == nil {
		t.Fatal("expected error for Char() on 'i' tag")
	}
	if _, err := (paf.Tag{Key: "tp", Type: 'A', Value: "PP"}).Char(); err == nil {
		t.Fatal("expected error for multi-char 'A' tag")
	}
}

func TestParseErrors(t *testing.T) {
	badLines := []string{
		"read1\t100\t50\t40\t+\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\t100\t0\t101\t+\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\t100\t0\t100\t+\tchr1\t1000\t900\t1001\t90\t100\t60",
		"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\t1M:i:1",
		"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\tN_:i:1",
		"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\ttp:A:PP",
		"read1\t100\t0",
		"\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\t100\t0\t100\t+\t\t1000\t0\t100\t90\t100\t60",
		"read1\t100\t0\t100\t*\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\t-1\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\tabc\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\t99999999999999999999999\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60",
		"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t256",
		"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\tbadtag",
		"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\tXX:q:1",
	}
	for i, line := range badLines {
		if _, err := paf.Parse(line); err == nil {
			t.Errorf("case %d (%q): expected error, got nil", i, line)
		}
	}
}

func TestParseSentinelErrors(t *testing.T) {
	for _, tc := range []struct {
		line string
		want error
	}{
		{"read1\t100\t0", paf.ErrTooFewFields},
		{"\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60", paf.ErrEmptyField},
		{"read1\t100\t0\t100\t*\tchr1\t1000\t0\t100\t90\t100\t60", paf.ErrInvalidStrand},
		{"read1\tabc\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60", paf.ErrInvalidInt},
		{"read1\t99999999999999999999999\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60", paf.ErrIntOverflow},
		{"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t256", paf.ErrInvalidMapQ},
		{"read1\t100\t50\t40\t+\tchr1\t1000\t0\t100\t90\t100\t60", paf.ErrInvalidCoords},
		{"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\tbadtag", paf.ErrInvalidTag},
		{"read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\tXX:q:1", paf.ErrInvalidTagType},
	} {
		if _, err := paf.Parse(tc.line); !errors.Is(err, tc.want) {
			t.Errorf("%q: got %v, want %v", tc.line, err, tc.want)
		}
	}
	if _, err := (paf.Tag{Key: "tp", Type: 'A', Value: "P"}).Int(); !errors.Is(err, paf.ErrUnexpectedType) {
		t.Errorf("Int() on 'A' tag: got %v, want ErrUnexpectedType", err)
	}
}

func TestParseTrailingTab(t *testing.T) {
	rec, err := paf.Parse("read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\t")
	if err != nil {
		t.Fatalf("trailing tab after MAPQ: %v", err)
	}
	if rec.Tags != nil {
		t.Fatalf("Tags = %v, want nil", rec.Tags)
	}
	rec, err = paf.Parse("read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\ttp:A:P\t\tNM:i:3\t")
	if err != nil {
		t.Fatalf("empty tag fields: %v", err)
	}
	if len(rec.Tags) != 2 || rec.Tags[0].Key != "tp" || rec.Tags[1].Key != "NM" {
		t.Fatalf("Tags = %v, want [tp NM]", rec.Tags)
	}
}

func TestIdentityAndCoverage(t *testing.T) {
	rec, err := paf.Parse("read1\t1000\t100\t900\t+\tchr1\t5000\t0\t800\t720\t800\t60")
	if err != nil {
		t.Fatal(err)
	}
	if got := rec.Identity(); got != 0.9 {
		t.Errorf("Identity() = %v, want 0.9", got)
	}
	if got := rec.QueryCoverage(); got != 0.8 {
		t.Errorf("QueryCoverage() = %v, want 0.8", got)
	}
	var zero paf.T
	if zero.Identity() != 0 || zero.QueryCoverage() != 0 {
		t.Error("expected zero Identity and QueryCoverage for zero record")
	}
}

func TestScannerAndIter(t *testing.T) {
	ctx := context.Background()

	// Include blank lines, CRLF, and no trailing newline.
	input := "\n" + strings.ReplaceAll(strings.TrimSuffix(samplePAF, "\n"), "\n", "\r\n\n")

	for _, tc := range []struct {
		name string
		opts []paf.Option
	}{
		{name: "default", opts: nil},
		{name: "batch1-no-prefetch", opts: []paf.Option{paf.WithBatchSize(1), paf.WithPrefetch(0)}},
		{name: "batch2-prefetch2", opts: []paf.Option{paf.WithBatchSize(2), paf.WithPrefetch(2)}},
		{name: "no-intern", opts: []paf.Option{paf.WithInternCapacity(0)}},
		{name: "small-intern", opts: []paf.Option{paf.WithInternCapacity(1)}},
		{name: "stream-opts", opts: []paf.Option{paf.WithStreamOptions(stream.WithBatchSize(2), stream.WithPrefetch(1))}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			sc := paf.NewScanner(strings.NewReader(input), tc.opts...)
			defer sc.Close()
			var got []paf.T
			for sc.Scan(ctx) {
				got = append(got, sc.Data())
			}
			if err := sc.Err(); err != nil {
				t.Fatalf("Scanner.Err() = %v", err)
			}
			if len(got) != 3 {
				t.Fatalf("got %d records, want 3", len(got))
			}

			var iterGot []paf.T
			for rec, err := range paf.Iter(ctx, strings.NewReader(input), tc.opts...) {
				if err != nil {
					t.Fatalf("Iter error: %v", err)
				}
				iterGot = append(iterGot, rec)
			}
			if !reflect.DeepEqual(got, iterGot) {
				t.Fatalf("Iter mismatch: got %+v, want %+v", iterGot, got)
			}
		})
	}
}

func TestLongLinesAndSkipTags(t *testing.T) {
	ctx := context.Background()
	longCigar := strings.Repeat("10M1I", 200)
	line1 := "read1\t5000\t0\t5000\t+\tchr1\t50000\t0\t5000\t4900\t5000\t60\tcg:Z:" + longCigar + "\n"
	line2 := "read2\t5000\t0\t5000\t-\tchr1\t50000\t5000\t10000\t4900\t5000\t60\tcg:Z:" + longCigar

	// Use a tiny buffer (32 bytes) to force bufio.ErrBufferFull path.
	sc := paf.NewScanner(strings.NewReader(line1+line2), paf.WithBufferSize(32), paf.WithBatchSize(1))
	defer sc.Close()

	var count int
	for sc.Scan(ctx) {
		rec := sc.Data()
		tag, ok := rec.Tag("cg")
		if !ok || tag.Value != longCigar {
			t.Fatalf("record %d: cg tag mismatch (ok=%v, len=%d)", count, ok, len(tag.Value))
		}
		count++
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("Scanner.Err() = %v", err)
	}
	if count != 2 {
		t.Fatalf("got %d records, want 2", count)
	}

	// Verify WithSkipTags omits tags.
	scSkip := paf.NewScanner(strings.NewReader(line1+line2), paf.WithSkipTags(true))
	defer scSkip.Close()
	for scSkip.Scan(ctx) {
		if len(scSkip.Data().Tags) != 0 {
			t.Fatalf("expected no tags with WithSkipTags(true), got %+v", scSkip.Data().Tags)
		}
	}
	if err := scSkip.Err(); err != nil {
		t.Fatalf("Scanner.Err() = %v", err)
	}
}

func TestEmptyAndMidStreamErrors(t *testing.T) {
	ctx := context.Background()

	// Empty input.
	sc := paf.NewScanner(strings.NewReader(""))
	defer sc.Close()
	if sc.Scan(ctx) {
		t.Fatal("expected no records for empty input")
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("unexpected error on empty input: %v", err)
	}

	// Valid line followed by malformed line: first record must be yielded before error.
	bad := "read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\nbadline\n"
	var got []paf.T
	var gotErr error
	for rec, err := range paf.Iter(ctx, strings.NewReader(bad), paf.WithBatchSize(4)) {
		if err != nil {
			gotErr = err
			break
		}
		got = append(got, rec)
	}
	if len(got) != 1 {
		t.Fatalf("got %d records before error, want 1", len(got))
	}
	if gotErr == nil || !strings.Contains(gotErr.Error(), "line 2") {
		t.Fatalf("expected line 2 error, got %v", gotErr)
	}

	// PopN with empty slice.
	rd := paf.NewReader(strings.NewReader(samplePAF))
	if _, _, err := rd.PopN(ctx, nil); err == nil {
		t.Fatal("expected error when PopN called with empty slice")
	}

	// Cancelled context.
	cctx, cancel := context.WithCancel(ctx)
	cancel()
	if _, _, err := rd.PopN(cctx, make([]paf.T, 1)); !errors.Is(err, context.Canceled) {
		t.Fatalf("expected context.Canceled, got %v", err)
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

func TestReaderIOError(t *testing.T) {
	ctx := context.Background()
	boom := errors.New("disk read failed")
	r := &errReader{
		data: "read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\n",
		err:  boom,
	}
	sc := paf.NewScanner(r)
	defer sc.Close()
	var count int
	for sc.Scan(ctx) {
		count++
	}
	if count != 1 {
		t.Fatalf("got %d records, want 1", count)
	}
	if !errors.Is(sc.Err(), boom) {
		t.Fatalf("expected %v, got %v", boom, sc.Err())
	}
}

func TestEarlyClose(t *testing.T) {
	ctx := context.Background()
	many := strings.Repeat("read1\t100\t0\t100\t+\tchr1\t1000\t0\t100\t90\t100\t60\n", 100)
	sc := paf.NewScanner(strings.NewReader(many), paf.WithBatchSize(4), paf.WithPrefetch(2))
	if !sc.Scan(ctx) {
		t.Fatal("expected first Scan to succeed")
	}
	if err := sc.Close(); err != nil {
		t.Fatalf("Close() = %v", err)
	}
	if sc.Scan(ctx) {
		t.Fatal("expected Scan after Close to return false")
	}
}

func BenchmarkParseLine(b *testing.B) {
	line := []byte("read1\t1000\t10\t990\t+\tchr1\t500000\t100\t1080\t950\t980\t60\ttp:A:P\tcm:i:120\tdv:f:0.0123")
	b.ReportAllocs()
	for b.Loop() {
		if _, err := paf.ParseLine(line); err != nil {
			b.Fatal(err)
		}
	}
}

func BenchmarkScanner(b *testing.B) {
	const linesPerInput = 10000
	data := strings.Repeat("read1\t1000\t10\t990\t+\tchr1\t500000\t100\t1080\t950\t980\t60\ttp:A:P\tcm:i:120\n", linesPerInput)
	ctx := context.Background()
	b.ReportAllocs()
	for b.Loop() {
		sc := paf.NewScanner(strings.NewReader(data))
		n := 0
		for sc.Scan(ctx) {
			n++
		}
		if err := sc.Err(); err != nil {
			b.Fatal(err)
		}
		if err := sc.Close(); err != nil {
			b.Fatal(err)
		}
		if n != linesPerInput {
			b.Fatalf("got %d, want %d", n, linesPerInput)
		}
	}
}

func TestWithTagKeys(t *testing.T) {
	ctx := context.Background()
	sc := paf.NewScanner(strings.NewReader(samplePAF), paf.WithTagKeys("dv"))
	defer func() { _ = sc.Close() }()
	var got []paf.T
	for sc.Scan(ctx) {
		got = append(got, sc.Data())
	}
	if err := sc.Err(); err != nil {
		t.Fatal(err)
	}
	if len(got) != 3 {
		t.Fatalf("got %d records, want 3", len(got))
	}
	wantTags := []paf.Tag{{Key: "dv", Type: 'f', Value: "0.0123"}}
	if !reflect.DeepEqual(got[0].Tags, wantTags) {
		t.Fatalf("got tags %+v, want %+v", got[0].Tags, wantTags)
	}
	if len(got[1].Tags) != 0 || len(got[2].Tags) != 0 {
		t.Fatalf("unexpected retained tags: %+v, %+v", got[1].Tags, got[2].Tags)
	}
}

type cancelAfterRead struct {
	r      io.Reader
	cancel context.CancelFunc
}

func (c *cancelAfterRead) Read(p []byte) (int, error) {
	n, err := c.r.Read(p)
	if n > 0 {
		c.cancel()
	}
	return n, err
}

func TestPopNCanceled(t *testing.T) {
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()

	// All 3 records are buffered in the first Read, after which cancel() runs.
	// PopN must check ctx.Err() between lines rather than parsing the rest of items.
	rd := paf.NewReader(&cancelAfterRead{r: strings.NewReader(samplePAF), cancel: cancel})
	items := make([]paf.T, 3)
	n, hasMore, err := rd.PopN(ctx, items)
	if !errors.Is(err, context.Canceled) {
		t.Fatalf("got err=%v, want context.Canceled", err)
	}
	if !hasMore || n != 1 {
		t.Fatalf("got n=%d hasMore=%v, want n=1 hasMore=true", n, hasMore)
	}
}

func BenchmarkScannerSkipTags(b *testing.B) {
	const linesPerInput = 10000
	data := strings.Repeat("read1\t1000\t10\t990\t+\tchr1\t500000\t100\t1080\t950\t980\t60\ttp:A:P\tcm:i:120\n", linesPerInput)
	ctx := context.Background()
	b.ReportAllocs()
	for b.Loop() {
		sc := paf.NewScanner(strings.NewReader(data), paf.WithSkipTags(true))
		n := 0
		for sc.Scan(ctx) {
			n++
		}
		if err := sc.Err(); err != nil {
			b.Fatal(err)
		}
		if err := sc.Close(); err != nil {
			b.Fatal(err)
		}
		if n != linesPerInput {
			b.Fatalf("got %d, want %d", n, linesPerInput)
		}
	}
}
