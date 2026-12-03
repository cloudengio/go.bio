// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta_test

import (
	"context"
	"errors"
	"math"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/fasta/index"
)

const sampleFASTA = "" +
	"; comment before header\n" +
	"# another comment\n" +
	">chr1/1 Homo sapiens chromosome 1\n" +
	"ACGT acgt\r\n" +
	"; inline comment\n" +
	"GGCCnn--\n" +
	"\n" +
	">sp|P12345|PROT_HUMAN\n" +
	"GGCCAATT\n" +
	">empty_seq\n"

func readAll(t *testing.T, data string, opts ...fasta.Option) []fasta.T {
	t.Helper()
	var got []fasta.T
	for rec, err := range fasta.Iter(context.Background(), strings.NewReader(data), opts...) {
		if err != nil {
			t.Fatalf("Iter error: %v", err)
		}
		got = append(got, rec)
	}
	return got
}

func TestParseMultiFASTA(t *testing.T) {
	recs := readAll(t, sampleFASTA)
	if len(recs) != 3 {
		t.Fatalf("got %d records, want 3", len(recs))
	}

	if recs[0].ID != "chr1/1" || recs[0].Description != "Homo sapiens chromosome 1" || string(recs[0].Seq) != "ACGTacgtGGCCnn--" {
		t.Fatalf("unexpected record 0: %+v (seq=%q)", recs[0], recs[0].Seq)
	}
	if recs[1].ID != "sp|P12345|PROT_HUMAN" || recs[1].Description != "" || string(recs[1].Seq) != "GGCCAATT" {
		t.Fatalf("unexpected record 1: %+v", recs[1])
	}
	if recs[2].ID != "empty_seq" || len(recs[2].Seq) != 0 {
		t.Fatalf("unexpected record 2: %+v", recs[2])
	}
	if recs[2].String() != ">empty_seq" {
		t.Fatalf("unexpected empty seq formatting: %q", recs[2].String())
	}
}

func TestFormattingRoundTrip(t *testing.T) {
	long := fasta.T{ID: "contig1", Description: "long contig", Seq: []byte(strings.Repeat("ACGT", 40))}
	wrapped := long.String()
	if !strings.Contains(wrapped, "\n") {
		t.Fatal("expected wrapped output for 160bp sequence")
	}
	parsed, err := fasta.ParseRecord([]byte(wrapped))
	if err != nil {
		t.Fatal(err)
	}
	if parsed.ID != long.ID || parsed.Description != long.Description || string(parsed.Seq) != string(long.Seq) {
		t.Fatalf("round-trip mismatch: got %+v, want %+v", parsed, long)
	}
	unwrapped, _ := long.AppendWrapped(nil, 0)
	if strings.Count(string(unwrapped), "\n") != 1 {
		t.Fatalf("expected single sequence line when width=0, got %q", unwrapped)
	}

	// Sequences accepted under AlphabetAny must error if wrapping would emit a
	// FASTA control marker ('>', '#', ';') at column 0.
	for _, tc := range []struct {
		seq   string
		width int
		want  bool
	}{
		{"A#B", 1, false},
		{"A;B", 1, false},
		{"A>B", 1, false},
		{"#AB", 0, false},
		{"A#B", 2, true},
	} {
		rec := fasta.T{ID: "a", Seq: []byte(tc.seq)}
		out, err := rec.AppendWrapped([]byte("prefix:"), tc.width)
		if (err == nil) != tc.want {
			t.Errorf("seq=%q width=%d: err=%v, wantOK=%v", tc.seq, tc.width, err, tc.want)
		}
		if err != nil && string(out) != "prefix:" {
			t.Errorf("seq=%q width=%d modified prefix buffer on error: %q", tc.seq, tc.width, out)
		}
	}
}

func TestBaseCounts(t *testing.T) {
	rec := fasta.T{ID: "s1", Seq: []byte("ACGTacguNn-.")}
	want := fasta.Counts{A: 2, C: 2, G: 2, T: 2, N: 2, Gap: 2, Lower: 5}
	if got := rec.BaseCounts(); got != want {
		t.Fatalf("got %+v, want %+v", got, want)
	}
}

func TestSequenceMetrics(t *testing.T) {
	rec := fasta.T{ID: "s1", Seq: []byte("ACGTacguNn-.")}
	if rec.Len() != 12 || rec.NCount() != 2 || rec.GapCount() != 2 {
		t.Fatalf("Len=%d NCount=%d GapCount=%d", rec.Len(), rec.NCount(), rec.GapCount())
	}
	// GC is relative to A, C, G and T/U only: 4 of 8.
	if math.Abs(rec.GCContent()-0.5) > 1e-9 {
		t.Fatalf("GCContent() = %v, want 0.5", rec.GCContent())
	}
	if math.Abs(rec.NFraction()-0.2) > 1e-9 {
		t.Fatalf("NFraction() = %v, want 0.2", rec.NFraction())
	}
	empty := fasta.T{ID: "gap_only", Seq: []byte("---")}
	if empty.GCContent() != 0 || empty.NFraction() != 0 {
		t.Fatal("expected 0 GCContent/NFraction for gap-only sequence")
	}
}

func TestAlphabetsAndUppercase(t *testing.T) {
	dna := ">d1\nacgtN-\n"
	recs := readAll(t, dna, fasta.WithAlphabet(fasta.AlphabetDNA), fasta.WithUppercase(true))
	if string(recs[0].Seq) != "ACGTN-" {
		t.Fatalf("got %q, want ACGTN-", recs[0].Seq)
	}

	rna := ">r1\nacguN.\n"
	recs = readAll(t, rna, fasta.WithAlphabet(fasta.AlphabetRNA))
	if string(recs[0].Seq) != "acguN." {
		t.Fatalf("got %q", recs[0].Seq)
	}

	prot := ">p1\nACDEFGHIKLMNPQRSTVWYBZXUO*-\n"
	recs = readAll(t, prot, fasta.WithAlphabet(fasta.AlphabetProtein))
	if len(recs) != 1 {
		t.Fatalf("expected 1 protein record")
	}

	for _, tc := range []struct {
		name  string
		input string
		alpha fasta.Alphabet
	}{
		{"U in DNA", ">d\nACGU\n", fasta.AlphabetDNA},
		{"T in RNA", ">r\nACGT\n", fasta.AlphabetRNA},
		{"digit in protein", ">p\nACD1\n", fasta.AlphabetProtein},
		{"invalid alphabet", ">x\nACGT\n", fasta.Alphabet(99)},
	} {
		sc := fasta.NewScanner(strings.NewReader(tc.input), fasta.WithAlphabet(tc.alpha))
		for sc.Scan(context.Background()) {
		}
		if !errors.Is(sc.Err(), fasta.ErrInvalidSymbol) {
			_ = sc.Close()
			t.Errorf("%s: got err %v, want ErrInvalidSymbol", tc.name, sc.Err())
			continue
		}
		_ = sc.Close()
	}
}

func TestScannerBatchingAndEOFEdges(t *testing.T) {
	ctx := context.Background()
	// Batch size 1 with a trailing empty sequence at EOF exercises flushPending.
	input := ">a\nACGT\n>b"
	recs := readAll(t, input,
		fasta.WithBatchSize(1),
		fasta.WithPrefetch(0),
		fasta.WithBufferSize(4),
		fasta.WithStreamOptions(stream.WithBatchSize(1)),
	)
	if len(recs) != 2 || recs[0].ID != "a" || string(recs[0].Seq) != "ACGT" || recs[1].ID != "b" || len(recs[1].Seq) != 0 {
		t.Fatalf("unexpected records: %+v", recs)
	}

	// Empty input.
	if empty := readAll(t, ""); len(empty) != 0 {
		t.Fatalf("expected 0 records, got %d", len(empty))
	}

	// Comments only.
	if comments := readAll(t, "; only comments\n# line\n"); len(comments) != 0 {
		t.Fatalf("expected 0 records for comments only, got %d", len(comments))
	}

	// Empty PopN slice and cancelled context.
	rd := fasta.NewReader(strings.NewReader(sampleFASTA))
	if _, _, err := rd.PopN(ctx, nil); err == nil {
		t.Fatal("expected error for empty slice")
	}
	cctx, cancel := context.WithCancel(ctx)
	cancel()
	if _, _, err := rd.PopN(cctx, make([]fasta.T, 1)); !errors.Is(err, context.Canceled) {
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

func TestParseAndReaderErrors(t *testing.T) {
	ctx := context.Background()

	for _, bad := range []string{
		"ACGT\n",
		">\nACGT\n",
		">a\nACGT\n>b\nACGT\n",
		"; comment\n",
	} {
		if _, err := fasta.ParseRecord([]byte(bad)); err == nil {
			t.Errorf("ParseRecord(%q): expected error", bad)
		}
	}

	for _, tc := range []struct {
		name  string
		input string
		want  error
	}{
		{"seq before header", "ACGT\n", fasta.ErrUnexpectedSequence},
		{"empty header", ">   \nACGT\n", fasta.ErrEmptyHeader},
		{"control char", ">a\nAC\x01GT\n", fasta.ErrInvalidSymbol},
	} {
		sc := fasta.NewScanner(strings.NewReader(tc.input))
		for sc.Scan(ctx) {
		}
		if !errors.Is(sc.Err(), tc.want) {
			t.Errorf("%s: got %v, want %v", tc.name, sc.Err(), tc.want)
		}
		_ = sc.Close()
	}

	boom := errors.New("read failed")
	sc := fasta.NewScanner(&errReader{data: ">a\nACGT\n", err: boom})
	defer sc.Close()
	for sc.Scan(ctx) {
	}
	if !errors.Is(sc.Err(), boom) {
		t.Fatalf("expected %v, got %v", boom, sc.Err())
	}
}

func TestFilter(t *testing.T) {
	recs := readAll(t, sampleFASTA)

	tests := []struct {
		expr string
		want []bool
	}{
		{"id=chr1/*", []bool{true, false, false}},
		{"id-re='^sp\\|P12345'", []bool{false, true, false}},
		{"desc='*sapiens*'", []bool{true, false, false}},
		{"desc-re='chromosome'", []bool{true, false, false}},
		{"seq-re='GGCC'", []bool{true, true, false}},
		{"len=>=8", []bool{true, true, false}},
		{"gc=>=0.5 && n-count=0", []bool{false, true, false}},
		{"n-count=>0 || gap-count=>0", []bool{true, false, false}},
		{"n-frac=>0.1", []bool{true, false, false}},
	}

	for _, tc := range tests {
		expr, err := fasta.ParseFilter(tc.expr)
		if err != nil {
			t.Fatalf("ParseFilter(%q) failed: %v", tc.expr, err)
		}
		for i, rec := range recs {
			if got := rec.Filter(expr); got != tc.want[i] {
				t.Errorf("expr %q on record %d: got %v, want %v", tc.expr, i, got, tc.want[i])
			}
		}
		if !expr.Needs(recs[0]) || !expr.Needs(&recs[0]) {
			t.Errorf("expr %q Needs failed", tc.expr)
		}
	}

	for _, op := range fasta.NewFilterParser().ListOperands() {
		if op.Document() == "" || !op.Needs(reflect.TypeFor[fasta.T]()) {
			t.Errorf("operand %s invalid", op.String())
		}
	}
	for _, bad := range []string{"id=", "id=[", "seq-re=", "seq-re=[", "len=abc", "gc=abc"} {
		if _, err := fasta.ParseFilter(bad); err == nil {
			t.Errorf("ParseFilter(%q): expected error", bad)
		}
	}
}

func buildContigFASTA(lengths []int) string {
	var sb strings.Builder
	for i, l := range lengths {
		sb.WriteString(">c")
		sb.WriteByte(byte('1' + i))
		sb.WriteByte('\n')
		sb.WriteString(strings.Repeat("GC", l/2))
		sb.WriteByte('\n')
	}
	return sb.String()
}

func TestStats(t *testing.T) {
	ctx := context.Background()
	data := buildContigFASTA([]int{20, 100, 40, 80, 60})

	s, err := fasta.ComputeStats(ctx, strings.NewReader(data), fasta.WithFASTAOptions(fasta.WithBatchSize(2)))
	if err != nil {
		t.Fatal(err)
	}
	if s.Records != 5 || s.TotalBases != 300 || s.MinLength != 20 || s.MaxLength != 100 {
		t.Fatalf("unexpected basic stats: %+v", s)
	}
	if s.N50() != 80 || s.L50() != 2 || s.N90() != 40 || s.L90() != 4 {
		t.Fatalf("unexpected contiguity stats: N50=%d L50=%d N90=%d L90=%d", s.N50(), s.L50(), s.N90(), s.L90())
	}
	if s.MedianLength() != 60 || s.MeanLength() != 60 {
		t.Fatalf("median=%v mean=%v", s.MedianLength(), s.MeanLength())
	}
	if math.Abs(s.GCContent()-1.0) > 1e-9 || !strings.Contains(s.String(), "N50=80") {
		t.Fatalf("unexpected String/GC: %s", s.String())
	}
}

func TestStatsFilterAndMerge(t *testing.T) {
	ctx := context.Background()
	data := buildContigFASTA([]int{20, 100, 40, 80, 60})

	sc := fasta.NewScanner(strings.NewReader(data))
	defer sc.Close()
	filtered, err := fasta.ScanStats(ctx, sc, fasta.WithFilterExpr("len=>=60"))
	if err != nil {
		t.Fatal(err)
	}
	if filtered.Records != 3 || filtered.FilteredOut != 2 || filtered.TotalBases != 240 {
		t.Fatalf("unexpected filtered stats: %+v", filtered)
	}

	var empty fasta.Stats
	if empty.N50() != 0 || empty.L50() != 0 || empty.MedianLength() != 0 || empty.MeanLength() != 0 {
		t.Fatal("expected zero lengths on empty Stats")
	}
	if empty.GCContent() != 0 || empty.NFraction() != 0 {
		t.Fatal("expected zero composition on empty Stats")
	}
	empty.Merge(nil)
	empty.Merge(&filtered)
	if empty.Records != 3 || empty.N50() != 80 {
		t.Fatalf("unexpected merged stats: %+v", empty)
	}
}

func TestFilterWithIndex(t *testing.T) {
	ctx := context.Background()
	idx, err := index.Build(ctx, strings.NewReader(">ref1\nACGTACGT\n"))
	if err != nil {
		t.Fatal(err)
	}
	idxPath := filepath.Join(t.TempDir(), "ref.fidx")
	if err := idx.Save(idxPath); err != nil {
		t.Fatal(err)
	}

	expr, err := fasta.ParseFilter("id-in=" + idxPath + " || seq-rc-in=" + idxPath)
	if err != nil {
		t.Fatal(err)
	}
	if !(fasta.T{ID: "ref1", Seq: []byte("TTTT")}).Filter(expr) {
		t.Fatal("expected id-in match")
	}
	if !(fasta.T{ID: "other", Seq: []byte("ACGT")}).Filter(expr) {
		t.Fatal("expected seq-rc-in match")
	}
	if (fasta.T{ID: "other", Seq: []byte("GGGG")}).Filter(expr) {
		t.Fatal("expected no match")
	}
}

func BenchmarkScanner(b *testing.B) {
	const seqs = 1000
	data := strings.Repeat(">read1 desc\n"+strings.Repeat("ACGTACGTACGTACGT", 10)+"\n", seqs)
	ctx := context.Background()
	b.ReportAllocs()
	for b.Loop() {
		sc := fasta.NewScanner(strings.NewReader(data))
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
		if n != seqs {
			b.Fatalf("got %d, want %d", n, seqs)
		}
	}
}
