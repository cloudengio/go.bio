// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta_test

import (
	"context"
	"errors"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/internal/streamutil"
)

func TestCommentsAnywhere(t *testing.T) {
	data := ">a\nAC\n#c\n;c\nGT\n>b\nTT\n"
	recs := readAll(t, data)
	if len(recs) != 2 || string(recs[0].Seq) != "ACGT" || string(recs[1].Seq) != "TT" {
		t.Fatalf("got %+v", recs)
	}
	rec, err := fasta.ParseRecord([]byte(">a\nAC\n#c\n;c\nGT\n"))
	if err != nil || string(rec.Seq) != "ACGT" {
		t.Fatalf("ParseRecord: %+v, %v", rec, err)
	}
}

func TestParseRecordErrors(t *testing.T) {
	for _, tc := range []struct {
		in   string
		want error
	}{
		{">a\nAC\n>b\nGT\n", fasta.ErrMultipleRecords},
		{"", fasta.ErrEmptyHeader},
		{"; only a comment\n", fasta.ErrEmptyHeader},
		{"AC\n", fasta.ErrUnexpectedSequence},
		{">\nAC\n", fasta.ErrEmptyHeader},
	} {
		if _, err := fasta.ParseRecord([]byte(tc.in)); !errors.Is(err, tc.want) {
			t.Errorf("ParseRecord(%q): got %v, want %v", tc.in, err, tc.want)
		}
	}
	// A large first record must not hide a second one.
	big := ">a\n" + strings.Repeat("A", 1<<20) + "\n>b\nC\n"
	if _, err := fasta.ParseRecord([]byte(big)); !errors.Is(err, fasta.ErrMultipleRecords) {
		t.Errorf("large record: got %v", err)
	}
}

func TestErrorLineNumbers(t *testing.T) {
	_, err := fasta.ParseRecord([]byte(">a\nAC\nA\x01C\n"))
	if err == nil || !strings.HasPrefix(err.Error(), "line 3: ") || !errors.Is(err, fasta.ErrInvalidSymbol) {
		t.Fatalf("got %v", err)
	}
	r := fasta.NewReader(strings.NewReader(">a\n"))
	if _, _, err := r.PopN(context.Background(), nil); !errors.Is(err, streamutil.ErrEmptyItems) {
		t.Fatalf("got %v", err)
	}
}

func TestBatchBytes(t *testing.T) {
	const seqLen = 1000
	var sb strings.Builder
	for range 10 {
		sb.WriteString(">r\n" + strings.Repeat("A", seqLen) + "\n")
	}
	r := fasta.NewReader(strings.NewReader(sb.String()), fasta.WithBatchBytes(2500))
	items := make([]fasta.T, 100)
	total := 0
	for {
		n, done, err := r.PopN(context.Background(), items)
		if err != nil {
			t.Fatal(err)
		}
		size := 0
		for _, rec := range items[:n] {
			size += cap(rec.Seq)
		}
		// A batch stops with the record that reaches the limit.
		if n > 1 && size-cap(items[n-1].Seq) >= 2500 {
			t.Fatalf("batch of %d records holds %d bytes before its last record", n, size)
		}
		if !done && n == 0 {
			t.Fatal("PopN returned no records before the end")
		}
		total += n
		if done {
			break
		}
	}
	if total != 10 {
		t.Fatalf("got %d records, want 10", total)
	}
	// Every record is still returned with a limit smaller than one record.
	if got := readAll(t, sb.String(), fasta.WithBatchBytes(1)); len(got) != 10 {
		t.Fatalf("got %d records, want 10", len(got))
	}
}

func TestAlphabetNames(t *testing.T) {
	for _, a := range fasta.Alphabets() {
		got, err := fasta.ParseAlphabet(strings.ToUpper(a.String()))
		if err != nil || got != a {
			t.Errorf("ParseAlphabet(%q) = %v, %v", a, got, err)
		}
	}
	if a, err := fasta.ParseAlphabet(""); err != nil || a != fasta.AlphabetAny {
		t.Errorf("empty: %v, %v", a, err)
	}
	if _, err := fasta.ParseAlphabet("xna"); !errors.Is(err, fasta.ErrUnknownAlphabet) {
		t.Errorf("got %v", err)
	}
	if s := fasta.Alphabet(99).String(); s != "Alphabet(99)" {
		t.Errorf("got %q", s)
	}
}

func statsFor(t *testing.T, lengths ...int) fasta.Stats {
	t.Helper()
	var s fasta.Stats
	for _, l := range lengths {
		s.Add(fasta.T{ID: "x", Seq: []byte(strings.Repeat("A", l))})
	}
	return s
}

func TestMedianAndNXHistogram(t *testing.T) {
	for _, tc := range []struct {
		lengths []int
		median  float64
	}{
		{[]int{4, 2}, 3},
		{[]int{5}, 5},
		{[]int{1, 2, 3}, 2},
		{[]int{0, 0, 7, 7}, 3.5},
		{[]int{10, 10, 10, 10}, 10},
	} {
		s := statsFor(t, tc.lengths...)
		if got := s.MedianLength(); got != tc.median {
			t.Errorf("%v: median %v, want %v", tc.lengths, got, tc.median)
		}
	}
	// With duplicate lengths, L50 counts only the records that are needed.
	s := statsFor(t, 10, 10, 10, 10)
	if n, l := s.NX(50); n != 10 || l != 2 {
		t.Errorf("N50/L50 = %d/%d, want 10/2", n, l)
	}
	if n, l := s.NX(100); n != 10 || l != 4 {
		t.Errorf("N100/L100 = %d/%d, want 10/4", n, l)
	}
	// Merging keeps the histogram exact and invalidates the sort order.
	a, b := statsFor(t, 100, 1), statsFor(t, 50, 1)
	_ = a.N50()
	a.Merge(&b)
	if a.Records != 4 || a.MedianLength() != 25.5 || a.N50() != 100 || a.L50() != 1 || a.MinLength != 1 || a.MaxLength != 100 {
		t.Errorf("merged: %+v median=%v N50=%d", a, a.MedianLength(), a.N50())
	}
}

func TestCountsGC(t *testing.T) {
	rec := fasta.T{Seq: []byte("GCNNNNNN--RY")}
	c := rec.BaseCounts()
	if c.GCContent() != 1 || rec.GCContent() != 1 {
		t.Errorf("GC = %v, want 1 (N and ambiguity codes excluded)", c.GCContent())
	}
	if c.NonGap() != 10 || c.NFraction() != 0.6 || rec.NFraction() != 0.6 {
		t.Errorf("NonGap=%d NFraction=%v", c.NonGap(), c.NFraction())
	}
	var total fasta.Counts
	total.Add(c)
	total.Add(c)
	if total.N != 12 || total.Other != 4 {
		t.Errorf("Add: %+v", total)
	}
}

type cancelAfterFirstRead struct {
	data   string
	cancel context.CancelFunc
	sent   bool
}

func (c *cancelAfterFirstRead) Read(p []byte) (int, error) {
	if !c.sent {
		c.sent = true
		n := copy(p, c.data)
		return n, nil
	}
	c.cancel()
	return copy(p, "ACGT\n"), nil
}

func TestPopNCanceledMidRecord(t *testing.T) {
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()
	src := &cancelAfterFirstRead{data: ">big\nACGT\n", cancel: cancel}
	r := fasta.NewReader(src)
	var items [4]fasta.T
	_, _, err := r.PopN(ctx, items[:])
	if !errors.Is(err, context.Canceled) {
		t.Fatalf("got %v, want context.Canceled", err)
	}
}
