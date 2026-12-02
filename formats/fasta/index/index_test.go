// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"bytes"
	"context"
	"index/suffixarray"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"

	"cloudeng.io/cmdutil/boolexpr"
)

const testFASTA = "" +
	">chr1 human chromosome 1\n" +
	"acgtACGTNNttaaGGCC\n" +
	">chr2 mouse chromosome 2\n" +
	"GGGGAAAATTTTCCCC\n" +
	">pal palindrome\n" +
	"ATATAT\n"

func TestSAISMatchesStdlib(t *testing.T) {
	alpha := []byte{'A', 'C', 'G', 'T', 1}
	cases := [][]byte{
		{0},
		{'A', 0},
		{'B', 'A', 0},
		[]byte("banana\x00"),
		[]byte("aaaaaaaaaa\x00"),
		[]byte("mississippi\x00"),
	}
	for _, length := range []int{17, 64, 255, 1024} {
		buf := make([]byte, length+1)
		for i := range length {
			buf[i] = alpha[mix64(uint64(i+length*131))%uint64(len(alpha))]
		}
		buf[length] = 0
		cases = append(cases, buf)
	}

	for idx, text := range cases {
		sa := make([]int32, len(text))
		sais(text, sa, 256)

		// Verify against brute-force lexicographical suffix order.
		want := make([]int32, len(text))
		for i := range want {
			want[i] = int32(i)
		}
		slices.SortFunc(want, func(a, b int32) int {
			return bytes.Compare(text[a:], text[b:])
		})
		if !slices.Equal(sa, want) {
			t.Fatalf("case %d (len=%d): SAIS mismatch\ngot:  %v\nwant: %v", idx, len(text), sa[:min(20, len(sa))], want[:min(20, len(want))])
		}

		// Cross-check substring lookup with stdlib suffixarray.
		if len(text) > 5 {
			ref := suffixarray.New(text)
			q := text[1:min(5, len(text)-1)]
			if len(ref.Lookup(q, -1)) == 0 {
				t.Fatalf("stdlib lookup sanity check failed")
			}
		}
	}
}

func TestBinaryFuseAndNTHash(t *testing.T) {
	// Empty filter.
	empty, err := buildBinaryFuse16(nil)
	if err != nil {
		t.Fatal(err)
	}
	if empty.contains(123) {
		t.Fatal("empty filter should return false")
	}

	// Small and medium key sets: 0 false negatives, very low false positive rate.
	for _, n := range []int{1, 2, 3, 10, 100, 10000} {
		keys := make([]uint64, n)
		for i := range n {
			keys[i] = mix64(uint64(i + 1))
		}
		bf, err := buildBinaryFuse16(keys)
		if err != nil {
			t.Fatalf("n=%d: build failed: %v", n, err)
		}
		for i, k := range keys {
			if !bf.contains(k) {
				t.Fatalf("n=%d: false negative at key %d", n, i)
			}
		}
		if n == 10000 {
			checkFuseFPR(t, bf)
		}
	}

	// Canonical property across pure ACGT and non-ACGT/IUPAC sequences.
	for _, dna := range [][]byte{
		[]byte("ACGTACGTGATTACAACGTACGT"),
		[]byte("ACGTNNRYACGTMKACGT"),
	} {
		var fwd, rev []uint64
		hashKmers(dna, 7, func(h uint64) { fwd = append(fwd, h) })
		hashKmers(ReverseComplement(dna), 7, func(h uint64) { rev = append(rev, h) })
		slices.Reverse(rev)
		if !slices.Equal(fwd, rev) {
			t.Fatalf("canonical k-mer symmetry failed for %q:\nfwd: %v\nrev: %v", dna, fwd, rev)
		}
	}
}

func checkFuseFPR(t *testing.T, bf *binaryFuse16) {
	t.Helper()
	fps := 0
	const probes = 50000
	for i := range probes {
		if bf.contains(mix64(uint64(1_000_000 + i))) {
			fps++
		}
	}
	if fps > 20 {
		t.Fatalf("too many false positives: %d/%d", fps, probes)
	}
}

func TestFMIndexMetadataAndIDs(t *testing.T) {
	idx, err := Build(context.Background(), strings.NewReader(testFASTA), WithSASampleRate(4))
	if err != nil {
		t.Fatal(err)
	}
	if idx.NumSeqs() != 3 || idx.TotalBases() != 40 || idx.Mode() != ModeFMIndex {
		t.Fatalf("unexpected metadata: seqs=%d bases=%d mode=%s", idx.NumSeqs(), idx.TotalBases(), idx.Mode())
	}
	if !idx.HasID("chr1") || !idx.HasID("chr2") || !idx.HasID("pal") || idx.HasID("chr3") {
		t.Fatal("HasID mismatch")
	}
	if info, ok := idx.Info("chr2"); !ok || info.Length != 16 || info.Description != "mouse chromosome 2" {
		t.Fatalf("unexpected Info(chr2): %+v, %v", info, ok)
	}
}

func TestFMIndexContains(t *testing.T) {
	idx, err := Build(context.Background(), strings.NewReader(testFASTA), WithSASampleRate(4))
	if err != nil {
		t.Fatal(err)
	}
	if !idx.Contains([]byte("acgtacgt")) || !idx.Contains([]byte("GGGGAAAA")) {
		t.Fatal("expected exact matches")
	}
	if idx.Contains([]byte("GGCCGGGG")) {
		t.Fatal("query should not match across chr1/chr2 boundary")
	}
	if idx.Contains(nil) || idx.Contains([]byte("ZZZZ")) {
		t.Fatal("expected false for empty or absent query")
	}
	if idx.Contains([]byte("GGCCTTAA")) || !idx.ContainsRC([]byte("GGCCTTAA")) {
		t.Fatal("reverse complement mismatch for GGCCTTAA")
	}
}

func TestFMIndexCountAndLocate(t *testing.T) {
	idx, err := Build(context.Background(), strings.NewReader(testFASTA), WithSASampleRate(4))
	if err != nil {
		t.Fatal(err)
	}
	if got := idx.Count([]byte("ACGT")); got != 2 {
		t.Fatalf("Count(ACGT) = %d, want 2", got)
	}
	if got := idx.CountRC([]byte("ATATAT")); got != 1 {
		t.Fatalf("CountRC(ATATAT) palindrome = %d, want 1", got)
	}
	hits := idx.Locate([]byte("TTAA"), 0)
	if len(hits) != 1 || hits[0].ID != "chr1" || hits[0].Offset != 10 || hits[0].ReverseComplement {
		t.Fatalf("Locate(TTAA) = %+v", hits)
	}
	rcHits := idx.LocateRC([]byte("GGCCTTAA"), 0)
	if len(rcHits) != 1 || rcHits[0].ID != "chr1" || rcHits[0].Offset != 10 || !rcHits[0].ReverseComplement {
		t.Fatalf("LocateRC(GGCCTTAA) = %+v", rcHits)
	}
}

func TestFMIndexSaveOpenAndOptions(t *testing.T) {
	ctx := context.Background()
	idx, err := Build(ctx, strings.NewReader(testFASTA), WithSASampleRate(4))
	if err != nil {
		t.Fatal(err)
	}
	hits := idx.Locate([]byte("TTAA"), 0)

	path := filepath.Join(t.TempDir(), "test.fidx")
	if err := idx.Save(path); err != nil {
		t.Fatal(err)
	}
	loaded, err := Open(path)
	if err != nil {
		t.Fatal(err)
	}
	if !loaded.HasID("chr1") || !loaded.ContainsRC([]byte("GGCCTTAA")) || loaded.Count([]byte("ACGT")) != 2 {
		t.Fatal("loaded FM-index query mismatch")
	}
	if got := loaded.Locate([]byte("TTAA"), 1); !reflect.DeepEqual(got, hits) {
		t.Fatalf("loaded Locate mismatch: %+v vs %+v", got, hits)
	}

	// Count-only FM-index (WithSASampleRate(0)) and case-sensitive indexing (WithUppercase(false)).
	countOnly, err := Build(ctx, strings.NewReader(testFASTA), WithSASampleRate(0), WithUppercase(false))
	if err != nil {
		t.Fatal(err)
	}
	if countOnly.Count([]byte("acgt")) != 1 || countOnly.Count([]byte("ACGT")) != 1 {
		t.Fatal("expected case-sensitive counts")
	}
	if countOnly.Locate([]byte("acgt"), 0) != nil {
		t.Fatal("expected nil Locate when SA sampling is disabled")
	}

	// Negative / error paths for Open and Read.
	if _, err := Open(filepath.Join(t.TempDir(), "missing.fidx")); err == nil {
		t.Fatal("expected error opening missing index file")
	}
	if _, err := Read(strings.NewReader("BADMAGIC12345678")); err == nil {
		t.Fatal("expected error for invalid header magic")
	}
	if _, err := Read(strings.NewReader("FIDX")); err == nil {
		t.Fatal("expected error for truncated header")
	}
}

func TestKmerMode(t *testing.T) {
	ctx := context.Background()
	kidx, err := Build(ctx, strings.NewReader(testFASTA), WithMode(ModeKmer), WithKmerSize(4))
	if err != nil {
		t.Fatal(err)
	}
	if kidx.Mode() != ModeKmer || kidx.KmerSize() != 4 {
		t.Fatalf("unexpected kmer mode/size: %v, %d", kidx.Mode(), kidx.KmerSize())
	}
	if !kidx.Contains([]byte("ACGTACGT")) || !kidx.ContainsRC([]byte("GGCCTTAA")) || !kidx.ContainsRC([]byte("GGCCTTAANNACGT")) {
		t.Fatal("expected kmer containment match")
	}
	if hits, total, ok := kidx.ContainsKmers([]byte("GGGGCCCC"), 4, 0.2); !ok || total != 5 || hits == 0 {
		t.Fatalf("ContainsKmers = (%d, %d, %v)", hits, total, ok)
	}

	path := filepath.Join(t.TempDir(), "kmer.fidx")
	if err := kidx.Save(path); err != nil {
		t.Fatal(err)
	}
	kloaded, err := Open(path)
	if err != nil {
		t.Fatal(err)
	}
	if !kloaded.Contains([]byte("ACGTACGT")) || !kloaded.HasID("chr2") {
		t.Fatal("loaded kmer index mismatch")
	}
}

func TestIDOnlyMode(t *testing.T) {
	ctx := context.Background()
	idIdx, err := Build(ctx, strings.NewReader(testFASTA), WithMode(ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	if !idIdx.HasID("chr1") || idIdx.Contains([]byte("ACGT")) {
		t.Fatal("unexpected ID-only index behavior")
	}
	idPath := filepath.Join(t.TempDir(), "id.fidx")
	if err := idIdx.Save(idPath); err != nil {
		t.Fatal(err)
	}
	idLoaded, err := Open(idPath)
	if err != nil {
		t.Fatal(err)
	}
	if !idLoaded.HasID("pal") {
		t.Fatal("loaded ID-only index missing pal")
	}
}

func TestMalformedIndexAndNilGuards(t *testing.T) {
	var nilIdx *T
	if nilIdx.Mode() != ModeFMIndex || nilIdx.KmerSize() != 0 || nilIdx.NumSeqs() != 0 || nilIdx.TotalBases() != 0 || nilIdx.HasID("x") || nilIdx.Contains([]byte("A")) {
		t.Fatal("unexpected behavior on nil *T")
	}
	if _, err := Build(context.Background(), strings.NewReader(testFASTA), WithMode(ModeKmer), WithKmerSize(0)); err == nil {
		t.Fatal("expected error for WithKmerSize(0)")
	}

	// Corrupt numEntries on short stream must fail cleanly without OOM.
	var hdr bytes.Buffer
	bw := &binWriter{w: &hdr}
	bw.writeBytes(fileMagic[:])
	bw.write(uint8(ModeIDOnly))
	bw.write(uint32(31))
	bw.write(uint8(1))
	bw.write(uint64(10))
	bw.write(uint32(0xffffffff))
	if _, err := Read(bytes.NewReader(hdr.Bytes())); err == nil {
		t.Fatal("expected error reading truncated entries")
	}

	// Invalid Binary Fuse geometry.
	var badFuse bytes.Buffer
	fbw := &binWriter{w: &badFuse}
	fbw.write(uint64(1))
	fbw.write(uint32(3)) // not power of 2
	fbw.write(uint32(4))
	fbw.write(uint64(12))
	if _, err := readBinaryFuse16(bytes.NewReader(badFuse.Bytes())); err == nil {
		t.Fatal("expected error for non-power-of-2 fuse segment length")
	}

	// Invalid FM-index header / planes mismatch.
	var badFM bytes.Buffer
	fmb := &binWriter{w: &badFM}
	fmb.write(uint64(10))
	fmb.write(uint8(0)) // sigma == 0
	fmb.write(uint8(1))
	if _, err := readFMIndex(bytes.NewReader(badFM.Bytes())); err == nil {
		t.Fatal("expected error for sigma == 0 FM-index")
	}
}

func TestModesAndBoolExprIntegration(t *testing.T) {
	for _, s := range []string{"", "fm", "fmindex", "kmer", "id"} {
		if _, err := ParseMode(s); err != nil {
			t.Fatalf("ParseMode(%q) failed: %v", s, err)
		}
	}
	if _, err := ParseMode("bogus"); err == nil {
		t.Fatal("expected error for bogus mode")
	}

	ctx := context.Background()
	idx, err := Build(ctx, strings.NewReader(testFASTA))
	if err != nil {
		t.Fatal(err)
	}
	path := filepath.Join(t.TempDir(), "ref.fidx")
	if err := idx.Save(path); err != nil {
		t.Fatal(err)
	}

	type rec struct {
		ID  string
		Seq []byte
	}
	p := boolexpr.NewParser()
	p.RegisterOperand("id-in", NewIDOperand[rec]("ID", func(r *rec) string { return r.ID }))
	p.RegisterOperand("seq-in", NewSeqOperand[rec]("seq", func(r *rec) []byte { return r.Seq }, false))
	p.RegisterOperand("seq-rc-in", NewSeqOperand[rec]("seq", func(r *rec) []byte { return r.Seq }, true))

	expr, err := p.Parse("id-in=" + path + " && seq-rc-in=" + path)
	if err != nil {
		t.Fatal(err)
	}
	if !expr.Eval(&rec{ID: "chr1", Seq: []byte("GGCCTTAA")}) {
		t.Fatal("expected match for chr1 + RC seq")
	}
	if expr.Eval(&rec{ID: "missing", Seq: []byte("GGCCTTAA")}) {
		t.Fatal("expected false for missing ID")
	}

	ClearCache()

	progExpr, err := boolexpr.New(
		boolexpr.NewOperandItem(NewIDOperandWithIndex[rec]("id-in", "ID", idx, func(r *rec) string { return r.ID })),
		boolexpr.AND(),
		boolexpr.NewOperandItem(NewSeqOperandWithIndex[rec]("seq-in", "seq", idx, func(r *rec) []byte { return r.Seq }, false)),
	)
	if err != nil {
		t.Fatal(err)
	}
	if !progExpr.Eval(&rec{ID: "chr2", Seq: []byte("GGGGAAAA")}) {
		t.Fatal("expected programmatic expression match")
	}
}

func BenchmarkBuildFMIndex(b *testing.B) {
	bases := []byte("ACGT")
	seq := make([]byte, 100*1024)
	for i := range seq {
		seq[i] = bases[mix64(uint64(i+1))%4]
	}
	fastaBytes := append([]byte(">seq1\n"), seq...)
	fastaBytes = append(fastaBytes, '\n')
	ctx := context.Background()
	b.ReportAllocs()
	for b.Loop() {
		if _, err := Build(ctx, bytes.NewReader(fastaBytes)); err != nil {
			b.Fatal(err)
		}
	}
}

func BenchmarkFMContains(b *testing.B) {
	bases := []byte("ACGT")
	seq := make([]byte, 200*1024)
	for i := range seq {
		seq[i] = bases[mix64(uint64(i+1))%4]
	}
	fastaBytes := append([]byte(">seq1\n"), seq...)
	idx, err := Build(context.Background(), bytes.NewReader(fastaBytes))
	if err != nil {
		b.Fatal(err)
	}
	query := seq[50000:50100]
	b.ReportAllocs()
	for b.Loop() {
		if !idx.Contains(query) {
			b.Fatal("expected match")
		}
	}
}

func BenchmarkHasID(b *testing.B) {
	var sb strings.Builder
	for i := range 1000 {
		sb.WriteString(">contig_")
		sb.WriteByte(byte('0' + i%10))
		sb.WriteString("_")
		sb.WriteByte(byte('a' + (i/10)%26))
		sb.WriteString("_")
		sb.WriteByte(byte('a' + (i/260)%26))
		sb.WriteString("\nACGTACGT\n")
	}
	idx, err := Build(context.Background(), strings.NewReader(sb.String()), WithMode(ModeIDOnly))
	if err != nil {
		b.Fatal(err)
	}
	b.ReportAllocs()
	for b.Loop() {
		if idx.HasID("nonexistent_contig") {
			b.Fatal("unexpected hit")
		}
	}
}
