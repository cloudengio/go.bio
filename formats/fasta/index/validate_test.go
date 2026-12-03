// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"bytes"
	"context"
	"errors"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"runtime"
	"slices"
	"strings"
	"testing"

	"cloudeng.io/cmdutil/boolexpr"
)

func buildFM(t testing.TB, fasta string, opts ...Option) *T {
	t.Helper()
	idx, err := Build(context.Background(), strings.NewReader(fasta), opts...)
	if err != nil {
		t.Fatal(err)
	}
	return idx
}

func serialize(t testing.TB, idx *T) []byte {
	t.Helper()
	var buf bytes.Buffer
	if _, err := idx.WriteTo(&buf); err != nil {
		t.Fatal(err)
	}
	return buf.Bytes()
}

func TestChecksumDetectsCorruption(t *testing.T) {
	idx := buildFM(t, testFASTA, WithSASampleRate(4))
	data := serialize(t, idx)
	n, err := idx.WriteTo(&bytes.Buffer{})
	if err != nil || n != int64(len(data)) {
		t.Fatalf("WriteTo returned %d, %v; wrote %d bytes", n, err, len(data))
	}
	if _, err := Read(bytes.NewReader(data)); err != nil {
		t.Fatal(err)
	}
	// Every single-byte change after the header must be detected, either
	// structurally or by the checksum, and must never panic.
	for i := len(fileMagic); i < len(data); i++ {
		bad := slices.Clone(data)
		bad[i] ^= 0x5a
		if _, err := Read(bytes.NewReader(bad)); err == nil {
			t.Fatalf("corruption at byte %d of %d not detected", i, len(data))
		}
	}
	// A missing checksum is an error.
	if _, err := Read(bytes.NewReader(data[:len(data)-4])); err == nil {
		t.Fatal("expected error for a missing checksum")
	}
	// The checksum is verified.
	bad := slices.Clone(data)
	bad[len(bad)-1] ^= 1
	if _, err := Read(bytes.NewReader(bad)); !errors.Is(err, ErrChecksum) {
		t.Fatalf("expected ErrChecksum, got %v", err)
	}
	// Version 1 files are rejected.
	old := slices.Clone(data)
	old[4] = 1
	if _, err := Read(bytes.NewReader(old)); err == nil || !strings.Contains(err.Error(), "unsupported version") {
		t.Fatalf("expected a version error, got %v", err)
	}
}

func serializeFM(t testing.TB, fm *fmIndex) []byte {
	t.Helper()
	var buf bytes.Buffer
	if err := fm.writeTo(&buf); err != nil {
		t.Fatal(err)
	}
	return buf.Bytes()
}

// queryFM exercises every query path of fm; it must never panic.
func queryFM(fm *fmIndex) {
	for _, q := range []string{"A", "AC", "ACGT", "GGCCTTAA", "TTTT", "\x01", "N"} {
		fm.contains([]byte(q))
		fm.count([]byte(q))
		fm.locate([]byte(q), 0)
	}
}

func TestFMIndexTableValidation(t *testing.T) {
	idx := buildFM(t, testFASTA, WithSASampleRate(2))
	data := serializeFM(t, idx.fm)
	if _, err := readFMIndex(bytes.NewReader(data)); err != nil {
		t.Fatal(err)
	}
	// Exhaustively apply single-byte changes to the serialized FM-index,
	// which has no checksum of its own: each must be rejected, or else
	// leave an index that can be queried without panicking.
	for i := range data {
		for _, x := range []byte{0x01, 0x80, 0xff} {
			bad := slices.Clone(data)
			bad[i] ^= x
			fm, err := readFMIndex(bytes.NewReader(bad))
			if err == nil {
				queryFM(fm)
			}
		}
	}
}

func FuzzReadFMIndex(f *testing.F) {
	for _, rate := range []int{0, 1, 4} {
		idx := buildFM(f, testFASTA, WithSASampleRate(rate))
		f.Add(serializeFM(f, idx.fm))
	}
	f.Fuzz(func(_ *testing.T, data []byte) {
		if fm, err := readFMIndex(bytes.NewReader(data)); err == nil {
			queryFM(fm)
		}
	})
}

func FuzzReadBinaryFuse16(f *testing.F) {
	bf, err := buildBinaryFuse16([]uint64{1, 2, 3, 4, 5})
	if err != nil {
		f.Fatal(err)
	}
	var buf bytes.Buffer
	if err := bf.writeTo(&buf); err != nil {
		f.Fatal(err)
	}
	f.Add(buf.Bytes())
	f.Fuzz(func(_ *testing.T, data []byte) {
		if bf, err := readBinaryFuse16(bytes.NewReader(data)); err == nil {
			for k := range uint64(16) {
				bf.contains(k)
			}
		}
	})
}

func TestReadRejectsHugeFuseFilter(t *testing.T) {
	var buf bytes.Buffer
	bw := &binWriter{w: &buf}
	bw.write(uint64(1))
	bw.write(uint32(1 << 18))
	bw.write(uint32(1 << 15))
	bw.write(uint64(1<<18) * uint64(1<<15)) // 2^33 fingerprints
	if _, err := readBinaryFuse16(bytes.NewReader(buf.Bytes())); err == nil {
		t.Fatal("expected error for a filter larger than math.MaxUint32")
	}
}

func TestValidateEntries(t *testing.T) {
	idx := buildFM(t, testFASTA)
	if err := idx.validateEntries(); err != nil {
		t.Fatal(err)
	}
	for _, mutate := range []func(e []Entry){
		func(e []Entry) { e[0], e[1] = e[1], e[0] },          // out of order
		func(e []Entry) { e[2].Length = idx.fm.n },           // past the end
		func(e []Entry) { e[1].Length = math.MaxUint64 - 1 }, // overflow
	} {
		bad := *idx
		bad.entries = slices.Clone(idx.entries)
		mutate(bad.entries)
		if err := bad.validateEntries(); err == nil {
			t.Errorf("expected error for entries %+v", bad.entries)
		}
	}
	// Empty records are valid.
	if err := buildFM(t, ">a\n>b\nACGT\n>c\n>d\n").validateEntries(); err != nil {
		t.Fatal(err)
	}
}

func TestQueriesWithControlBytes(t *testing.T) {
	// "ACGT" ends chr1 and "GGGG" starts chr2, separated by 0x01 in the
	// FM-index text, so a query spanning them must not match.
	idx := buildFM(t, ">chr1\nTTACGT\n>chr2\nGGGGTT\n", WithSASampleRate(1))
	span := []byte("ACGT\x01GGGG")
	if idx.Contains(span) || idx.ContainsRC(span) || idx.Count(span) != 0 ||
		idx.CountRC(span) != 0 || idx.Locate(span, 0) != nil || idx.LocateRC(span, 0) != nil {
		t.Fatal("a query containing the record separator matched")
	}
	if _, _, ok := idx.ContainsKmers([]byte("AC\x00GT"), 2, 0); ok {
		t.Fatal("a query containing the sentinel matched")
	}
	if idx.Contains(nil) || idx.Count([]byte{}) != 0 {
		t.Fatal("empty queries must not match")
	}
}

func TestKmerStrandSymmetry(t *testing.T) {
	// Property: for any sequence, including N, IUPAC codes, gaps, U and
	// lowercase, the k-mer hashes of a sequence and of its reverse
	// complement are the same multiset.
	rng := rand.New(rand.NewPCG(1, 2)) // #nosec G404 -- deterministic test data
	const alphabet = "ACGTacgtNnUuRY-"
	for range 500 {
		seq := make([]byte, 1+rng.IntN(80))
		for i := range seq {
			seq[i] = alphabet[rng.IntN(len(alphabet))]
		}
		k := 1 + rng.IntN(135)
		var fwd, rev []uint64
		hashKmers(seq, k, func(h uint64) { fwd = append(fwd, h) })
		hashKmers(ReverseComplement(seq), k, func(h uint64) { rev = append(rev, h) })
		slices.Sort(fwd)
		slices.Sort(rev)
		if !slices.Equal(fwd, rev) {
			t.Fatalf("k=%d seq=%q: hashes of the reverse complement differ", k, seq)
		}
	}

	// Case and U/T are folded, and k-mers containing N are skipped, so a
	// preserve-case RNA index matches DNA queries in either orientation.
	idx := buildFM(t, ">r\nacgUAcgunnACGUACGU\n", WithMode(ModeKmer), WithKmerSize(5), WithUppercase(false))
	for _, q := range []string{"ACGTACGT", "acgtacgt", "ACGTACGT", "ACGUACGU"} {
		if !idx.Contains([]byte(q)) || !idx.ContainsRC([]byte(q)) {
			t.Errorf("expected %q to match", q)
		}
	}
	for _, q := range []string{"ACGTACNACGTA", "UACGT"} {
		hits, total, ok := idx.ContainsKmers([]byte(q), 0, 1)
		if !ok || hits != total {
			t.Errorf("%q: %d/%d k-mers", q, hits, total)
		}
	}
	if hits, total, ok := idx.ContainsKmers([]byte("NNNNNNNN"), 0, 0); ok || hits != 0 || total != 0 {
		t.Errorf("all-N query: %d/%d %v", hits, total, ok)
	}
}

func TestKmerAccumulatorCompacts(t *testing.T) {
	var a kmerAccumulator
	for i := range kmerCompactThreshold + 10 {
		a.add(uint64(i % 1000))
	}
	if len(a.keys) > 1010 {
		t.Fatalf("duplicates were not compacted: %d keys", len(a.keys))
	}
	if a.compactAt != 2000 {
		t.Fatalf("compactAt = %d", a.compactAt)
	}
	bf, err := buildBinaryFuse16(a.keys)
	if err != nil {
		t.Fatal(err)
	}
	for k := range uint64(1000) {
		if !bf.contains(k) {
			t.Fatalf("missing key %d", k)
		}
	}
}

func TestSavePermissionsAndSampleRate(t *testing.T) {
	idx := buildFM(t, testFASTA, WithSASampleRate(8))
	if got := idx.SASampleRate(); got != 8 {
		t.Fatalf("SASampleRate = %d", got)
	}
	if got := buildFM(t, testFASTA, WithMode(ModeKmer)).SASampleRate(); got != 0 {
		t.Fatalf("kmer SASampleRate = %d", got)
	}
	var nilIdx *T
	if nilIdx.SASampleRate() != 0 {
		t.Fatal("nil SASampleRate")
	}
	path := filepath.Join(t.TempDir(), "ref.fidx")
	if err := idx.Save(path); err != nil {
		t.Fatal(err)
	}
	if runtime.GOOS != "windows" {
		fi, err := os.Stat(path)
		if err != nil {
			t.Fatal(err)
		}
		if perm := fi.Mode().Perm(); perm != 0o644 {
			t.Fatalf("saved index has mode %v", perm)
		}
	}
	if err := idx.Save(filepath.Join(t.TempDir(), "missing", "ref.fidx")); err == nil {
		t.Fatal("expected an error saving to a missing directory")
	}
}

func TestSeqOperandRejectsIDOnlyIndex(t *testing.T) {
	idx := buildFM(t, testFASTA, WithMode(ModeIDOnly))
	path := filepath.Join(t.TempDir(), "id.fidx")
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
	if _, err := p.Parse("seq-in=" + path); err == nil || !strings.Contains(err.Error(), "no sequence data") {
		t.Fatalf("expected an error for an ID-only index, got %v", err)
	}
	expr, err := p.Parse("id-in=" + path)
	if err != nil {
		t.Fatal(err)
	}
	if !expr.Eval(&rec{ID: "chr2"}) {
		t.Fatal("expected id-in match")
	}
	if _, err := boolexpr.New(boolexpr.NewOperandItem(
		NewSeqOperandWithIndex[rec]("seq-in", "seq", idx, func(r *rec) []byte { return r.Seq }, true))); err == nil {
		t.Fatal("expected an error for an in-memory ID-only index")
	}
	if doc := NewSeqOperandWithIndex[rec]("s", "seq", idx, nil, true).Document(); !strings.Contains(doc, "reverse complement") {
		t.Fatalf("doc: %q", doc)
	}
}

func TestKmer128HomopolymersAndLargeK(t *testing.T) {
	polyA := strings.Repeat("A", 128)
	idx := buildFM(t, ">polyA\n"+polyA+"\n", WithMode(ModeKmer), WithKmerSize(128))
	if !idx.Contains([]byte(polyA)) || !idx.ContainsRC([]byte(strings.Repeat("T", 128))) {
		t.Fatal("expected 128-bp polyA/polyT match")
	}
	for _, base := range []string{"C", "G"} {
		q := []byte(strings.Repeat(base, 128))
		if idx.Contains(q) || idx.ContainsRC(q) {
			t.Fatalf("128-bp poly%s unexpectedly collided with polyA", base)
		}
	}
	// Larger k (>128) and arbitrary mixed sequence.
	seq := strings.Repeat("ACGT", 40) // 160 bp
	idx140 := buildFM(t, ">long\n"+seq+"\n", WithMode(ModeKmer), WithKmerSize(140))
	if !idx140.Contains([]byte(seq[:140])) || !idx140.ContainsRC(ReverseComplement([]byte(seq[:140]))) {
		t.Fatal("expected 140-mer match")
	}
	if idx140.Contains([]byte(strings.Repeat("A", 140))) {
		t.Fatal("unexpected match for 140-bp polyA")
	}
}

func TestContainsKmersStrand(t *testing.T) {
	idx := buildFM(t, ">r\nAAAA\n")
	if hits, total, ok := idx.ContainsKmers([]byte("TTTT"), 2, 0.5); ok || hits != 0 || total != 3 {
		t.Fatalf("forward ContainsKmers(TTTT) = (%d, %d, %v), want (0, 3, false)", hits, total, ok)
	}
	if hits, total, ok := idx.ContainsKmersRC([]byte("TTTT"), 2, 0.5); !ok || hits != 3 || total != 3 {
		t.Fatalf("ContainsKmersRC(TTTT) = (%d, %d, %v), want (3, 3, true)", hits, total, ok)
	}
}

func TestNonZeroInitialCheckpointRejected(t *testing.T) {
	fm := &fmIndex{
		n:          2,
		sigma:      2,
		bitsPerSym: 1,
		symToByte:  []byte{0, 'A'},
		cTable:     []uint64{0, 1},
		planes:     []uint64{0}, // two symbols, invalid non-zero initial checkpoint offsets
		ck32:       []uint32{1, 0, 1, 1},
	}
	fm.byteToSym[0] = 0
	fm.byteToSym['A'] = 1
	if err := fm.validateTables(numBlocks(fm.n)); err == nil {
		t.Fatal("expected error for non-zero initial FM-index checkpoint")
	}
}
