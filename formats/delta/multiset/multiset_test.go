// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package multiset_test

import (
	"bytes"
	"context"
	"errors"
	"fmt"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/delta/multiset"
)

const testDeltaBody = `>ref1 qry1 10000 5000
1 150 1 151 3 3 0
-5
0
500 599 450 351 2 2 0
10
-10
0
>ref2 qry1 20000 5000
1 400 101 500 5 5 0
0
>ref1 qry2 10000 4000
100 300 50 250 1 1 0
0
>ref3 qry3 15000 3000
10 210 10 210 0 0 0
0
`

func writeDeltaFile(t *testing.T, dir, name, hdr1, prog, body string) string {
	t.Helper()
	p := filepath.Join(dir, name)
	content := hdr1 + "\n" + prog + "\n" + body
	if err := os.WriteFile(p, []byte(content), 0o600); err != nil {
		t.Fatal(err)
	}
	return p
}

func TestChunkBoundaryTorture(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	path := writeDeltaFile(t, dir, "a.delta", "/path/a/ref.fa /path/a/qry.fa", "NUCMER", testDeltaBody)

	refDigest, err := multiset.ComputeDigest(ctx, []string{path}, multiset.WithThreads(1))
	if err != nil {
		t.Fatalf("reference ComputeDigest: %v", err)
	}
	if refDigest.TotalRecords != 4 {
		t.Fatalf("TotalRecords = %d, want 4", refDigest.TotalRecords)
	}

	for _, chunkSize := range []int64{17, 64, 128, 1024, 65536} {
		for _, bufSize := range []int64{64, 256, 4096} {
			for _, threads := range []int{1, 4, 16} {
				d, err := multiset.ComputeDigest(ctx, []string{path},
					multiset.WithChunkSize(chunkSize),
					multiset.WithReadBufferSize(bufSize),
					multiset.WithThreads(threads),
				)
				if err != nil {
					t.Fatalf("chunk=%d buf=%d threads=%d failed: %v", chunkSize, bufSize, threads, err)
				}
				if !refDigest.Equal(d) {
					t.Fatalf("digest mismatch at chunk=%d buf=%d threads=%d:\n got: %+v\nwant: %+v",
						chunkSize, bufSize, threads, d, refDigest)
				}
			}
		}
	}
}

func TestShuffledAndShardedEquivalence(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	full := writeDeltaFile(t, dir, "full.delta", "/orig/ref.fa /orig/qry.fa", "NUCMER", testDeltaBody)

	// Split the 4 records into 3 shards in reverse order with different line-1 paths.
	recs := []string{
		">ref3 qry3 15000 3000\n10 210 10 210 0 0 0\n0\n",
		">ref1 qry2 10000 4000\n100 300 50 250 1 1 0\n0\n",
		">ref2 qry1 20000 5000\n1 400 101 500 5 5 0\n0\n",
		">ref1 qry1 10000 5000\n1 150 1 151 3 3 0\n-5\n0\n500 599 450 351 2 2 0\n10\n-10\n0\n",
	}
	s1 := writeDeltaFile(t, dir, "s1.delta", "/shard1/r.fa /shard1/q.fa", "NUCMER", recs[0]+recs[1])
	s2 := writeDeltaFile(t, dir, "s2.delta", "/shard2/r.fa /shard2/q.fa", "NUCMER", recs[2])
	s3 := writeDeltaFile(t, dir, "s3.delta", "/shard3/r.fa /shard3/q.fa", "NUCMER", recs[3])

	res, err := multiset.Compare(ctx, multiset.FileSource(full), multiset.FileSource(s1, s2, s3),
		multiset.WithThreads(4),
		multiset.WithPerQuery(true),
		multiset.WithDiffBuckets(4),
	)
	if err != nil {
		t.Fatalf("Compare failed: %v", err)
	}
	if !res.Match {
		t.Fatalf("expected MATCH for shuffled/sharded equivalent files:\n%s", res.String())
	}
}

func TestMultiplicityAndExactDiffs(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	left := writeDeltaFile(t, dir, "left.delta", "r q", "NUCMER", testDeltaBody)

	cases := []struct {
		name           string
		body           string
		wantRecordDiff multiset.DiffKind
		wantContigKind multiset.ContigDiffKind
		wantDetail     string
	}{
		{
			name:           "duplicate_right",
			body:           testDeltaBody + ">ref3 qry3 15000 3000\n10 210 10 210 0 0 0\n0\n",
			wantRecordDiff: multiset.DiffDuplicateRight,
			wantContigKind: "COUNT_MISMATCH",
		},
		{
			name:           "only_in_left",
			body:           strings.Replace(testDeltaBody, ">ref3 qry3 15000 3000\n10 210 10 210 0 0 0\n0\n", "", 1),
			wantRecordDiff: multiset.DiffOnlyInLeft,
			wantContigKind: "MISSING_RIGHT",
		},
		{
			name:           "body_diff",
			body:           strings.Replace(testDeltaBody, "10 210 10 210 0 0 0", "10 210 10 210 1 1 0", 1),
			wantRecordDiff: multiset.DiffBody,
			wantContigKind: "BODY_MISMATCH",
			wantDetail:     "- 10 210 10 210 0 0 0",
		},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			right := writeDeltaFile(t, dir, tc.name+".delta", "r q", "NUCMER", tc.body)
			res, err := multiset.Compare(ctx, multiset.FileSource(left), multiset.FileSource(right),
				multiset.WithPerQuery(true),
				multiset.WithDiffBuckets(4),
			)
			if err != nil {
				t.Fatalf("Compare %s: %v", tc.name, err)
			}
			if res.Match || len(res.RecordDiffs) != 1 || res.RecordDiffs[0].Kind != tc.wantRecordDiff {
				t.Fatalf("expected %s, got %+v", tc.wantRecordDiff, res)
			}
			if len(res.ContigDiffs) != 1 || res.ContigDiffs[0].Kind != tc.wantContigKind {
				t.Fatalf("expected %s, got %+v", tc.wantContigKind, res.ContigDiffs)
			}
			if tc.wantDetail != "" && !strings.Contains(res.RecordDiffs[0].Detail, tc.wantDetail) {
				t.Fatalf("expected detail %q in %q", tc.wantDetail, res.RecordDiffs[0].Detail)
			}
		})
	}
}

func TestCanonicalAlignmentsAndDigestRoundTrip(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()

	bodyA := ">ref1 qry1 10000 5000\n1 150 1 151 3 3 0\n-5\n0\n500 599 450 351 2 2 0\n10\n-10\n0\n"
	bodyB := ">ref1 qry1 10000 5000\n500 599 450 351 2 2 0\n10\n-10\n0\n1 150 1 151 3 3 0\n-5\n0\n"

	fileA := writeDeltaFile(t, dir, "a.delta", "r q", "NUCMER", bodyA)
	fileB := writeDeltaFile(t, dir, "b.delta", "r q", "NUCMER", bodyB)

	resRaw, err := multiset.Compare(ctx, multiset.FileSource(fileA), multiset.FileSource(fileB), multiset.WithDiffBuckets(1))
	if err != nil {
		t.Fatalf("Compare raw: %v", err)
	}
	if resRaw.Match || len(resRaw.RecordDiffs) != 1 || resRaw.RecordDiffs[0].Kind != multiset.DiffBody {
		t.Fatalf("expected raw BODY_DIFF, got %+v", resRaw)
	}

	dA, err := multiset.ComputeDigest(ctx, []string{fileA}, multiset.WithCanonicalAlignments(true), multiset.WithPerQuery(true))
	if err != nil {
		t.Fatalf("ComputeDigest canonical: %v", err)
	}
	var buf bytes.Buffer
	if err := multiset.WriteDigest(&buf, dA); err != nil {
		t.Fatalf("WriteDigest: %v", err)
	}
	loaded, err := multiset.ReadDigest(&buf)
	if err != nil {
		t.Fatalf("ReadDigest: %v", err)
	}
	if !slices.Equal(dA.Buckets(), loaded.Buckets()) {
		t.Fatal("bucket round-trip mismatch")
	}

	resCanon, err := multiset.Compare(ctx, multiset.DigestSource(loaded), multiset.FileSource(fileB),
		multiset.WithCanonicalAlignments(true),
		multiset.WithPerQuery(true),
	)
	if err != nil {
		t.Fatalf("Compare canonical: %v", err)
	}
	if !resCanon.Match {
		t.Fatalf("expected canonical MATCH, got:\n%s", resCanon.String())
	}
}

func TestEmptyAndCRLF(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	lf := writeDeltaFile(t, dir, "lf.delta", "r q", "NUCMER", testDeltaBody)
	crlf := writeDeltaFile(t, dir, "crlf.delta", "r q\r", "NUCMER\r", strings.ReplaceAll(testDeltaBody, "\n", "\r\n"))

	res, err := multiset.Compare(ctx, multiset.FileSource(lf), multiset.FileSource(crlf), multiset.WithNormalizeCRLF(true))
	if err != nil {
		t.Fatalf("Compare CRLF: %v", err)
	}
	if !res.Match {
		t.Fatalf("expected CRLF normalized MATCH, got %s", res.String())
	}

	empty := writeDeltaFile(t, dir, "empty.delta", "r q", "NUCMER", "")
	d, err := multiset.ComputeDigest(ctx, []string{empty})
	if err != nil || d.TotalRecords != 0 {
		t.Fatalf("empty delta digest: d=%+v err=%v", d, err)
	}
}

func manyQueriesBody(nQueries, perQuery int) string {
	var sb strings.Builder
	for i := range nQueries {
		for j := range perQuery {
			fmt.Fprintf(&sb, ">r%d q%d 10000 5000\n%d 150 1 151 3 3 0\n0\n", j, i, i+1)
		}
	}
	return sb.String()
}

func TestInvalidInputs(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	good := ">ref1 qry1 10000 5000\n1 150 1 151 3 3 0\n0\n"
	for _, tc := range []struct {
		name, hdr, prog, body, want string
	}{
		{"not_record_after_header", "r q", "NUCMER", "1 150 1 151 3 3 0\n" + good, "expected '>' after file header"},
		{"record_missing_query", "r q", "NUCMER", good + strings.Repeat(good, 50) + ">onlyref\n0\n" + good, "invalid delta record framing"},
		{"bad_program", "r q", "BLAST", good, "expected NUCMER or PROMER"},
		{"bad_line1", "r", "NUCMER", good, "expected 2 file paths"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			p := writeDeltaFile(t, dir, tc.name+".delta", tc.hdr, tc.prog, tc.body)
			_, err := multiset.ComputeDigest(ctx, []string{p},
				multiset.WithThreads(4), multiset.WithChunkSize(64), multiset.WithReadBufferSize(64))
			if err == nil || !strings.Contains(err.Error(), tc.want) || !strings.Contains(err.Error(), p) {
				t.Fatalf("got error %v, want one mentioning %q and %s", err, tc.want, p)
			}
		})
	}

	nuc := writeDeltaFile(t, dir, "nuc.delta", "r q", "NUCMER", good)
	pro := writeDeltaFile(t, dir, "pro.delta", "r q", "PROMER", good)
	if _, err := multiset.ComputeDigest(ctx, []string{nuc, pro}); err == nil || !strings.Contains(err.Error(), "does not match") {
		t.Fatalf("mixed programs: got %v", err)
	}
	if _, err := multiset.Compare(ctx, multiset.FileSource(nuc), multiset.FileSource(pro)); err == nil || !strings.Contains(err.Error(), "mismatched programs") {
		t.Fatalf("compare mixed programs: got %v", err)
	}
	if _, err := multiset.ComputeDigest(ctx, []string{nuc}, multiset.WithBuckets(100)); err == nil {
		t.Fatal("expected error for non-power-of-2 buckets")
	}
}

func TestPROMER(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	// PROMER may record reference coordinates in descending order.
	body := ">ref1 qry1 3000 3000\n900 601 1 300 5 5 0\n0\n>ref1 qry2 3000 3000\n1 300 1 300 0 0 0\n0\n"
	a := writeDeltaFile(t, dir, "a.delta", "r q", "PROMER", body)
	b := writeDeltaFile(t, dir, "b.delta", "r2 q2", "PROMER",
		">ref1 qry2 3000 3000\n1 300 1 300 0 0 0\n0\n>ref1 qry1 3000 3000\n900 601 1 300 5 5 0\n0\n")
	res, err := multiset.Compare(ctx, multiset.FileSource(a), multiset.FileSource(b))
	if err != nil {
		t.Fatal(err)
	}
	if !res.Match || res.Left.Program != "PROMER" || res.Left.TotalRecords != 2 {
		t.Fatalf("unexpected PROMER result:\n%s", res.String())
	}
}

func TestMissingTrailingNewline(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	full := writeDeltaFile(t, dir, "full.delta", "r q", "NUCMER", testDeltaBody)
	trimmed := writeDeltaFile(t, dir, "trimmed.delta", "r q", "NUCMER", strings.TrimSuffix(testDeltaBody, "\n"))
	for _, chunk := range []int64{17, 1 << 20} {
		res, err := multiset.Compare(ctx, multiset.FileSource(full), multiset.FileSource(trimmed),
			multiset.WithChunkSize(chunk), multiset.WithReadBufferSize(64))
		if err != nil {
			t.Fatal(err)
		}
		if !res.Match {
			t.Fatalf("chunk=%d: missing final newline should not change the digest:\n%s", chunk, res.String())
		}
	}
}

func TestDigestSettingsAdopted(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	lf := writeDeltaFile(t, dir, "lf.delta", "r q", "NUCMER", testDeltaBody)
	crlf := writeDeltaFile(t, dir, "crlf.delta", "r q\r", "NUCMER\r", strings.ReplaceAll(testDeltaBody, "\n", "\r\n"))

	d, err := multiset.ComputeDigest(ctx, []string{lf},
		multiset.WithNormalizeCRLF(true), multiset.WithBuckets(16), multiset.WithPerQuery(true))
	if err != nil {
		t.Fatal(err)
	}
	// Options passed to Compare that conflict with the digest are overridden.
	for _, src := range []struct {
		name        string
		left, right multiset.Source
	}{
		{"digest_left", multiset.DigestSource(d), multiset.FileSource(crlf)},
		{"digest_right", multiset.FileSource(crlf), multiset.DigestSource(d)},
	} {
		res, err := multiset.Compare(ctx, src.left, src.right, multiset.WithBuckets(4096), multiset.WithNormalizeCRLF(false))
		if err != nil {
			t.Fatalf("%s: %v", src.name, err)
		}
		if !res.Match || res.Left.NumBuckets != 16 || !res.Right.NormalizeCRLF || res.LeftDigest.PerQuery == nil || res.RightDigest.PerQuery == nil {
			t.Fatalf("%s: expected MATCH using the digest's settings, got:\n%s", src.name, res.String())
		}
	}

	d2, err := multiset.ComputeDigest(ctx, []string{lf}, multiset.WithBuckets(16))
	if err != nil {
		t.Fatal(err)
	}
	if _, err := multiset.Compare(ctx, multiset.DigestSource(d), multiset.DigestSource(d2)); err == nil || !strings.Contains(err.Error(), "normalize_crlf") {
		t.Fatalf("conflicting digests: got %v", err)
	}
	if _, err := multiset.Compare(ctx, multiset.DigestSource(d), multiset.FileSource(lf), multiset.WithDiffBuckets(1)); err == nil || !strings.Contains(err.Error(), "Pass 2") {
		t.Fatalf("diff buckets with digest: got %v", err)
	}
}

func checkCappedPerQuery(t *testing.T, label string, d *multiset.Digest, maxContigs int, perQuery uint64) {
	t.Helper()
	if len(d.PerQuery) == 0 || len(d.PerQuery) > maxContigs || d.PerQueryLevel == 0 {
		t.Fatalf("%s: %d contigs at level %d, want 1..%d at level > 0",
			label, len(d.PerQuery), d.PerQueryLevel, maxContigs)
	}
	for q, cs := range d.PerQuery {
		if cs.Count != perQuery {
			t.Fatalf("%s: %s has partial count %d", label, q, cs.Count)
		}
	}
}

func TestMaxContigsDeterministic(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	const nQueries, maxContigs = 2000, 100
	const perQuery uint64 = 3
	p := writeDeltaFile(t, dir, "a.delta", "r q", "NUCMER", manyQueriesBody(nQueries, int(perQuery)))

	var first *multiset.Digest
	for _, threads := range []int{1, 3, 8} {
		for _, chunk := range []int64{1 << 10, 4 << 10, 1 << 20} {
			d, err := multiset.ComputeDigest(ctx, []string{p}, multiset.WithPerQuery(true),
				multiset.WithMaxContigs(maxContigs), multiset.WithThreads(threads), multiset.WithChunkSize(chunk))
			if err != nil {
				t.Fatal(err)
			}
			checkCappedPerQuery(t, fmt.Sprintf("threads=%d chunk=%d", threads, chunk), d, maxContigs, perQuery)
			if first == nil {
				first = d
				continue
			}
			if d.PerQueryLevel != first.PerQueryLevel || !maps.Equal(d.PerQuery, first.PerQuery) {
				t.Fatalf("threads=%d chunk=%d: per-query summary depends on scheduling", threads, chunk)
			}
		}
	}

}

func TestMaxContigsCompare(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	const nQueries, maxContigs = 2000, 100
	const perQuery uint64 = 3
	p := writeDeltaFile(t, dir, "a.delta", "r q", "NUCMER", manyQueriesBody(nQueries, int(perQuery)))
	first, err := multiset.ComputeDigest(ctx, []string{p}, multiset.WithPerQuery(true),
		multiset.WithMaxContigs(maxContigs), multiset.WithThreads(4), multiset.WithChunkSize(4<<10))
	if err != nil {
		t.Fatal(err)
	}
	checkCappedPerQuery(t, "capped", first, maxContigs, perQuery)

	// A capped digest compared against an uncapped one reports only real
	// differences, at the capped digest's sampling level.
	full, err := multiset.ComputeDigest(ctx, []string{p}, multiset.WithPerQuery(true))
	if err != nil {
		t.Fatal(err)
	}
	modified := writeDeltaFile(t, dir, "b.delta", "r q", "NUCMER", manyQueriesBody(nQueries, int(perQuery)-1))
	res, err := multiset.Compare(ctx, multiset.DigestSource(first), multiset.FileSource(modified))
	if err != nil {
		t.Fatal(err)
	}
	if res.Match || res.PerQueryLevel != first.PerQueryLevel || len(res.ContigDiffs) != len(first.PerQuery) {
		t.Fatalf("got %d contig diffs at level %d, want %d at level %d",
			len(res.ContigDiffs), res.PerQueryLevel, len(first.PerQuery), first.PerQueryLevel)
	}
	for _, cd := range res.ContigDiffs {
		if cd.Kind != multiset.ContigCountMismatch || cd.CountLeft != perQuery || cd.CountRight != perQuery-1 {
			t.Fatalf("unexpected contig diff %+v", cd)
		}
	}
	res, err = multiset.Compare(ctx, multiset.DigestSource(first), multiset.DigestSource(full))
	if err != nil {
		t.Fatal(err)
	}
	if !res.Match {
		t.Fatalf("capped and uncapped digests of the same data should match:\n%s", res.String())
	}
}

func TestReadDigestValidation(t *testing.T) {
	ctx := t.Context()
	p := writeDeltaFile(t, t.TempDir(), "a.delta", "r q", "NUCMER", testDeltaBody)
	d, err := multiset.ComputeDigest(ctx, []string{p}, multiset.WithBuckets(4))
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	if err := multiset.WriteDigest(&buf, d); err != nil {
		t.Fatal(err)
	}
	valid := buf.String()
	for _, tc := range []struct{ name, from, to, want string }{
		{"version", `"version": 1`, `"version": 2`, "unsupported digest version"},
		{"hash", `"hash": "blake3-256-lthash4x64"`, `"hash": "sha256"`, "unsupported digest hash"},
		{"buckets", `"num_buckets": 4`, `"num_buckets": 3`, "invalid num_buckets"},
		{"bucket_count", `"num_buckets": 4`, `"num_buckets": 8`, "invalid buckets_b64"},
		{"sum_hex", `"sum_hex": "`, `"sum_hex": "zz`, "invalid sum_hex"},
		{"xor_hex", `"xor_hex": "`, `"xor_hex": "00`, "invalid xor_hex"},
		{"level", `"num_buckets": 4`, `"num_buckets": 4, "per_query_level": 64`, "invalid per_query_level"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			bad := strings.Replace(valid, tc.from, tc.to, 1)
			if bad == valid {
				t.Fatalf("substitution %q not found", tc.from)
			}
			if _, err := multiset.ReadDigest(strings.NewReader(bad)); err == nil || !strings.Contains(err.Error(), tc.want) {
				t.Fatalf("got %v, want %q", err, tc.want)
			}
		})
	}
}

func TestCancellation(t *testing.T) {
	p := writeDeltaFile(t, t.TempDir(), "a.delta", "r q", "NUCMER", manyQueriesBody(200, 2))
	ctx, cancel := context.WithCancel(t.Context())
	cancel()
	if _, err := multiset.ComputeDigest(ctx, []string{p}, multiset.WithChunkSize(256)); !errors.Is(err, context.Canceled) {
		t.Fatalf("got %v, want context.Canceled", err)
	}
}

func TestCanonicalWithoutCRLFNormalization(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	bodyA := ">ref1 qry1 10000 5000\r\n1 150 1 151 3 3 0\r\n-5\r\n0\r\n500 599 450 351 2 2 0\r\n0\r\n"
	bodyB := ">ref1 qry1 10000 5000\r\n500 599 450 351 2 2 0\r\n0\r\n1 150 1 151 3 3 0\r\n-5\r\n0\r\n"
	a := writeDeltaFile(t, dir, "a.delta", "r q", "NUCMER", bodyA)
	b := writeDeltaFile(t, dir, "b.delta", "r q", "NUCMER", bodyB)
	res, err := multiset.Compare(ctx, multiset.FileSource(a), multiset.FileSource(b), multiset.WithCanonicalAlignments(true))
	if err != nil {
		t.Fatal(err)
	}
	if !res.Match {
		t.Fatalf("canonical hashing should split CRLF blocks at \"0\\r\":\n%s", res.String())
	}
}
