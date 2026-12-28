// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package multiset_test

import (
	"bytes"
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
		wantContigKind string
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
