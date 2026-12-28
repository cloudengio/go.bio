// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bytes"
	"compress/gzip"
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/compare"
	"cloudeng.io/bio/formats/delta"
	"cloudeng.io/bio/formats/delta/multiset"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

const testDeltaData = `ref.fa qry.fa
NUCMER
>ref1 qry1 1000 500
1 200 1 201 3 3 0
-50
0
500 599 450 351 2 2 0
10
-10
0
>ref2 qry1 2000 500
1 200 101 300 5 5 0
0
`

func writeTestFile(t *testing.T, dir, name, content string, gz bool) string {
	t.Helper()
	p := filepath.Join(dir, name)
	if !gz {
		if err := os.WriteFile(p, []byte(content), 0o600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	var buf bytes.Buffer
	gw := gzip.NewWriter(&buf)
	if _, err := gw.Write([]byte(content)); err != nil {
		t.Fatal(err)
	}
	if err := gw.Close(); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(p, buf.Bytes(), 0o600); err != nil {
		t.Fatal(err)
	}
	return p
}

func TestFilterCLI(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.delta", testDeltaData, false)
	gzPath := writeTestFile(t, dir, "in.delta.gz", testDeltaData, true)
	outPath := filepath.Join(dir, "out.delta")

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "filter", "--expr=rname=ref1 && strand=+", "--output="+outPath, inPath); err != nil {
		t.Fatalf("filter failed: %v (stderr: %s)", err, errOut.String())
	}
	gotBytes, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	want := "ref.fa qry.fa\nNUCMER\n>ref1 qry1 1000 500\n1 200 1 201 3 3 0\n-50\n0\n"
	if string(gotBytes) != want {
		t.Fatalf("filtered delta mismatch:\n got:\n%s\nwant:\n%s", gotBytes, want)
	}

	// Count matching records from gzipped input.
	out.Reset()
	errOut.Reset()
	cli = createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "filter", "--expr=rname=ref1", "--count", gzPath); err != nil {
		t.Fatalf("filter --count failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got count %q, want 2", out.String())
	}

	// Missing --expr fails cleanly.
	out.Reset()
	cli = createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "filter", inPath); err == nil {
		t.Fatal("expected error when --expr omitted")
	}

	// Operands lists available operands.
	out.Reset()
	cli = createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "operands"); err != nil {
		t.Fatalf("operands failed: %v", err)
	}
	if !strings.Contains(out.String(), "rname=") || !strings.Contains(out.String(), "errors=") {
		t.Fatalf("unexpected operands output:\n%s", out.String())
	}
}

func TestToPAFCLI(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.delta", testDeltaData, false)

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "topaf", "--expr=strand=-", inPath); err != nil {
		t.Fatalf("topaf failed: %v (stderr: %s)", err, errOut.String())
	}
	want := "qry1\t500\t350\t450\t-\tref1\t1000\t499\t599\t99\t101\t0\tNM:i:2\tcg:Z:9M1D9M1I81M\n"
	if out.String() != want {
		t.Fatalf("topaf output mismatch:\n got: %q\nwant: %q", out.String(), want)
	}

	out.Reset()
	cli = createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "topaf", "--cigar=false", "--expr=rname=ref2", inPath); err != nil {
		t.Fatalf("topaf --cigar=false failed: %v", err)
	}
	wantNoCG := "qry1\t500\t100\t300\t+\tref2\t2000\t0\t200\t195\t200\t0\tNM:i:5\n"
	if out.String() != wantNoCG {
		t.Fatalf("topaf --cigar=false mismatch:\n got: %q\nwant: %q", out.String(), wantNoCG)
	}
}

func TestStatsCLI(t *testing.T) {
	ctx := t.Context()
	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(testDeltaData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "stats", "--format=json"); err != nil {
		t.Fatalf("stats failed: %v (stderr: %s)", err, errOut.String())
	}
	var payload struct {
		delta.Stats
		MeanIdentity float64 `json:"mean_identity"`
	}
	if err := json.Unmarshal(out.Bytes(), &payload); err != nil {
		t.Fatalf("unmarshal stats JSON: %v", err)
	}
	if payload.Records != 3 || payload.Forward != 2 || payload.Reverse != 1 || payload.TotalErrors != 10 {
		t.Fatalf("unexpected stats payload: %+v", payload)
	}

	out.Reset()
	cli = createCLI(strings.NewReader(testDeltaData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "stats"); err != nil {
		t.Fatalf("stats text failed: %v", err)
	}
	if !strings.Contains(out.String(), "records: 3") || !strings.Contains(out.String(), "errors: total=10") {
		t.Fatalf("unexpected text stats:\n%s", out.String())
	}
}

func TestANICLI(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.delta", testDeltaData, false)

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "ani", "--format=json", "--scoring=mummer", inPath); err != nil {
		t.Fatalf("ani failed: %v (stderr: %s)", err, errOut.String())
	}
	var results []pafani.Result
	if err := json.Unmarshal(out.Bytes(), &results); err != nil {
		t.Fatalf("unmarshal ani JSON: %v", err)
	}
	if len(results) == 0 {
		t.Fatal("expected non-empty ANI results")
	}

	// Verify --fasta self-diagonals and TSV output.
	lenPath := writeTestFile(t, dir, "seqs.len", "ref1\t1000\nref2\t2000\nqry1\t500\n", false)
	out.Reset()
	cli = createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "ani", "--fasta="+lenPath, "--min-coverage=0.4", inPath); err != nil {
		t.Fatalf("ani tsv failed: %v", err)
	}
	text := out.String()
	if !strings.HasPrefix(text, pafani.TSVHeader) || !strings.Contains(text, "qry1\tqry1\t1.0000") {
		t.Fatalf("unexpected TSV output:\n%s", text)
	}
}

func TestCompareCLI(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	deltaPath := writeTestFile(t, dir, "a.delta", testDeltaData, false)
	pafPath := writeTestFile(t, dir, "b.paf", "qry1\t500\t0\t200\t+\tref1\t1000\t0\t200\t197\t201\t60\n", false)

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "delta", "compare", "--format=json", "--shards=4", deltaPath, pafPath); err != nil {
		t.Fatalf("delta compare failed: %v (stderr: %s)", err, errOut.String())
	}
	var res compare.AlignResult
	if err := json.Unmarshal(out.Bytes(), &res); err != nil {
		t.Fatalf("unmarshal delta compare json: %v", err)
	}
	if res.FormatA != compare.AlignFormatDelta || res.FormatB != compare.AlignFormatPAF || res.SharedPairs != 1 || res.OnlyAPairs != 1 {
		t.Fatalf("unexpected delta compare result: %+v", res)
	}
}

func TestMultisetCLI(t *testing.T) {
	ctx := t.Context()
	dir := t.TempDir()
	aPath := writeTestFile(t, dir, "a.delta", testDeltaData, false)
	bPath := writeTestFile(t, dir, "b.delta", testDeltaData, false)
	digestPath := filepath.Join(dir, "a.digest.json")

	// 1. digest command.
	var out, errOut bytes.Buffer
	cli := createCLIWithExit(strings.NewReader(""), &out, &errOut, func(int) { t.Fatal("unexpected exit") })
	if err := cli.DispatchWithArgs(ctx, "delta", "multiset", "digest", "--per-query", "--output="+digestPath, aPath); err != nil {
		t.Fatalf("multiset digest failed: %v (stderr: %s)", err, errOut.String())
	}

	// 2. compare --left-digest vs matching file -> exit 0 (no exit call).
	out.Reset()
	errOut.Reset()
	exitCode := 0
	cli = createCLIWithExit(strings.NewReader(""), &out, &errOut, func(c int) { exitCode = c })
	if err := cli.DispatchWithArgs(ctx, "delta", "multiset", "compare", "--left-digest="+digestPath, "--right="+bPath, "--per-query"); err != nil {
		t.Fatalf("multiset compare match failed: %v", err)
	}
	if exitCode != 0 || !strings.Contains(out.String(), "status: MATCH") {
		t.Fatalf("expected exitCode=0 and MATCH, got code=%d out=%s", exitCode, out.String())
	}

	// 3. compare mismatch -> exit 1 + JSON diff report.
	modData := strings.Replace(testDeltaData, "1 200 101 300 5 5 0", "1 200 101 300 6 6 0", 1)
	modPath := writeTestFile(t, dir, "mod.delta", modData, false)
	out.Reset()
	errOut.Reset()
	exitCode = 0
	cli = createCLIWithExit(strings.NewReader(""), &out, &errOut, func(c int) { exitCode = c })
	if err := cli.DispatchWithArgs(ctx, "delta", "multiset", "compare",
		"--left="+aPath, "--right="+modPath, "--per-query", "--diff-buckets=1", "--format=json",
	); err != nil {
		t.Fatalf("multiset compare diff failed: %v", err)
	}
	if exitCode != 1 {
		t.Fatalf("expected exitCode=1 on mismatch, got %d", exitCode)
	}
	var cmpRes multiset.CompareResult
	if err := json.Unmarshal(out.Bytes(), &cmpRes); err != nil {
		t.Fatalf("unmarshal multiset compare json: %v", err)
	}
	if cmpRes.Match || len(cmpRes.RecordDiffs) != 1 || cmpRes.RecordDiffs[0].Kind != multiset.DiffBody {
		t.Fatalf("unexpected multiset compare json: %+v", cmpRes)
	}

	// 4. compare error (missing file) -> exit 2.
	out.Reset()
	errOut.Reset()
	exitCode = 0
	cli = createCLIWithExit(strings.NewReader(""), &out, &errOut, func(c int) { exitCode = c })
	_ = cli.DispatchWithArgs(ctx, "delta", "multiset", "compare", "--left="+filepath.Join(dir, "missing.delta"), "--right="+bPath)
	if exitCode != 2 {
		t.Fatalf("expected exitCode=2 on error, got %d (stderr: %s)", exitCode, errOut.String())
	}
}
