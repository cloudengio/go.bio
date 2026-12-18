// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bytes"
	"compress/gzip"
	"context"
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/bio/formats/compare"
	"cloudeng.io/bio/formats/fasta/index"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

const testPAFData = "" +
	"read1\t1000\t10\t990\t+\tchr1\t500000\t100\t1080\t950\t980\t60\ttp:A:P\tNM:i:5\n" +
	"read2\t500\t0\t500\t-\tchr2\t300000\t2000\t2500\t490\t500\t20\ttp:A:S\tNM:i:10\n" +
	"read3\t250\t5\t245\t+\tchr1\t500000\t5000\t5240\t230\t240\t0\n"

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
	ctx := context.Background()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.paf", testPAFData, false)
	gzPath := writeTestFile(t, dir, "in.paf.gz", testPAFData, true)
	outPath := filepath.Join(dir, "out.paf")

	// Filter from file to output file.
	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter", "--expr=tname=chr1 && mapq=>=30", "--output="+outPath, inPath); err != nil {
		t.Fatalf("filter failed: %v (stderr: %s)", err, errOut.String())
	}
	gotBytes, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(string(gotBytes), "read1\t") || strings.Contains(string(gotBytes), "read3") {
		t.Fatalf("unexpected filtered output:\n%s", gotBytes)
	}

	// Filter --count from gzipped file.
	out.Reset()
	errOut.Reset()
	cli = createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter", "--expr=tname=chr1", "--count", gzPath); err != nil {
		t.Fatalf("filter --count failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got count %q, want 2", out.String())
	}

	// Filter from stdin with --skip-tags.
	out.Reset()
	cli = createCLI(strings.NewReader(testPAFData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter", "--expr=qname=read1", "--skip-tags"); err != nil {
		t.Fatalf("filter stdin failed: %v", err)
	}
	if strings.Contains(out.String(), "tp:A:P") {
		t.Fatalf("expected tags to be omitted with --skip-tags, got %q", out.String())
	}

	// Missing --expr returns error.
	cli = createCLI(strings.NewReader(testPAFData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter"); err == nil {
		t.Fatal("expected error when --expr is missing")
	}
}

func TestStatsCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.paf", testPAFData, false)

	// Text output with --mapq threshold and --expr filter.
	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "stats", "--expr=tname=chr1", "--mapq=30", inPath); err != nil {
		t.Fatalf("stats text failed: %v", err)
	}
	textOut := out.String()
	if !strings.Contains(textOut, "records: 2 (filtered out: 1)") {
		t.Fatalf("unexpected text stats:\n%s", textOut)
	}
	if !strings.Contains(textOut, "mapq >= 30: 1, mapq < 30: 1") {
		t.Fatalf("expected mapq threshold line in:\n%s", textOut)
	}

	// JSON output from stdin.
	out.Reset()
	cli = createCLI(strings.NewReader(testPAFData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "stats", "--format=json", "--mapq=20"); err != nil {
		t.Fatalf("stats json failed: %v", err)
	}
	var parsed struct {
		Records     int64  `json:"records"`
		MapQAtLeast *int64 `json:"mapq_at_least"`
		MapQBelow   *int64 `json:"mapq_below"`
	}
	if err := json.Unmarshal(out.Bytes(), &parsed); err != nil {
		t.Fatalf("invalid json output: %v\n%s", err, out.String())
	}
	if parsed.Records != 3 || parsed.MapQAtLeast == nil || *parsed.MapQAtLeast != 2 || parsed.MapQBelow == nil || *parsed.MapQBelow != 1 {
		t.Fatalf("unexpected json stats: %+v", parsed)
	}

	// Invalid --mapq returns error.
	cli = createCLI(strings.NewReader(testPAFData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "stats", "--mapq=300"); err == nil {
		t.Fatal("expected error for --mapq=300")
	}
}

func TestOperandsCLI(t *testing.T) {
	ctx := context.Background()
	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "operands"); err != nil {
		t.Fatalf("operands failed: %v", err)
	}
	if !strings.Contains(out.String(), "mapq=") || !strings.Contains(out.String(), "identity=") {
		t.Fatalf("unexpected operands output:\n%s", out.String())
	}
}

func gzipBytes(t *testing.T, content string) []byte {
	t.Helper()
	var buf bytes.Buffer
	gw := gzip.NewWriter(&buf)
	if _, err := gw.Write([]byte(content)); err != nil {
		t.Fatal(err)
	}
	if err := gw.Close(); err != nil {
		t.Fatal(err)
	}
	return buf.Bytes()
}

func TestFilterCLIErrors(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.paf", testPAFData, false)
	badGz := writeTestFile(t, dir, "bad.paf.gz", "\x1f\x8bnot really gzip", false)

	for _, tc := range []struct {
		name string
		args []string
		want string
	}{
		{"blank expr", []string{"--expr= "}, "--expr is required"},
		{"invalid expr", []string{"--expr=bogus=1"}, "bogus"},
		{"skip-tags with tag operand", []string{"--skip-tags", "--expr=tag=tp:P"}, "--skip-tags cannot be used"},
		{"skip-tags with has-tag operand", []string{"--skip-tags", "--expr=has-tag=NM"}, "--skip-tags cannot be used"},
		{"missing input", []string{"--expr=mapq=0", filepath.Join(dir, "nope.paf")}, "nope.paf"},
		{"corrupt gzip", []string{"--expr=mapq=0", badGz}, "bad.paf.gz"},
		{"output is input", []string{"--expr=mapq=0", "--output=" + inPath, inPath}, "same file"},
	} {
		var out, errOut bytes.Buffer
		cli := createCLI(strings.NewReader(testPAFData), &out, &errOut)
		err := cli.DispatchWithArgs(ctx, "paf", append([]string{"filter"}, tc.args...)...)
		if err == nil || !strings.Contains(err.Error(), tc.want) {
			t.Errorf("%s: got error %v, want one containing %q", tc.name, err, tc.want)
		}
	}

	// The input must be untouched after the rejected same-file invocation.
	got, err := os.ReadFile(inPath)
	if err != nil {
		t.Fatal(err)
	}
	if string(got) != testPAFData {
		t.Fatalf("input file was modified:\n%s", got)
	}
}

func TestFilterCLIGzipStdinAndNoPartialOutput(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()

	// Gzip is detected on stdin from its magic number.
	var out, errOut bytes.Buffer
	cli := createCLI(bytes.NewReader(gzipBytes(t, testPAFData)), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter", "--expr=tname=chr1", "--count"); err != nil {
		t.Fatalf("gzip stdin: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("gzip stdin count = %q, want 2", out.String())
	}

	// --count with a tag operand still parses tags.
	out.Reset()
	cli = createCLI(strings.NewReader(testPAFData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter", "--expr=tag=NM:>=5", "--count"); err != nil {
		t.Fatal(err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("tag count = %q, want 2", out.String())
	}

	// A parse error must not leave a partial output file, nor replace an
	// existing one.
	outPath := filepath.Join(dir, "out.paf")
	if err := os.WriteFile(outPath, []byte("previous\n"), 0o600); err != nil {
		t.Fatal(err)
	}
	bad := testPAFData + "malformed line\n"
	cli = createCLI(strings.NewReader(bad), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "filter", "--expr=mapq=>=0", "--output="+outPath); err == nil {
		t.Fatal("expected parse error")
	}
	got, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	if string(got) != "previous\n" {
		t.Fatalf("output file replaced on error: %q", got)
	}
	entries, err := os.ReadDir(dir)
	if err != nil {
		t.Fatal(err)
	}
	if len(entries) != 1 {
		t.Fatalf("temporary files left behind: %v", entries)
	}
}

func TestStatsCLIOutputAndJSONKeys(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	outPath := filepath.Join(dir, "stats.json")

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(testPAFData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "stats", "--format=json", "--output="+outPath); err != nil {
		t.Fatalf("stats --output: %v", err)
	}
	if out.Len() != 0 {
		t.Fatalf("unexpected stdout with --output: %q", out.String())
	}
	data, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	var parsed map[string]any
	if err := json.Unmarshal(data, &parsed); err != nil {
		t.Fatalf("invalid json: %v\n%s", err, data)
	}
	for _, key := range []string{"records", "primary", "min_mapq", "mapq_missing", "mean_mapq", "median_mapq", "mapq_histogram"} {
		if _, ok := parsed[key]; !ok {
			t.Errorf("missing json key %q in %s", key, data)
		}
	}
	if _, ok := parsed["Records"]; ok {
		t.Errorf("unexpected Go-cased key Records in %s", data)
	}
	if _, ok := parsed["mapq_threshold"]; ok {
		t.Errorf("unexpected mapq_threshold without --mapq in %s", data)
	}
	hist, ok := parsed["mapq_histogram"].(map[string]any)
	if !ok || len(hist) != 3 || hist["60"] != float64(1) {
		t.Errorf("unexpected sparse histogram %v", parsed["mapq_histogram"])
	}
}

func TestErrorMessage(t *testing.T) {
	if got := cliutil.ErrorMessage("paf", errors.New("paf: line 1: bad")); got != "paf: line 1: bad" {
		t.Errorf("got %q", got)
	}
	if got := cliutil.ErrorMessage("paf", errors.New("--expr is required")); got != "paf: --expr is required" {
		t.Errorf("got %q", got)
	}
}

func TestFilterCLIWithFASTAIndex(t *testing.T) {
	ctx := context.Background()
	idx, err := index.Build(ctx, strings.NewReader(">chr1\nACGT\n"), index.WithMode(index.ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	idxPath := filepath.Join(t.TempDir(), "targets.fidx")
	if err := idx.Save(idxPath); err != nil {
		t.Fatal(err)
	}

	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(testPAFData), &out, &errOut).DispatchWithArgs(ctx, "paf", "filter", "--expr=tname-in="+idxPath, "--count"); err != nil {
		t.Fatalf("paf filter with tname-in failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got count %q, want 2", out.String())
	}
}

func TestANICLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	pafPath := writeTestFile(t, dir, "align.paf.gz",
		"q1\t100\t0\t80\t+\tr1\t200\t0\t80\t72\t80\t60\tdv:f:0.05\n"+
			"q2\t100\t0\t50\t+\tr1\t200\t100\t150\t40\t50\t60\n", true)

	// Default TSV without --fasta: lengths come from PAF, no fabricated self-diagonals.
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "paf", "ani", pafPath); err != nil {
		t.Fatalf("paf ani failed: %v", err)
	}
	lines := strings.Split(strings.TrimSuffix(out.String(), "\n"), "\n")
	if len(lines) != 3 || lines[0] != "reference\tquery\tC\tI_local\tI_global" {
		t.Fatalf("unexpected header/lines: %q", out.String())
	}
	if lines[1] != "r1\tq1\t0.800000\t0.950000\t0.760000" {
		t.Fatalf("unexpected row 1: %q", lines[1])
	}

	// With --fasta (.fidx): unknown sequence q2 is dropped and missing self-diagonals added.
	idx, err := index.Build(ctx, strings.NewReader(">r1\n"+strings.Repeat("A", 200)+"\n>q1\n"+strings.Repeat("A", 100)+"\n"), index.WithMode(index.ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	fidxPath := filepath.Join(dir, "seqs.fidx")
	if err := idx.Save(fidxPath); err != nil {
		t.Fatal(err)
	}
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "paf", "ani", "--fasta="+fidxPath, "--threads=2", "--use-dv=false", pafPath); err != nil {
		t.Fatalf("paf ani --fasta failed: %v", err)
	}
	// Expect q1->q1 (1.0), r1->q1 (I_local=72/80=0.90 without use-dv), r1->r1 (1.0).
	got := out.String()
	for _, want := range []string{
		"q1\tq1\t1.000000\t1.000000\t1.000000",
		"r1\tq1\t0.800000\t0.900000\t0.720000",
		"r1\tr1\t1.000000\t1.000000\t1.000000",
	} {
		if !strings.Contains(got, want) {
			t.Fatalf("missing %q in:\n%s", want, got)
		}
	}
	if strings.Contains(got, "q2") {
		t.Fatalf("unexpected unknown sequence q2 in:\n%s", got)
	}
}

func TestANICLIFormatsAndErrors(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	inPAF := "q1\t100\t0\t100\t+\tr1\t200\t0\t100\t95\t100\t60\n"

	// --format=ani emits normalized records parseable by formats/ani.
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(inPAF), &out, &errOut).DispatchWithArgs(ctx, "paf", "ani", "--format=ani"); err != nil {
		t.Fatalf("paf ani --format=ani failed: %v", err)
	}
	sc := ani.NewScanner(strings.NewReader(out.String()), ani.WithFormat(ani.FormatMUMmer))
	defer func() { _ = sc.Close() }()
	if !sc.Scan(ctx) {
		t.Fatalf("expected ani record, err=%v (raw=%q)", sc.Err(), out.String())
	}
	rec := sc.Data()
	if rec.Query != "q1" || rec.Reference != "r1" || rec.ANI != 95.0 {
		t.Fatalf("unexpected parsed ani record: %+v", rec)
	}

	// --format=json output to file.
	jsonPath := filepath.Join(dir, "out.json")
	out.Reset()
	if err := createCLI(strings.NewReader(inPAF), &out, &errOut).DispatchWithArgs(ctx, "paf", "ani", "--format=json", "--output="+jsonPath); err != nil {
		t.Fatalf("paf ani --format=json failed: %v", err)
	}
	data, err := os.ReadFile(jsonPath)
	if err != nil {
		t.Fatal(err)
	}
	var parsed []pafani.Result
	if err := json.Unmarshal(data, &parsed); err != nil || len(parsed) != 1 || parsed[0].IdentityLocal != 0.95 {
		t.Fatalf("unexpected JSON output: err=%v data=%s", err, data)
	}

	// MUMmer scoring + ordered ties flags.
	out.Reset()
	if err := createCLI(strings.NewReader(inPAF), &out, &errOut).DispatchWithArgs(ctx, "paf", "ani", "--scoring=mummer", "--ties=ordered"); err != nil {
		t.Fatalf("paf ani --scoring=mummer --ties=ordered failed: %v", err)
	}
	if !strings.Contains(out.String(), "r1\tq1\t1.000000\t0.950000\t0.950000") {
		t.Fatalf("unexpected mummer TSV output: %q", out.String())
	}

	// Error cases: negative threads, invalid thresholds, output == fasta.
	faPath := writeTestFile(t, dir, "s.fa", ">q1\nACGT\n", false)
	for _, args := range [][]string{
		{"ani", "--threads=-1"},
		{"ani", "--min-coverage=2"},
		{"ani", "--min-coverage=NaN"},
		{"ani", "--fasta=" + faPath, "--output=" + faPath},
	} {
		if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "paf", args...); err == nil {
			t.Errorf("%v: expected an error", args)
		}
	}
}

func TestCompareCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	pafPath := writeTestFile(t, dir, "a.paf.gz", "q1\t500\t0\t200\t+\tref1\t1000\t0\t200\t198\t200\t60\n", true)
	deltaPath := writeTestFile(t, dir, "b.delta", "r.fa q.fa\nNUCMER\n>ref1 q1 1000 500\n1 200 1 200 2 2 0\n0\n", false)
	pairsPath := filepath.Join(dir, "pairs.tsv")

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "paf", "compare", "--format=json", "--shards=4", "--pairs-out="+pairsPath, pafPath, deltaPath); err != nil {
		t.Fatalf("paf compare failed: %v (stderr: %s)", err, errOut.String())
	}
	var res compare.AlignResult
	if err := json.Unmarshal(out.Bytes(), &res); err != nil {
		t.Fatalf("unmarshal paf compare json: %v\nraw:\n%s", err, out.String())
	}
	if res.FormatA != compare.AlignFormatPAF || res.FormatB != compare.AlignFormatDelta || res.SharedPairs != 1 || res.GlobalQueryJaccard != 1.0 {
		t.Fatalf("unexpected paf compare result: %+v", res)
	}
	pairsBytes, err := os.ReadFile(pairsPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(string(pairsBytes), "reference\tquery\t") || !strings.Contains(string(pairsBytes), "ref1\tq1\t") {
		t.Fatalf("unexpected pairs TSV:\n%s", pairsBytes)
	}
}
