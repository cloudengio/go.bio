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
	"cloudeng.io/bio/formats/fasta/index"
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
