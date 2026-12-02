// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bytes"
	"compress/gzip"
	"context"
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

const testFASTAData = "" +
	">chr1 human chr1\n" +
	"acgtACGT\n" +
	"GGCC\n" +
	">chr2 short\n" +
	"ATGC\n" +
	">contig3 with_ns\n" +
	"NNNNACGT\n"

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

func writeTestFile(t *testing.T, dir, name, content string, gz bool) string {
	t.Helper()
	p := filepath.Join(dir, name)
	data := []byte(content)
	if gz {
		data = gzipBytes(t, content)
	}
	if err := os.WriteFile(p, data, 0o600); err != nil {
		t.Fatal(err)
	}
	return p
}

func TestFilterCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.fa", testFASTAData, false)
	gzPath := writeTestFile(t, dir, "in.fa.gz", testFASTAData, true)
	outPath := filepath.Join(dir, "out.fa")

	// Filter from file to output file with --uppercase and --width=4.
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "filter",
		"--expr=len=>=8 && n-count=0", "--uppercase", "--width=4", "--output="+outPath, inPath); err != nil {
		t.Fatalf("filter failed: %v (stderr: %s)", err, errOut.String())
	}
	got, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	want := ">chr1 human chr1\nACGT\nACGT\nGGCC\n"
	if string(got) != want {
		t.Fatalf("got:\n%q\nwant:\n%q", got, want)
	}

	// Self-overwrite must be refused and input preserved.
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "filter", "--expr=len=>0", "--output="+inPath, inPath); err == nil {
		t.Fatal("expected error when --output equals input file")
	}
	orig, err := os.ReadFile(inPath)
	if err != nil || string(orig) != testFASTAData {
		t.Fatal("input file was modified on refused self-overwrite")
	}

	// Filter --count from gzipped file and gzipped stdin.
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "filter", "--expr=len=>=8", "--count", gzPath); err != nil {
		t.Fatalf("filter --count failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got count %q, want 2", out.String())
	}

	out.Reset()
	if err := createCLI(bytes.NewReader(gzipBytes(t, testFASTAData)), &out, &errOut).DispatchWithArgs(ctx, "fasta", "filter", "--expr=len=>=8", "--count"); err != nil {
		t.Fatalf("filter gzipped stdin failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got stdin count %q, want 2", out.String())
	}
}

func TestFilterCLIErrors(t *testing.T) {
	ctx := context.Background()
	for _, args := range [][]string{
		{"filter"},
		{"filter", "--expr=   "},
		{"filter", "--expr=len=>0", "--width=-1"},
		{"filter", "--expr=bogus=1"},
		{"filter", "--expr=len=>0", "--alphabet=dna"},
	} {
		input := testFASTAData
		if len(args) == 3 && args[2] == "--alphabet=dna" {
			input = ">bad\nACGU\n"
		}
		var out, errOut bytes.Buffer
		if err := createCLI(strings.NewReader(input), &out, &errOut).DispatchWithArgs(ctx, "fasta", args...); err == nil {
			t.Errorf("expected error for args %v", args)
		}
	}
}

func TestFilterToStatsPipeline(t *testing.T) {
	ctx := context.Background()
	var filtered, statsOut, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(testFASTAData), &filtered, &errOut).DispatchWithArgs(ctx, "fasta", "filter", "--expr=n-count=0"); err != nil {
		t.Fatalf("filter failed: %v", err)
	}
	if err := createCLI(&filtered, &statsOut, &errOut).DispatchWithArgs(ctx, "fasta", "stats"); err != nil {
		t.Fatalf("stats failed: %v", err)
	}
	if !strings.Contains(statsOut.String(), "records: 2") || !strings.Contains(statsOut.String(), "N50=12") {
		t.Fatalf("unexpected stats output:\n%s", statsOut.String())
	}
}

func TestStatsCLI(t *testing.T) {
	ctx := context.Background()
	var out, errOut bytes.Buffer

	if err := createCLI(strings.NewReader(testFASTAData), &out, &errOut).DispatchWithArgs(ctx, "fasta", "stats", "--expr=n-count=0"); err != nil {
		t.Fatalf("stats text failed: %v", err)
	}
	if !strings.Contains(out.String(), "records: 2 (filtered out: 1)") {
		t.Fatalf("unexpected text stats:\n%s", out.String())
	}

	out.Reset()
	if err := createCLI(strings.NewReader(testFASTAData), &out, &errOut).DispatchWithArgs(ctx, "fasta", "stats", "--format=json", "--alphabet=dna"); err != nil {
		t.Fatalf("stats json failed: %v", err)
	}
	var parsed struct {
		Records int64   `json:"records"`
		N50     int64   `json:"n50"`
		GC      float64 `json:"gc_content"`
	}
	if err := json.Unmarshal(out.Bytes(), &parsed); err != nil {
		t.Fatalf("invalid json: %v\n%s", err, out.String())
	}
	if parsed.Records != 3 || parsed.N50 != 12 || parsed.GC == 0 {
		t.Fatalf("unexpected json stats: %+v", parsed)
	}
}

func TestOperandsCLI(t *testing.T) {
	ctx := context.Background()
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "operands"); err != nil {
		t.Fatalf("operands failed: %v", err)
	}
	for _, want := range []string{"id=", "seq-re=", "len=", "gc="} {
		if !strings.Contains(out.String(), want) {
			t.Fatalf("missing %q in operands output:\n%s", want, out.String())
		}
	}
}
