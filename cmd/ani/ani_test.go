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

const testSkaniData = "" +
	"Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n" +
	"ref1.fa\tq1.fa\t98.5\t90.0\t92.0\n" +
	"ref2.fa\tq1.fa\t84.0\t50.0\t55.0\n" +
	"q1.fa\tq1.fa\t100.0\t100.0\t100.0\n"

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
	inPath := writeTestFile(t, dir, "skani.tsv", testSkaniData, false)
	gzPath := writeTestFile(t, dir, "skani.tsv.gz", testSkaniData, true)
	outPath := filepath.Join(dir, "out.tsv")

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "ani", "filter", "--expr=ani=>=95 && self=false", "--output="+outPath, inPath); err != nil {
		t.Fatalf("filter failed: %v (stderr: %s)", err, errOut.String())
	}
	got, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(string(got), "q1.fa\tref1.fa\t98.5000") {
		t.Fatalf("unexpected filter output:\n%s", got)
	}

	// Self-overwrite must be refused and input preserved.
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "ani", "filter", "--expr=ani=>=95", "--output="+inPath, inPath); err == nil {
		t.Fatal("expected error when --output equals input file")
	}
	origBytes, err := os.ReadFile(inPath)
	if err != nil || string(origBytes) != testSkaniData {
		t.Fatalf("input file was modified on refused self-overwrite")
	}

	// Filter --count from gzipped file and gzipped stdin.
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "ani", "filter", "--expr=ani=>=95", "--count", gzPath); err != nil {
		t.Fatalf("filter --count failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got count %q, want 2", out.String())
	}
	out.Reset()
	if err := createCLI(bytes.NewReader(gzipBytes(t, testSkaniData)), &out, &errOut).DispatchWithArgs(ctx, "ani", "filter", "--expr=ani=>=95", "--count"); err != nil {
		t.Fatalf("filter gzipped stdin failed: %v", err)
	}
	if strings.TrimSpace(out.String()) != "2" {
		t.Fatalf("got stdin count %q, want 2", out.String())
	}

	// Missing or whitespace-only --expr must fail.
	for _, args := range [][]string{{"filter"}, {"filter", "--expr=   "}} {
		if err := createCLI(strings.NewReader(testSkaniData), &out, &errOut).DispatchWithArgs(ctx, "ani", args...); err == nil {
			t.Fatalf("expected error for args %v", args)
		}
	}
}

func TestFilterToStatsPipeline(t *testing.T) {
	ctx := context.Background()
	mashInput := "ref1.fa\tq1.fa\t0.02\t1e-50\t800/1000\nref2.fa\tq1.fa\t0.20\t0.01\t100/1000\n"
	for _, tc := range []struct {
		name string
		data string
		expr string
		want string
	}{
		{"skani", testSkaniData, "ani=>=95 && self=false", "records: 1"},
		{"mash", mashInput, "ani=>=95", "records: 1"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var filtered, statsOut, errOut bytes.Buffer
			if err := createCLI(strings.NewReader(tc.data), &filtered, &errOut).DispatchWithArgs(ctx, "ani", "filter", "--expr="+tc.expr); err != nil {
				t.Fatalf("filter failed: %v", err)
			}
			if err := createCLI(&filtered, &statsOut, &errOut).DispatchWithArgs(ctx, "ani", "stats"); err != nil {
				t.Fatalf("stats on filtered output failed: %v\nfiltered:\n%s", err, filtered.String())
			}
			if !strings.Contains(statsOut.String(), tc.want) {
				t.Fatalf("expected %q in stats output:\n%s", tc.want, statsOut.String())
			}
		})
	}
}

func TestStatsCLI(t *testing.T) {
	ctx := context.Background()
	var out, errOut bytes.Buffer

	cli := createCLI(strings.NewReader(testSkaniData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "ani", "stats", "--expr=self=false"); err != nil {
		t.Fatalf("stats text failed: %v", err)
	}
	if !strings.Contains(out.String(), "records: 2 (filtered out: 1)") {
		t.Fatalf("unexpected text stats:\n%s", out.String())
	}

	out.Reset()
	cli = createCLI(strings.NewReader(testSkaniData), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "ani", "stats", "--output-format=json"); err != nil {
		t.Fatalf("stats json failed: %v", err)
	}
	var parsed struct {
		Records int64   `json:"records"`
		MeanANI float64 `json:"mean_ani"`
	}
	if err := json.Unmarshal(out.Bytes(), &parsed); err != nil {
		t.Fatalf("invalid json: %v\n%s", err, out.String())
	}
	if parsed.Records != 3 || parsed.MeanANI == 0 {
		t.Fatalf("unexpected json stats: %+v", parsed)
	}
}

func TestOperandsCLI(t *testing.T) {
	ctx := context.Background()
	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "ani", "operands"); err != nil {
		t.Fatalf("operands failed: %v", err)
	}
	if !strings.Contains(out.String(), "ani=") || !strings.Contains(out.String(), "self=") {
		t.Fatalf("unexpected operands output:\n%s", out.String())
	}
}
