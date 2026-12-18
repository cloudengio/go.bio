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

	"cloudeng.io/bio/formats/compare"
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
	// The header and matching lines are written unchanged.
	if want := "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\nref1.fa\tq1.fa\t98.5\t90.0\t92.0\n"; string(got) != want {
		t.Fatalf("unexpected filter output:\n%s\nwant:\n%s", got, want)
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
	if err := cli.DispatchWithArgs(ctx, "ani", "stats", "--format=json"); err != nil {
		t.Fatalf("stats json failed: %v", err)
	}
	var parsed struct {
		Records int64 `json:"records"`
		ANI     struct {
			Mean float64 `json:"mean"`
		} `json:"ani"`
	}
	if err := json.Unmarshal(out.Bytes(), &parsed); err != nil {
		t.Fatalf("invalid json: %v\n%s", err, out.String())
	}
	if parsed.Records != 3 || parsed.ANI.Mean == 0 {
		t.Fatalf("unexpected json stats: %+v", parsed)
	}
}

func TestFilterFormats(t *testing.T) {
	ctx := context.Background()
	run := func(in string, args ...string) (string, error) {
		var out, errOut bytes.Buffer
		err := createCLI(strings.NewReader(in), &out, &errOut).DispatchWithArgs(ctx, "ani", append([]string{"filter"}, args...)...)
		return out.String(), err
	}

	// Comments and the header are preserved; mash column order is kept.
	mash := "# mash dist\nref1.fa\tq1.fa\t0.02\t1e-50\t800/1000\nref2.fa\tq1.fa\t0.20\t0.01\t100/1000\n"
	got, err := run(mash, "--expr=ani=>95")
	if err != nil {
		t.Fatal(err)
	}
	if want := "# mash dist\nref1.fa\tq1.fa\t0.02\t1e-50\t800/1000\n"; got != want {
		t.Fatalf("got %q, want %q", got, want)
	}

	// The header is written even if no records match.
	if got, err = run(testSkaniData, "--expr=ani=>100"); err != nil || got != "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n" {
		t.Fatalf("got %q, %v", got, err)
	}

	// --normalize writes a fixed 5-column table that reads back as BLAST.
	got, err = run(mash, "--expr=ani=>0", "--normalize")
	if err != nil {
		t.Fatal(err)
	}
	if want := normalizedHeader + "q1.fa\tref1.fa\t98.0000\tNA\tNA\nq1.fa\tref2.fa\t80.0000\tNA\tNA\n"; got != want {
		t.Fatalf("got %q, want %q", got, want)
	}
	var statsOut, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(got), &statsOut, &errOut).DispatchWithArgs(ctx, "ani", "stats"); err != nil {
		t.Fatalf("stats on normalized output: %v", err)
	}
	if !strings.Contains(statsOut.String(), "records: 2") || !strings.Contains(statsOut.String(), "af_query: n/a") {
		t.Fatalf("unexpected stats:\n%s", statsOut.String())
	}

	// Ambiguous input requires --input-format.
	ambiguous := "q1\tr1\t98.5\t90\t92\n"
	if _, err := run(ambiguous, "--expr=ani=>0"); err == nil {
		t.Fatal("expected an error for ambiguous input")
	}
	if got, err := run(ambiguous, "--expr=af-ref=92", "--input-format=blast"); err != nil || got != ambiguous {
		t.Fatalf("got %q, %v", got, err)
	}
	if _, err := run(ambiguous, "--expr=ani=>0", "--input-format=nope"); err == nil {
		t.Fatal("expected an error for an unknown input format")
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

func TestCompareCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	aPath := writeTestFile(t, dir, "a.tsv", "reference\tquery\tC\tI_local\tI_global\nref1\tq1\t0.80\t0.98\t0.784\nref2\tq1\t0.50\t0.90\t0.45\n", false)
	bPath := writeTestFile(t, dir, "b.tsv.gz", "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\nref1\tq1\t98.0\t80.0\t80.0\nref3\tq3\t99.0\t95.0\t95.0\n", true)
	pairsPath := filepath.Join(dir, "pairs.tsv")

	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(""), &out, &errOut)
	if err := cli.DispatchWithArgs(ctx, "ani", "compare", "--format=json", "--shards=4", "--pairs-out="+pairsPath, aPath, bPath); err != nil {
		t.Fatalf("ani compare failed: %v (stderr: %s)", err, errOut.String())
	}
	var res compare.ANIResult
	if err := json.Unmarshal(out.Bytes(), &res); err != nil {
		t.Fatalf("unmarshal compare json: %v\nraw:\n%s", err, out.String())
	}
	if res.SharedPairs != 1 || res.OnlyAPairs != 1 || res.OnlyBPairs != 1 {
		t.Fatalf("unexpected ANI compare result: %+v", res)
	}
	pairsBytes, err := os.ReadFile(pairsPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(string(pairsBytes), "reference\tquery\t") || !strings.Contains(string(pairsBytes), "ref1\tq1\ttrue\ttrue") {
		t.Fatalf("unexpected pairs TSV:\n%s", pairsBytes)
	}
}
