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
	for _, want := range []string{"id=", "id-in=", "seq-re=", "seq-in=", "len=", "gc="} {
		if !strings.Contains(out.String(), want) {
			t.Fatalf("missing %q in operands output:\n%s", want, out.String())
		}
	}
}

func TestIndexAndInteractiveLookupCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	faPath := writeTestFile(t, dir, "ref.fa.gz", ""+
		">chr1 human\nACGTACGTNNTTAAGGCC\n"+
		">chr2 mouse\nGGGGAAAATTTTCCCC\n", true)
	idxPath := filepath.Join(dir, "ref.fidx")

	// Build FM-index from gzipped FASTA.
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "index", "--sa-sample-rate=4", "--output="+idxPath, faPath); err != nil {
		t.Fatalf("fasta index failed: %v", err)
	}
	if !strings.Contains(out.String(), "indexed 2 sequences") {
		t.Fatalf("unexpected index output: %q", out.String())
	}

	// Interactive lookups via --seq, --id, --rc, --count, --locate.
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup",
		"--seq=ACGT", "--seq=GGCCTTAA", "--id=chr2", "--id=missing", "--rc", "--count", "--locate", idxPath); err != nil {
		t.Fatalf("fasta lookup interactive failed: %v", err)
	}
	got := out.String()
	for _, want := range []string{"ACGT\ttrue\tcount=2", "GGCCTTAA\ttrue\tcount=1\thits=chr1:10:-", "chr2\ttrue\tcount=1\n", "missing\tfalse\tcount=0"} {
		if !strings.Contains(got, want) {
			t.Fatalf("missing %q in interactive lookup output:\n%s", want, got)
		}
	}
}

func TestLookupFilesAndKmerCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	faPath := writeTestFile(t, dir, "ref.fa.gz", ""+
		">chr1 human\nACGTACGTNNTTAAGGCC\n"+
		">chr2 mouse\nGGGGAAAATTTTCCCC\n", true)
	idxPath := filepath.Join(dir, "ref.fidx")
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "index", "--sa-sample-rate=4", "--output="+idxPath, faPath); err != nil {
		t.Fatalf("fasta index failed: %v", err)
	}

	// Lookup from FASTA query file (gzipped) with JSON output.
	qPath := writeTestFile(t, dir, "queries.fa.gz", ">q1\nGGGGAAAA\n>q2\nZZZZ\n", true)
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", "--format=json", idxPath, qPath); err != nil {
		t.Fatalf("fasta lookup FASTA query file failed: %v", err)
	}
	var jsonRes []struct {
		Query string `json:"query"`
		Found bool   `json:"found"`
	}
	if err := json.Unmarshal(out.Bytes(), &jsonRes); err != nil {
		t.Fatalf("invalid json: %v\n%s", err, out.String())
	}
	if len(jsonRes) != 2 || !jsonRes[0].Found || jsonRes[1].Found {
		t.Fatalf("unexpected JSON lookup results: %+v", jsonRes)
	}

	// Lookup line-delimited queries from stdin (both sequences and --ids).
	out.Reset()
	if err := createCLI(strings.NewReader("ACGT\nNOPE\n"), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", idxPath); err != nil {
		t.Fatalf("fasta lookup stdin failed: %v", err)
	}
	if out.String() != "ACGT\ttrue\nNOPE\tfalse\n" {
		t.Fatalf("unexpected stdin lookup output: %q", out.String())
	}

	out.Reset()
	if err := createCLI(strings.NewReader("chr1\nchr3\n"), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", "--ids", idxPath); err != nil {
		t.Fatalf("fasta lookup --ids stdin failed: %v", err)
	}
	if out.String() != "chr1\ttrue\nchr3\tfalse\n" {
		t.Fatalf("unexpected stdin --ids output: %q", out.String())
	}

	// Build and query kmer index with --min-kmer-frac.
	kIdxPath := filepath.Join(dir, "kmer.fidx")
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "index", "--mode=kmer", "--k=4", "--output="+kIdxPath, faPath); err != nil {
		t.Fatalf("fasta index kmer failed: %v", err)
	}
	out.Reset()
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", "--seq=GGGGCCCC", "--min-kmer-frac=0.2", kIdxPath); err != nil {
		t.Fatalf("fasta lookup kmer failed: %v", err)
	}
	if !strings.Contains(out.String(), "GGGGCCCC\ttrue\tkmers=") {
		t.Fatalf("unexpected kmer lookup output: %q", out.String())
	}
}

func TestLookupStdinDashAndErrors(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	faPath := writeTestFile(t, dir, "ref.fa", ">chr1\nACGTACGT\n", false)
	idxPath := filepath.Join(dir, "ref.fidx")
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "index", "--output="+idxPath, faPath); err != nil {
		t.Fatalf("fasta index failed: %v", err)
	}

	// Explicit '-' query file reads from stdin.
	out.Reset()
	if err := createCLI(strings.NewReader("ACGT\n"), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", idxPath, "-"); err != nil {
		t.Fatalf("fasta lookup '-' failed: %v", err)
	}
	if out.String() != "ACGT\ttrue\n" {
		t.Fatalf("unexpected '-' lookup output: %q", out.String())
	}

	// Reject overwriting a query file via --output.
	qPath := writeTestFile(t, dir, "q.txt", "ACGT\n", false)
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", "--output="+qPath, idxPath, qPath); err == nil {
		t.Fatal("expected error when --output matches query file")
	}

	// Reject invalid --k=0 in kmer mode.
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "index", "--mode=kmer", "--k=0", "--output="+filepath.Join(dir, "bad.fidx"), faPath); err == nil {
		t.Fatal("expected error for --k=0")
	}
}

func runFasta(ctx context.Context, stdin string, args ...string) (string, error) {
	var out, errOut bytes.Buffer
	err := createCLI(strings.NewReader(stdin), &out, &errOut).DispatchWithArgs(ctx, "fasta", args...)
	return out.String(), err
}

// buildLookupIndexes builds fm, id, kmer and fm-without-SA-samples indexes
// of a 10-base poly-A reference.
func buildLookupIndexes(ctx context.Context, t *testing.T) (fm, id, kmer, noSA string) {
	t.Helper()
	dir := t.TempDir()
	faPath := writeTestFile(t, dir, "ref.fa", ">chr1\nAAAAAAAAAA\n", false)
	fm = filepath.Join(dir, "fm.fidx")
	id = filepath.Join(dir, "id.fidx")
	kmer = filepath.Join(dir, "kmer.fidx")
	noSA = filepath.Join(dir, "nosa.fidx")
	for _, args := range [][]string{
		{"--output=" + fm},
		{"--mode=id", "--output=" + id},
		{"--mode=kmer", "--k=4", "--output=" + kmer},
		{"--sa-sample-rate=0", "--output=" + noSA},
	} {
		if _, err := runFasta(ctx, "", append(append([]string{"index"}, args...), faPath)...); err != nil {
			t.Fatalf("index %v: %v", args, err)
		}
	}
	return
}

func TestLookupMaxHits(t *testing.T) {
	ctx := context.Background()
	fmPath, _, _, _ := buildLookupIndexes(ctx, t)
	// --max-hits bounds the locations reported and flags truncation.
	got, err := runFasta(ctx, "", "lookup", "--locate", "--max-hits=3", "--seq=A", fmPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(got, "A\ttrue\thits=chr1:") || strings.Count(got, ",") != 2 || !strings.HasSuffix(got, "\ttruncated\n") {
		t.Fatalf("unexpected --max-hits output: %q", got)
	}
	got, err = runFasta(ctx, "", "lookup", "--locate", "--max-hits=0", "--seq=AAAAAAAAA", fmPath)
	if err != nil || strings.Count(got, "chr1:") != 2 || strings.Contains(got, "truncated") {
		t.Fatalf("unexpected unlimited output: %q, %v", got, err)
	}
}

func TestLookupIndexChecks(t *testing.T) {
	ctx := context.Background()
	fmPath, idPath, kmerPath, noSAPath := buildLookupIndexes(ctx, t)
	// Combinations that would otherwise silently find nothing are errors.
	for _, tc := range [][]string{
		{"lookup", "--seq=AAAA", idPath},
		{"lookup", "--seq=AAAA", "--k=5", kmerPath},
		{"lookup", "--seq=AAAA", "--locate", kmerPath},
		{"lookup", "--seq=AAAA", "--locate", noSAPath},
		{"lookup", "--max-hits=-1", "--seq=AAAA", fmPath},
	} {
		if _, err := runFasta(ctx, "", tc...); err == nil {
			t.Errorf("%v: expected an error", tc)
		}
	}
	// ID queries against an ID-only index are fine, and --locate does not
	// apply to them.
	if got, err := runFasta(ctx, "chr1\n", "lookup", "--ids", idPath); err != nil || got != "chr1\ttrue\n" {
		t.Fatalf("id lookup: %q, %v", got, err)
	}
	if got, err := runFasta(ctx, "", "lookup", "--id=chr1", "--locate", idPath); err != nil || got != "chr1\ttrue\n" {
		t.Fatalf("id lookup with --locate: %q, %v", got, err)
	}
	// The index's own k-mer size may be given explicitly.
	if got, err := runFasta(ctx, "", "lookup", "--seq=AAAAA", "--k=4", kmerPath); err != nil || !strings.HasPrefix(got, "AAAAA\ttrue") {
		t.Fatalf("kmer lookup: %q, %v", got, err)
	}
}

func TestLookupStreamedJSON(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	faPath := writeTestFile(t, dir, "ref.fa", ">chr1\nACGTACGT\n", false)
	idxPath := filepath.Join(dir, "ref.fidx")
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(ctx, "fasta", "index", "--output="+idxPath, faPath); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		stdin string
		n     int
	}{{"", 0}, {"ACGT\n", 1}, {"ACGT\nTTTT\nCGTA\n", 3}} {
		out.Reset()
		if err := createCLI(strings.NewReader(tc.stdin), &out, &errOut).DispatchWithArgs(ctx, "fasta", "lookup", "--format=json", "--locate", idxPath); err != nil {
			t.Fatal(err)
		}
		var res []lookupResult
		if err := json.Unmarshal(out.Bytes(), &res); err != nil || len(res) != tc.n {
			t.Fatalf("%q: got %d results, err %v from:\n%s", tc.stdin, len(res), err, out.String())
		}
		if tc.n > 0 && (!res[0].Found || len(res[0].Locations) != 2) {
			t.Fatalf("unexpected first result: %+v", res[0])
		}
	}
}

func TestLookupOverwriteAndDetectionRegressions(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	faPath := writeTestFile(t, dir, "ref.fa", ">chr1 desc1\nGGGGAAAA\n>chr2 desc2\nTTTTTTTT\n", false)
	idxPath := filepath.Join(dir, "ref.fidx")
	if _, err := runFasta(ctx, "", "index", "--output="+idxPath, faPath); err != nil {
		t.Fatal(err)
	}
	origBytes, err := os.ReadFile(idxPath)
	if err != nil {
		t.Fatal(err)
	}

	// #1: output must not overwrite the loaded index file.
	if _, err := runFasta(ctx, "", "lookup", "--seq=GGGG", "--output="+idxPath, idxPath); err == nil {
		t.Fatal("expected error when --output matches loaded index file")
	}
	afterBytes, err := os.ReadFile(idxPath)
	if err != nil || !bytes.Equal(origBytes, afterBytes) {
		t.Fatal("index file was modified despite overwrite check")
	}

	// #5: --ids parses FASTA query records instead of treating header/seq lines as IDs.
	qFASTA := writeTestFile(t, dir, "ids.fa", ">chr1 extra\nZZZZ\n>missing\nGGGGAAAA\n", false)
	got, err := runFasta(ctx, "", "lookup", "--ids", idxPath, qFASTA)
	if err != nil || got != "chr1\ttrue\nmissing\tfalse\n" {
		t.Fatalf("--ids on FASTA file: %q, err=%v", got, err)
	}

	// #6: leading ';' or '#' comment lines do not prevent FASTA detection.
	commentFASTA := writeTestFile(t, dir, "commented.fa", "; lead comment\n# second comment\n>q1\nGGGG\nAAAA\n", false)
	got, err = runFasta(ctx, "", "lookup", idxPath, commentFASTA)
	if err != nil || got != "q1\ttrue\n" {
		t.Fatalf("comment-prefixed FASTA query file: %q, err=%v", got, err)
	}
}

func TestLookupRCStrandAndFilterWrapRegressions(t *testing.T) {
	ctx := context.Background()
	fmPath, _, _, _ := buildLookupIndexes(ctx, t)

	// #7: FM-index k-mer containment honors --rc instead of checking both strands unconditionally.
	got, err := runFasta(ctx, "", "lookup", "--k=2", "--min-kmer-frac=0.5", "--seq=TTTT", fmPath)
	if err != nil || !strings.HasPrefix(got, "TTTT\tfalse\tkmers=0/3") {
		t.Fatalf("expected false without --rc, got %q, err=%v", got, err)
	}
	got, err = runFasta(ctx, "", "lookup", "--rc", "--k=2", "--min-kmer-frac=0.5", "--seq=TTTT", fmPath)
	if err != nil || !strings.HasPrefix(got, "TTTT\ttrue\tkmers=3/3") {
		t.Fatalf("expected true with --rc, got %q, err=%v", got, err)
	}

	// #8: fasta filter propagates AppendWrapped error when wrapping introduces a control marker.
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "marker.fa", ">a\nA#B\n", false)
	outPath := filepath.Join(dir, "out.fa")
	if _, err := runFasta(ctx, "", "filter", "--expr=id=a", "--width=1", "--output="+outPath, inPath); err == nil {
		t.Fatal("expected error wrapping '#' at column 0")
	}
	if _, err := os.Stat(outPath); !os.IsNotExist(err) {
		t.Fatalf("expected failed filter not to create output file %q", outPath)
	}
}

func TestListCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	gzPath := writeTestFile(t, dir, "in.fa.gz", testFASTAData, true)

	// Default lists sequence IDs only.
	got, err := runFasta(ctx, "", "list", gzPath)
	if err != nil {
		t.Fatalf("list ids failed: %v", err)
	}
	if want := "chr1\nchr2\ncontig3\n"; got != want {
		t.Fatalf("list default mismatch:\n got: %q\nwant: %q", got, want)
	}

	// TSV with selected fields and sorting.
	got, err = runFasta(ctx, "", "list", "--fields=id,len,desc,gc,n-count,soft-masked", "--sort=len-desc", "--format=tsv", gzPath)
	if err != nil {
		t.Fatalf("list tsv failed: %v", err)
	}
	wantTSV := strings.Join([]string{
		"id\tlen\tdesc\tgc\tn-count\tsoft-masked",
		"chr1\t12\thuman chr1\t0.6667\t0\t4",
		"contig3\t8\twith_ns\t0.5000\t4\t0",
		"chr2\t4\tshort\t0.5000\t0\t0",
		"",
	}, "\n")
	if got != wantTSV {
		t.Fatalf("list tsv mismatch:\n got:\n%s\nwant:\n%s", got, wantTSV)
	}

	// JSON output with --expr and --fields=id,len,n-count preserves explicit zero n_count.
	got, err = runFasta(ctx, "", "list", "--fields=id,len,n-count", "--expr=len=>=8", "--format=json", gzPath)
	if err != nil {
		t.Fatalf("list json failed: %v", err)
	}
	var rows []listJSONRow
	if err := json.Unmarshal([]byte(got), &rows); err != nil {
		t.Fatalf("unmarshal list json: %v\nraw:\n%s", err, got)
	}
	if len(rows) != 2 || *rows[0].ID != "chr1" || *rows[0].NCount != 0 || rows[0].Desc != nil || *rows[1].NCount != 4 {
		t.Fatalf("unexpected JSON rows: %+v", rows)
	}

	// --fields=all and --uppercase.
	got, err = runFasta(ctx, "", "list", "--fields=all,seq", "--uppercase", "--expr=id=chr1", "--format=tsv", gzPath)
	if err != nil {
		t.Fatalf("list all+seq failed: %v", err)
	}
	if !strings.Contains(got, "chr1\t12\thuman chr1\t0.6667\t0\t0.0000\t0\t0\tACGTACGTGGCC") {
		t.Fatalf("unexpected all+seq output:\n%s", got)
	}
}

func TestListFIDXAndErrors(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	inPath := writeTestFile(t, dir, "in.fa", testFASTAData, false)
	idxPath := filepath.Join(dir, "in.fidx")
	if _, err := runFasta(ctx, "", "index", "--mode=id", "--output="+idxPath, inPath); err != nil {
		t.Fatalf("index failed: %v", err)
	}

	// .fidx supports id, len, desc and --fields=all (expands to id,len,desc).
	got, err := runFasta(ctx, "", "list", "--fields=all", "--sort=id", "--format=tsv", idxPath)
	if err != nil {
		t.Fatalf("list .fidx failed: %v", err)
	}
	want := "id\tlen\tdesc\nchr1\t12\thuman chr1\nchr2\t4\tshort\ncontig3\t8\twith_ns\n"
	if got != want {
		t.Fatalf("list .fidx mismatch:\n got:\n%s\nwant:\n%s", got, want)
	}

	// Sequence-only fields or --expr on .fidx fail with clear errors.
	if _, err := runFasta(ctx, "", "list", "--fields=id,gc", idxPath); err == nil {
		t.Fatal("expected error requesting gc from .fidx")
	}
	if _, err := runFasta(ctx, "", "list", "--expr=len=>0", idxPath); err == nil {
		t.Fatal("expected error passing --expr with .fidx")
	}
	if _, err := runFasta(ctx, "", "list", "--fields=bogus", inPath); err == nil {
		t.Fatal("expected error for unknown field")
	}
}
