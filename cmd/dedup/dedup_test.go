// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bytes"
	"compress/gzip"
	"context"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/fasta/index"
)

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

func runDedup(ctx context.Context, stdin string, args ...string) (string, error) {
	var out, errOut bytes.Buffer
	cli := createCLI(strings.NewReader(stdin), &out, &errOut)
	err := cli.DispatchWithArgs(ctx, "dedup", args...)
	return out.String(), err
}

func TestPrepInputsCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()

	dups := "3\trep1, dup1a, dup1b\n2\trep2, dup2a\n"
	dupsPath := writeTestFile(t, dir, "dups.txt.gz", dups, true)
	faPath := writeTestFile(t, dir, "dedup.fa.gz", ">rep1 desc\nACGT\n>rep2\nTTAA\n>uniq1\nGGGG\n", true)
	circPath := writeTestFile(t, dir, "circ.tsv", "rep1\t0\ndup1b\t1\nrep2\t0\n", false)

	outMap := filepath.Join(dir, "rep_map.tsv")
	outCirc := filepath.Join(dir, "dedup_circ.tsv")

	summary, err := runDedup(ctx, "", "prep-inputs",
		"--duplicates="+dupsPath,
		"--dedup-fasta="+faPath,
		"--out-map="+outMap,
		"--circular="+circPath,
		"--out-circular="+outCirc,
	)
	if err != nil {
		t.Fatalf("prep-inputs failed: %v", err)
	}
	if !strings.Contains(summary, "6 contigs -> 3 representatives") {
		t.Fatalf("unexpected summary: %q", summary)
	}

	gotMap, err := os.ReadFile(outMap)
	if err != nil {
		t.Fatal(err)
	}
	wantMap := strings.Join([]string{
		"contig\trepresentative\tgroup_size",
		"rep1\trep1\t3",
		"dup1a\trep1\t3",
		"dup1b\trep1\t3",
		"rep2\trep2\t2",
		"dup2a\trep2\t2",
		"uniq1\tuniq1\t1",
		"",
	}, "\n")
	if string(gotMap) != wantMap {
		t.Fatalf("rep_map mismatch:\n got:\n%s\nwant:\n%s", gotMap, wantMap)
	}

	gotCirc, err := os.ReadFile(outCirc)
	if err != nil {
		t.Fatal(err)
	}
	// rep1 gets '1' because dup1b was circular; uniq1 defaults to '0'.
	wantCirc := "rep1\t1\nrep2\t0\nuniq1\t0\n"
	if string(gotCirc) != wantCirc {
		t.Fatalf("dedup_circ mismatch:\n got:\n%s\nwant:\n%s", gotCirc, wantCirc)
	}

	// Verify .fidx input works identically for --dedup-fasta.
	idx, err := index.Build(ctx, strings.NewReader(">rep1\nACGT\n>uniq1\nGGGG\n"), index.WithMode(index.ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	fidxPath := filepath.Join(dir, "dedup.fidx")
	if err := idx.Save(fidxPath); err != nil {
		t.Fatal(err)
	}
	outMapFIDX := filepath.Join(dir, "rep_map_fidx.tsv")
	if _, err := runDedup(ctx, "", "prep-inputs", "--duplicates="+dupsPath, "--dedup-fasta="+fidxPath, "--out-map="+outMapFIDX); err != nil {
		t.Fatalf("prep-inputs with .fidx failed: %v", err)
	}
	gotFIDXMap, err := os.ReadFile(outMapFIDX)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(string(gotFIDXMap), "dup1b\trep1\t3\n") || !strings.Contains(string(gotFIDXMap), "uniq1\tuniq1\t1\n") {
		t.Fatalf("unexpected fidx map:\n%s", gotFIDXMap)
	}
}

func TestExpandCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()

	repMapPath := writeTestFile(t, dir, "rep_map.tsv",
		"contig\trepresentative\tgroup_size\nrep1\trep1\t2\ndup1\trep1\t2\nrep2\trep2\t1\n", false)
	circPath := writeTestFile(t, dir, "circ.tsv", "rep1\t1\ndup1\t0\nrep2\t0\n", false)

	repPrefix := filepath.Join(dir, "dedup")
	outPrefix := filepath.Join(dir, "full")

	writeTestFile(t, dir, "dedup_contigs.txt", strings.Join([]string{
		"contig\tcluster\tcluster_type\tcircular\tcentral\tsystems",
		"rep1\tC1\tbackbone\t1\t1\tPS1",
		"rep2\tC2\tcompound\t0\t0\tPS1",
		"",
	}, "\n"), false)
	writeTestFile(t, dir, "dedup_systems.txt", strings.Join([]string{
		"system\tbb_cluster\tn_bb\tbb_plasmids\tcomp_clusters\tn_comp_cl\tn_comp_pl\tcomp_plasmids",
		"PS1\tC1\t1\trep1\tC2\t1\t1\trep2|rep1",
		"",
	}, "\n"), false)

	if _, err := runDedup(ctx, "", "mobmess", "expand",
		"--rep-map="+repMapPath,
		"--rep-prefix="+repPrefix,
		"--out-prefix="+outPrefix,
		"--circular="+circPath,
	); err != nil {
		t.Fatalf("expand failed: %v", err)
	}

	gotContigs, err := os.ReadFile(outPrefix + "_contigs.txt")
	if err != nil {
		t.Fatal(err)
	}
	wantContigs := strings.Join([]string{
		"contig\tcluster\tcluster_type\tcircular\tcentral\tsystems",
		"rep1\tC1\tbackbone\t1\t1\tPS1",
		"dup1\tC1\tbackbone\t0\t1\tPS1",
		"rep2\tC2\tcompound\t0\t0\tPS1",
		"",
	}, "\n")
	if string(gotContigs) != wantContigs {
		t.Fatalf("expanded contigs mismatch:\n got:\n%s\nwant:\n%s", gotContigs, wantContigs)
	}

	gotClusters, err := os.ReadFile(outPrefix + "_clusters.txt")
	if err != nil {
		t.Fatal(err)
	}
	if string(gotClusters) != wantContigs {
		t.Fatalf("expanded clusters mismatch:\n got:\n%s\nwant:\n%s", gotClusters, wantContigs)
	}

	gotSystems, err := os.ReadFile(outPrefix + "_systems.txt")
	if err != nil {
		t.Fatal(err)
	}
	wantSystems := strings.Join([]string{
		"system\tbb_cluster\tn_bb\tbb_plasmids\tcomp_clusters\tn_comp_cl\tn_comp_pl\tcomp_plasmids",
		"PS1\tC1\t2\tdup1|rep1\tC2\t1\t3\tdup1|rep1|rep2",
		"",
	}, "\n")
	if string(gotSystems) != wantSystems {
		t.Fatalf("expanded systems mismatch:\n got:\n%s\nwant:\n%s", gotSystems, wantSystems)
	}
}

func TestLookupCLI(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()

	dupsPath := writeTestFile(t, dir, "dups.txt", "2\trep1, dup1\n", false)
	contigsPath := writeTestFile(t, dir, "contigs.txt",
		"contig\tcluster\tcluster_type\tcircular\tcentral\tsystems\nrep1\tC1\tbackbone\t1\t1\tPS1\n", false)

	// to-rep via positional args + --contigs-table.
	got, err := runDedup(ctx, "", "mobmess", "lookup",
		"--duplicates="+dupsPath,
		"--contigs-table="+contigsPath,
		"dup1,uniq1",
	)
	if err != nil {
		t.Fatalf("lookup to-rep failed: %v", err)
	}
	wantToRep := strings.Join([]string{
		"query_contig\trepresentative_contig\tgroup_size\tcluster\tcluster_type\tsystems",
		"dup1\trep1\t2\tC1\tbackbone\tPS1",
		"uniq1\tuniq1\t1\t\t\t",
		"",
	}, "\n")
	if got != wantToRep {
		t.Fatalf("lookup to-rep mismatch:\n got:\n%s\nwant:\n%s", got, wantToRep)
	}

	// from-rep via stdin.
	got, err = runDedup(ctx, "dup1\n", "mobmess", "lookup",
		"--duplicates="+dupsPath,
		"--direction=from-rep",
		"--contigs-table="+contigsPath,
	)
	if err != nil {
		t.Fatalf("lookup from-rep failed: %v", err)
	}
	wantFromRep := strings.Join([]string{
		"query_contig\trepresentative_contig\tidentical_contig\tgroup_size\tcluster\tcluster_type\tsystems",
		"dup1\trep1\trep1\t2\tC1\tbackbone\tPS1",
		"dup1\trep1\tdup1\t2\tC1\tbackbone\tPS1",
		"",
	}, "\n")
	if got != wantFromRep {
		t.Fatalf("lookup from-rep mismatch:\n got:\n%s\nwant:\n%s", got, wantFromRep)
	}
}

func TestFlagErrors(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	dupsPath := writeTestFile(t, dir, "dups.txt", "2\trep1, dup1\n", false)
	faPath := writeTestFile(t, dir, "dedup.fa", ">rep1\nACGT\n", false)
	circPath := writeTestFile(t, dir, "circ.tsv", "rep1\t1\n", false)
	repMapPath := writeTestFile(t, dir, "rep_map.tsv", "contig\trepresentative\tgroup_size\nrep1\trep1\t1\n", false)
	outMap := filepath.Join(dir, "map.tsv")
	// An existing file that outMap's symbolic link resolves to.
	existing := writeTestFile(t, dir, "existing.tsv", "keep\n", false)
	link := filepath.Join(dir, "link.tsv")
	if err := os.Symlink(existing, link); err != nil {
		t.Fatal(err)
	}

	for _, tc := range []struct {
		name string
		args []string
		want string
	}{
		{"same-outputs", []string{"prep-inputs", "--duplicates=" + dupsPath, "--dedup-fasta=" + faPath,
			"--out-map=" + outMap, "--circular=" + circPath, "--out-circular=" + outMap},
			"--out-map and --out-circular must be different files"},
		{"same-outputs-via-link", []string{"prep-inputs", "--duplicates=" + dupsPath, "--dedup-fasta=" + faPath,
			"--out-map=" + existing, "--circular=" + circPath, "--out-circular=" + link},
			"--out-map and --out-circular must be different files"},
		{"circular-without-output", []string{"prep-inputs", "--duplicates=" + dupsPath, "--dedup-fasta=" + faPath,
			"--out-map=" + outMap, "--circular=" + circPath},
			"--circular and --out-circular must be given together"},
		{"output-without-circular", []string{"prep-inputs", "--duplicates=" + dupsPath, "--dedup-fasta=" + faPath,
			"--out-map=" + outMap, "--out-circular=" + filepath.Join(dir, "c.tsv")},
			"--circular and --out-circular must be given together"},
		{"expand-both-mappings", []string{"mobmess", "expand", "--duplicates=" + dupsPath, "--rep-map=" + repMapPath,
			"--rep-prefix=" + filepath.Join(dir, "in"), "--out-prefix=" + filepath.Join(dir, "out")},
			"specify only one of --duplicates or --rep-map"},
		{"lookup-both-mappings", []string{"mobmess", "lookup", "--duplicates=" + dupsPath, "--rep-map=" + repMapPath, "rep1"},
			"specify only one of --duplicates or --rep-map"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			_, err := runDedup(ctx, "", tc.args...)
			if err == nil || !strings.Contains(err.Error(), tc.want) {
				t.Fatalf("got error %v, want one containing %q", err, tc.want)
			}
		})
	}
	if _, err := os.Stat(outMap); !os.IsNotExist(err) {
		t.Errorf("%s was written despite the errors", outMap)
	}
	if got, err := os.ReadFile(existing); err != nil || string(got) != "keep\n" {
		t.Errorf("%s was overwritten: %q, %v", existing, got, err)
	}
}

func TestLookupIgnoresTerminal(t *testing.T) {
	if isTerminal(strings.NewReader("rep1\n")) {
		t.Error("a strings.Reader is not a terminal")
	}
	f, err := os.Open(os.DevNull)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	// /dev/null is a character device, as a terminal is: lookup must not
	// wait for IDs from it, and so reports that none were given.
	if !isTerminal(f) {
		t.Skipf("%s is not a character device here", os.DevNull)
	}
	dir := t.TempDir()
	dupsPath := writeTestFile(t, dir, "dups.txt", "2\trep1, dup1\n", false)
	var out, errOut bytes.Buffer
	cli := createCLI(f, &out, &errOut)
	err = cli.DispatchWithArgs(context.Background(), "dedup", "mobmess", "lookup", "--duplicates="+dupsPath)
	if err == nil || !strings.Contains(err.Error(), "provide contig IDs") {
		t.Fatalf("got error %v, want the missing IDs error", err)
	}
}
