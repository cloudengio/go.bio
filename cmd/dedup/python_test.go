// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bytes"
	"context"
	"fmt"
	"math/rand/v2"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

// pythonInputs writes a deterministic data set for a MobMess run on contigs
// deduplicated by seqkit rmdup -s -D: the duplicates file, the deduplicated
// FASTA, circularity metadata, MobMess's _contigs.txt and _systems.txt for
// the representatives (with the prefix "in"), and contig IDs to look up,
// including one that is unknown.
func pythonInputs(t *testing.T, dir string) {
	t.Helper()
	rng := rand.New(rand.NewPCG(5, 7)) // #nosec G404 -- deterministic test data
	ids := make([]string, 400)
	for i := range ids {
		ids[i] = fmt.Sprintf("c%d", i)
	}
	rng.Shuffle(len(ids), func(i, j int) { ids[i], ids[j] = ids[j], ids[i] })
	var groups [][]string
	for i := 0; i < len(ids); {
		k := min([]int{1, 1, 1, 2, 3, 5}[rng.IntN(6)], len(ids)-i)
		groups = append(groups, ids[i:i+k])
		i += k
	}

	var dups, fa, circ, contigs, systems, queries strings.Builder
	for i, g := range groups {
		if len(g) > 1 {
			eol := "\n"
			if i%7 == 0 {
				eol = "\r\n" // as written on Windows
			}
			fmt.Fprintf(&dups, "%d\t%s%s", len(g), strings.Join(g, ", "), eol)
		}
		fmt.Fprintf(&fa, ">%s some description\nACGT\n", g[0])
	}
	for _, id := range ids {
		if rng.Float64() < 0.7 {
			fmt.Fprintf(&circ, "%s\t%d\n", id, rng.IntN(2))
		}
	}
	reps := make([]string, len(groups))
	for i, g := range groups {
		reps[i] = g[0]
	}
	types := []string{"backbone", "compound", "fragment"}
	contigs.WriteString("contig\tcluster\tcluster_type\tcircular\tcentral\tsystems\n")
	for _, r := range reps {
		fmt.Fprintf(&contigs, "%s\tC%d\t%s\t%d\t%d\tPS%d\n", r, rng.IntN(30), types[rng.IntN(3)], rng.IntN(2), rng.IntN(2), rng.IntN(9))
	}
	sample := func(n int) string {
		perm := rng.Perm(len(reps))[:n]
		s := make([]string, n)
		for i, p := range perm {
			s[i] = reps[p]
		}
		return strings.Join(s, "|")
	}
	systems.WriteString("system\tbb_cluster\tn_bb\tbb_plasmids\tcomp_clusters\tn_comp_cl\tn_comp_pl\tcomp_plasmids\n")
	for s := range 20 {
		fmt.Fprintf(&systems, "PS%d\tC%d\t3\t%s\tC1|C2\t2\t4\t%s\n", s, s, sample(3), sample(4))
	}
	for _, p := range rng.Perm(len(ids))[:50] {
		queries.WriteString(ids[p] + "\n")
	}
	queries.WriteString("unknown\n")

	for name, content := range map[string]string{
		"dups.txt": dups.String(), "dedup.fa": fa.String(), "circ.tsv": circ.String(),
		"in_contigs.txt": contigs.String(), "in_systems.txt": systems.String(), "queries.txt": queries.String(),
	} {
		writeTestFile(t, dir, name, content, false)
	}
}

// TestMatchesPython checks that each subcommand writes exactly what the
// corresponding subcommand of map_dedup_clusters.py, which dedup replaces,
// writes for the same input.
func TestMatchesPython(t *testing.T) {
	python, err := exec.LookPath("python3")
	if err != nil {
		t.Skip("python3 not found")
	}
	script, err := filepath.Abs(filepath.Join("testdata", "map_dedup_clusters.py"))
	if err != nil {
		t.Fatal(err)
	}
	ctx := context.Background()
	dir := t.TempDir()
	pythonInputs(t, dir)
	for _, sub := range []string{"py", "go"} {
		if err := os.Mkdir(filepath.Join(dir, sub), 0o700); err != nil {
			t.Fatal(err)
		}
	}
	in := func(name string) string { return filepath.Join(dir, name) }
	py := func(stdout string, args ...string) {
		t.Helper()
		cmd := exec.CommandContext(ctx, python, append([]string{"-I", script}, args...)...) // #nosec G204 -- test script
		cmd.Dir = dir
		out, err := cmd.Output()
		if err != nil {
			t.Fatalf("map_dedup_clusters.py %v: %v", args, err)
		}
		if stdout != "" {
			writeTestFile(t, dir, stdout, string(out), false)
		}
	}
	golang := func(stdout string, args ...string) {
		t.Helper()
		out, err := runDedup(ctx, "", args...)
		if err != nil {
			t.Fatalf("dedup %v: %v", args, err)
		}
		if stdout != "" {
			writeTestFile(t, dir, stdout, out, false)
		}
	}

	py("", "prep-inputs", "--duplicates", in("dups.txt"), "--dedup-fasta", in("dedup.fa"),
		"--out-map", in("py/map.tsv"), "--circular", in("circ.tsv"), "--out-circular", in("py/circ.tsv"))
	golang("", "prep-inputs", "--duplicates="+in("dups.txt"), "--dedup-fasta="+in("dedup.fa"),
		"--out-map="+in("go/map.tsv"), "--circular="+in("circ.tsv"), "--out-circular="+in("go/circ.tsv"))
	py("", "expand", "--rep-map", in("py/map.tsv"), "--rep-prefix", in("in"), "--out-prefix", in("py/full"), "--circular", in("circ.tsv"))
	py("", "expand", "--duplicates", in("dups.txt"), "--rep-prefix", in("in"), "--out-prefix", in("py/fulld"))
	golang("", "mobmess", "expand", "--rep-map="+in("go/map.tsv"), "--rep-prefix="+in("in"), "--out-prefix="+in("go/full"), "--circular="+in("circ.tsv"))
	golang("", "mobmess", "expand", "--duplicates="+in("dups.txt"), "--rep-prefix="+in("in"), "--out-prefix="+in("go/fulld"))
	for _, d := range []string{"to-rep", "from-rep"} {
		py("py/look-"+d+".tsv", "lookup", "--rep-map", in("py/map.tsv"), "--direction", d, "--file", in("queries.txt"), "--contigs-table", in("py/full_contigs.txt"))
		py("py/lookd-"+d+".tsv", "lookup", "--duplicates", in("dups.txt"), "--direction", d, "--file", in("queries.txt"))
		golang("go/look-"+d+".tsv", "mobmess", "lookup", "--rep-map="+in("go/map.tsv"), "--direction="+d, "--file="+in("queries.txt"), "--contigs-table="+in("go/full_contigs.txt"))
		golang("go/lookd-"+d+".tsv", "mobmess", "lookup", "--duplicates="+in("dups.txt"), "--direction="+d, "--file="+in("queries.txt"))
	}

	compareOutputs(t, dir, "map.tsv", "circ.tsv",
		"full_contigs.txt", "full_clusters.txt", "full_systems.txt",
		"fulld_contigs.txt", "fulld_clusters.txt", "fulld_systems.txt",
		"look-to-rep.tsv", "look-from-rep.tsv", "lookd-to-rep.tsv", "lookd-from-rep.tsv")
}

// compareOutputs checks that each named file in dir/go is the same as the
// one in dir/py.
func compareOutputs(t *testing.T, dir string, names ...string) {
	t.Helper()
	in := func(name string) string { return filepath.Join(dir, name) }
	for _, name := range names {
		want, err := os.ReadFile(in("py/" + name))
		if err != nil {
			t.Fatal(err)
		}
		got, err := os.ReadFile(in("go/" + name))
		if err != nil {
			t.Fatal(err)
		}
		if len(bytes.Split(want, []byte("\n"))) < 3 {
			t.Errorf("%s: map_dedup_clusters.py wrote only %q", name, want)
		}
		if !bytes.Equal(got, want) {
			t.Errorf("%s differs from map_dedup_clusters.py's:\n got:\n%s\nwant:\n%s", name, got, want)
		}
	}
}
