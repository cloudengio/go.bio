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

	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
)

const cliClusterGraphML = `<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="v_cluster" for="node" attr.name="cluster" attr.type="double"/>
  <key id="v_cluster_type" for="node" attr.name="cluster_type" attr.type="string"/>
  <key id="v_contigs" for="node" attr.name="contigs" attr.type="string"/>
  <key id="v_rep" for="node" attr.name="representative_contig" attr.type="string"/>
  <key id="e_weight" for="edge" attr.name="weight" attr.type="double"/>
  <graph id="G" edgedefault="directed">
    <node id="n0">
      <data key="v_cluster">0</data>
      <data key="v_cluster_type">backbone</data>
      <data key="v_contigs">ctg1|ctg2</data>
      <data key="v_rep">ctg1</data>
    </node>
    <node id="n1">
      <data key="v_cluster">1</data>
      <data key="v_cluster_type">compound</data>
      <data key="v_contigs">ctg2|ctg3|ctg4</data>
      <data key="v_rep">ctg3</data>
    </node>
    <node id="n2">
      <data key="v_cluster">2</data>
      <data key="v_cluster_type">backbone</data>
      <data key="v_contigs">ctg3|ctg5</data>
      <data key="v_rep">ctg5</data>
    </node>
    <edge source="n0" target="n1">
      <data key="e_weight">12</data>
    </edge>
    <edge source="n1" target="n2">
      <data key="e_weight">5</data>
    </edge>
  </graph>
</graphml>
`

const cliFASTA = "" +
	">ctg1 alpha plasmid\n" +
	"AAAAAAAAACCCCCCCCC\n" +
	">ctg2 beta plasmid\n" +
	"GGGGGGGGTT\n" +
	">ctg3 gamma\n" +
	"ACGTACGTACGT\n" +
	">ctg_orphan unused\n" +
	"TTTTGGGG\n"

func writeTestFiles(t *testing.T, dir string) (graphPath, gzPath, gidxPath, fidxPath string) {
	t.Helper()
	graphPath = filepath.Join(dir, "clusters.graphml")
	if err := os.WriteFile(graphPath, []byte(cliClusterGraphML), 0o600); err != nil {
		t.Fatal(err)
	}
	gzPath = filepath.Join(dir, "clusters.graphml.gz")
	var gzBuf bytes.Buffer
	gw := gzip.NewWriter(&gzBuf)
	if _, err := gw.Write([]byte(cliClusterGraphML)); err != nil {
		t.Fatal(err)
	}
	if err := gw.Close(); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(gzPath, gzBuf.Bytes(), 0o600); err != nil {
		t.Fatal(err)
	}

	gidxPath = filepath.Join(dir, "clusters.gidx")
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(
		context.Background(), "graphml", "index", "--output="+gidxPath, gzPath,
	); err != nil {
		t.Fatalf("graphml index failed: %v (stderr: %s)", err, errOut.String())
	}

	fidx, err := fastaindex.Build(context.Background(), strings.NewReader(cliFASTA),
		fastaindex.WithMode(fastaindex.ModeFMIndex), fastaindex.WithSASampleRate(1))
	if err != nil {
		t.Fatal(err)
	}
	fidxPath = filepath.Join(dir, "seqs.fidx")
	if err := fidx.Save(fidxPath); err != nil {
		t.Fatal(err)
	}
	return graphPath, gzPath, gidxPath, fidxPath
}

func runCLI(t *testing.T, args ...string) string {
	t.Helper()
	var out, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(context.Background(), "graphml", args...); err != nil {
		t.Fatalf("graphml %v failed: %v (stderr: %s)", args, err, errOut.String())
	}
	return out.String()
}

func TestCLIFilterAndOperands(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	graphPath, _, gidxPath, _ := writeTestFiles(t, dir)

	ops := runCLI(t, "operands")
	if !strings.Contains(ops, "attr-contains=") || !strings.Contains(ops, "member-in=") {
		t.Fatalf("unexpected operands output:\n%s", ops)
	}

	filteredPath := filepath.Join(dir, "filtered.graphml")
	runCLI(t, "filter", "--expr=kind=edge || (kind=node && attr=cluster_type:backbone)", "--drop-dangling", "--output="+filteredPath, graphPath)
	fData, err := os.ReadFile(filteredPath) // #nosec G304 -- test temp path
	if err != nil {
		t.Fatal(err)
	}
	parsedFiltered, err := graphml.Parse(ctx, bytes.NewReader(fData))
	if err != nil {
		t.Fatalf("parse filtered XML failed: %v", err)
	}
	if len(parsedFiltered.Nodes) != 2 || len(parsedFiltered.Edges) != 0 {
		t.Fatalf("expected 2 backbone nodes and 0 non-dangling edges, got nodes=%d edges=%d", len(parsedFiltered.Nodes), len(parsedFiltered.Edges))
	}

	cnt := runCLI(t, "filter", "--expr=kind=node && attr-contains=contigs:ctg3", "--count", gidxPath)
	if strings.TrimSpace(cnt) != "2" {
		t.Fatalf("got filtered count %q, want 2", cnt)
	}
}

func TestCLIStatsAndErrors(t *testing.T) {
	dir := t.TempDir()
	_, _, gidxPath, fidxPath := writeTestFiles(t, dir)

	out := runCLI(t, "stats", "--fasta-index="+fidxPath, "--format=json", gidxPath)
	var sj statsJSON
	if err := json.Unmarshal([]byte(out), &sj); err != nil {
		t.Fatalf("decode stats JSON: %v\n%s", err, out)
	}
	if sj.Nodes != 3 || sj.Edges != 2 || sj.Clusters == nil || sj.Clusters.NumClusters != 3 || sj.Clusters.MultiClusterItems != 2 {
		t.Fatalf("unexpected stats JSON: %+v", sj)
	}

	var stdOut, errOut bytes.Buffer
	if err := createCLI(strings.NewReader(""), &stdOut, &errOut).DispatchWithArgs(context.Background(), "graphml", "index"); err == nil {
		t.Fatal("expected error for graphml index from stdin without --output")
	}
}

func TestCLIClustersAndMembers(t *testing.T) {
	dir := t.TempDir()
	_, _, gidxPath, fidxPath := writeTestFiles(t, dir)

	cOut := runCLI(t, "clusters", "--contig=ctg2", "--format=json", gidxPath)
	var hits []struct {
		Item    string                    `json:"item"`
		Cluster graphmlidx.ClusterSummary `json:"cluster"`
	}
	if err := json.Unmarshal([]byte(cOut), &hits); err != nil || len(hits) != 2 {
		t.Fatalf("unexpected clusters output: err=%v out=%s", err, cOut)
	}

	if cntOut := strings.TrimSpace(runCLI(t, "clusters", "--count", gidxPath)); cntOut != "3" {
		t.Fatalf("clusters --count = %q, want 3", cntOut)
	}

	mOut := runCLI(t, "members", "--fasta-index="+fidxPath, "--summary", "--histogram", gidxPath, "1")
	if !strings.Contains(mOut, "beta plasmid") || !strings.Contains(mOut, "n50=12") || !strings.Contains(mOut, "length_bins:") {
		t.Fatalf("unexpected members output:\n%s", mOut)
	}
}

func TestCLIClusterLengthDistributions(t *testing.T) {
	dir := t.TempDir()
	_, _, gidxPath, fidxPath := writeTestFiles(t, dir)

	out := runCLI(t, "clusters", "--fasta-index="+fidxPath, "--sort=span", "--summary", gidxPath)
	if !strings.Contains(out, "within_cluster_spread:") || !strings.Contains(out, "min_bp=10") {
		t.Fatalf("unexpected clusters --fasta-index --summary output:\n%s", out)
	}
	jOut := runCLI(t, "clusters", "--fasta-index="+fidxPath, "--sort=span", "--format=json", gidxPath)
	var hits []struct {
		Cluster graphmlidx.ClusterSummary `json:"cluster"`
		Lengths *graphmlidx.LengthSummary `json:"lengths"`
	}
	if err := json.Unmarshal([]byte(jOut), &hits); err != nil || len(hits) != 3 {
		t.Fatalf("decode clusters JSON: err=%v out=%s", err, jOut)
	}
	// Cluster 0 (span=8: 10..18) sorts before cluster 1 (span=2: 10..12).
	if hits[0].Cluster.Name != "0" || hits[0].Lengths == nil || hits[0].Lengths.Span != 8 {
		t.Fatalf("expected cluster 0 first when sorted by span: %+v", hits)
	}
}

func TestCLIItemsAndNeighbors(t *testing.T) {
	dir := t.TempDir()
	_, _, gidxPath, fidxPath := writeTestFiles(t, dir)

	tsvOut := runCLI(t, "items", "--min-clusters=2", "--format=tsv", gidxPath)
	lines := strings.Split(strings.TrimSpace(tsvOut), "\n")
	if len(lines) != 2 || !strings.HasPrefix(lines[0], "ctg2\t2\t0|1") || !strings.HasPrefix(lines[1], "ctg3\t2\t1|2") {
		t.Fatalf("unexpected items TSV:\n%s", tsvOut)
	}

	histOut := runCLI(t, "items", "--histogram", "--fasta-index="+fidxPath, "--format=tsv", gidxPath)
	if strings.TrimSpace(histOut) != "0\t1\n1\t3\n2\t2" {
		t.Fatalf("got hist:\n%s", histOut)
	}
	histText := runCLI(t, "items", "--histogram", "--fasta-index="+fidxPath, gidxPath)
	if !strings.HasPrefix(histText, "total_clusters=3\ttotal_items=5\n") {
		t.Fatalf("expected total_clusters header in histogram text:\n%s", histText)
	}

	seqOut := runCLI(t, "items", "--fasta-index="+fidxPath, "--seq=ACGTACGT", "--format=tsv", gidxPath)
	if !strings.HasPrefix(seqOut, "ctg3\t2\t1|2\ttrue\t12\tgamma") {
		t.Fatalf("unexpected items --seq output: %q", seqOut)
	}

	qPath := filepath.Join(dir, "q.txt")
	if err := os.WriteFile(qPath, []byte("ctg1\n>ctg_orphan desc\n"), 0o600); err != nil {
		t.Fatal(err)
	}
	qOut := runCLI(t, "items", "--queries="+qPath, "--fasta-index="+fidxPath, "--format=json", gidxPath)
	var resolved []graphmlidx.ResolvedItem
	if err := json.Unmarshal([]byte(qOut), &resolved); err != nil || len(resolved) != 2 || resolved[1].InGraphML || !resolved[1].InFASTA {
		t.Fatalf("unexpected items --queries JSON: err=%v out=%s", err, qOut)
	}

	nbrOut := runCLI(t, "neighbors", "--dir=out", "--format=tsv", gidxPath, "n0")
	if strings.TrimSpace(nbrOut) != "n0\t0\t1\tn1" {
		t.Fatalf("unexpected neighbors TSV: %q", nbrOut)
	}

	var out, errOut bytes.Buffer
	for _, args := range [][]string{
		{"members", gidxPath, "nonexistent"},
		{"neighbors", gidxPath, "missing_node"},
		{"items", "--from-fasta", gidxPath},
	} {
		if err := createCLI(strings.NewReader(""), &out, &errOut).DispatchWithArgs(context.Background(), "graphml", args...); err == nil {
			t.Errorf("%v: expected an error", args)
		}
	}
}
