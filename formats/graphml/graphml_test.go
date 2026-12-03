// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package graphml_test

import (
	"bytes"
	"context"
	"errors"
	"io"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"

	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
)

const sampleClusterGraphML = `<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="v_cluster" for="node" attr.name="cluster" attr.type="double"/>
  <key id="v_cluster_type" for="node" attr.name="cluster_type" attr.type="string">
    <default>unknown</default>
  </key>
  <key id="v_contigs" for="node" attr.name="contigs" attr.type="string"/>
  <key id="v_rep" for="node" attr.name="representative_contig" attr.type="string"/>
  <key id="v_systems" for="node" attr.name="systems" attr.type="string"/>
  <key id="e_weight" for="edge" attr.name="weight" attr.type="double"/>
  <graph id="G" edgedefault="directed">
    <node id="n0">
      <data key="v_cluster">0</data>
      <data key="v_cluster_type">backbone</data>
      <data key="v_contigs">ctg1|ctg2</data>
      <data key="v_rep">ctg1</data>
      <data key="v_systems">PS1|PS2</data>
      <port name="p0"/>
    </node>
    <node id="n1">
      <data key="v_cluster">1</data>
      <data key="v_cluster_type">compound</data>
      <data key="v_contigs">ctg2|ctg3|ctg4</data>
      <data key="v_rep">ctg3</data>
      <data key="v_systems">PS1</data>
      <data key="v_undeclared">extra&amp;info</data>
    </node>
    <node id="n2">
      <data key="v_cluster">2</data>
      <data key="v_cluster_type">fragment</data>
      <data key="v_contigs">ctg3|ctg5</data>
      <data key="v_rep">ctg5</data>
      <data key="v_systems"></data>
    </node>
    <node id="n3">
      <data key="v_cluster">3</data>
      <data key="v_cluster_type">backbone</data>
      <data key="v_contigs">ctg6</data>
      <data key="v_rep">ctg6</data>
      <data key="v_systems">PS3</data>
    </node>
    <edge id="e0" source="n0" target="n1">
      <data key="e_weight">10.5</data>
    </edge>
    <edge source="n1" target="n2" directed="false">
      <data key="e_weight">4</data>
    </edge>
    <edge source="n2" target="n2">
      <data key="e_weight">1</data>
    </edge>
  </graph>
</graphml>
`

const sampleFASTA = "" +
	">ctg1 plasmid one\n" +
	"ACGTACGTACGT\n" +
	">ctg2 plasmid two\n" +
	"CCCCCCCCGGGGGGGG\n" +
	">ctg3 compound plasmid\n" +
	"TTTTAAAA\n" +
	">ctg_orphan unused\n" +
	"ATATAT\n"

func buildTestFASTAIndex(t *testing.T) string {
	t.Helper()
	idx, err := fastaindex.Build(context.Background(), strings.NewReader(sampleFASTA), fastaindex.WithMode(fastaindex.ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	p := filepath.Join(t.TempDir(), "seqs.fidx")
	if err := idx.Save(p); err != nil {
		t.Fatal(err)
	}
	return p
}

func TestParseAttributesAndMetadata(t *testing.T) {
	ctx := context.Background()
	g, err := graphml.Parse(ctx, strings.NewReader(sampleClusterGraphML))
	if err != nil {
		t.Fatalf("Parse failed: %v", err)
	}
	if len(g.Keys) != 6 {
		t.Fatalf("got %d keys, want 6", len(g.Keys))
	}
	if g.Keys[1].Default != "unknown" || !g.Keys[1].HasDefault {
		t.Fatalf("unexpected default on key 1: %+v", g.Keys[1])
	}
	if g.Meta.EdgeDefault != graphml.Directed || g.Meta.ID != "G" {
		t.Fatalf("unexpected graph meta: %+v", g.Meta)
	}
	if len(g.Nodes) != 4 || len(g.Edges) != 3 {
		t.Fatalf("got nodes=%d edges=%d, want 4, 3", len(g.Nodes), len(g.Edges))
	}
	if v, ok := g.Nodes[1].Value("v_undeclared"); !ok || v != "extra&info" {
		t.Fatalf("unexpected undeclared attr value: %q, ok=%v", v, ok)
	}
	if got := g.Nodes[1].Split("contigs", "|"); !reflect.DeepEqual(got, []string{"ctg2", "ctg3", "ctg4"}) {
		t.Fatalf("got contigs %v", got)
	}
}

func TestWriteAndRoundTrip(t *testing.T) {
	ctx := context.Background()
	g, err := graphml.Parse(ctx, strings.NewReader(sampleClusterGraphML))
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	if _, err := g.WriteTo(&buf); err != nil {
		t.Fatalf("WriteTo failed: %v", err)
	}
	g2, err := graphml.Parse(ctx, &buf)
	if err != nil {
		t.Fatalf("round-trip Parse failed: %v\nXML:\n%s", err, buf.String())
	}
	if len(g2.Nodes) != len(g.Nodes) || len(g2.Edges) != len(g.Edges) {
		t.Fatalf("round-trip mismatch: %+v vs %+v", g2, g)
	}
	if v, _ := g2.Nodes[1].Value("v_undeclared"); v != "extra&info" {
		t.Fatalf("escaped value mismatch: %q", v)
	}
}

func TestStreamIter(t *testing.T) {
	ctx := context.Background()
	var iterCount int
	for rec, err := range graphml.Iter(ctx, strings.NewReader(sampleClusterGraphML), graphml.WithBatchSize(2), graphml.WithBufferSize(1024)) {
		if err != nil {
			t.Fatalf("Iter failed: %v", err)
		}
		if rec.Kind == graphml.KindEdge && rec.Edge.Source == "n1" && rec.Directed {
			t.Fatalf("expected directed=false override on n1->n2 edge")
		}
		iterCount++
	}
	if iterCount != 7 {
		t.Fatalf("Iter count=%d, want 7", iterCount)
	}
}

type cancelAfterRead struct {
	r      io.Reader
	cancel context.CancelFunc
}

func (c *cancelAfterRead) Read(p []byte) (int, error) {
	n, err := c.r.Read(p)
	if n > 0 {
		c.cancel()
	}
	return n, err
}

func TestReaderPopNCanceled(t *testing.T) {
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()

	rd := graphml.NewReader(&cancelAfterRead{r: strings.NewReader(sampleClusterGraphML), cancel: cancel})
	items := make([]graphml.Record, 10)
	n, _, err := rd.PopN(ctx, items)
	if !errors.Is(err, context.Canceled) {
		t.Fatalf("got err=%v, want context.Canceled", err)
	}
	if n >= 7 {
		t.Fatalf("expected early stop before all records, got n=%d", n)
	}
}

func filterMatchingIDs(t *testing.T, g *graphml.Graph, exprStr string) []string {
	t.Helper()
	expr, err := graphml.ParseFilter(exprStr)
	if err != nil {
		t.Fatalf("ParseFilter(%q) failed: %v", exprStr, err)
	}
	var out []string
	for _, n := range g.Nodes {
		rec := graphml.Record{Kind: graphml.KindNode, Node: n}
		if rec.Filter(expr) {
			out = append(out, "node:"+n.ID)
		}
	}
	for _, e := range g.Edges {
		dir := true
		if e.Directed != nil {
			dir = *e.Directed
		}
		rec := graphml.Record{Kind: graphml.KindEdge, Directed: dir, Edge: e}
		if rec.Filter(expr) {
			out = append(out, "edge:"+e.Source+"->"+e.Target)
		}
	}
	return out
}

func TestFilterExpressions(t *testing.T) {
	ctx := context.Background()
	fidxPath := buildTestFASTAIndex(t)
	g, err := graphml.Parse(ctx, strings.NewReader(sampleClusterGraphML))
	if err != nil {
		t.Fatal(err)
	}

	cases := []struct {
		expr string
		want []string
	}{
		{`kind=node && attr=cluster_type:backbone`, []string{"node:n0", "node:n3"}},
		{`kind=node && attr=cluster:>=2`, []string{"node:n2", "node:n3"}},
		{`kind=node && attr-contains=contigs:ctg3`, []string{"node:n1", "node:n2"}},
		{`kind=edge && attr=weight:>5`, []string{"edge:n0->n1"}},
		{`kind=edge && directed=false`, []string{"edge:n1->n2"}},
		{`kind=node && attr-in=representative_contig:` + fidxPath, []string{"node:n0", "node:n1"}},
		{`kind=node && member-in=contigs:` + fidxPath, []string{"node:n0", "node:n1", "node:n2"}},
	}
	for _, tc := range cases {
		if got := filterMatchingIDs(t, g, tc.expr); !slices.Equal(got, tc.want) {
			t.Errorf("%s: got %v, want %v", tc.expr, got, tc.want)
		}
	}
	for _, bad := range []string{`kind=bogus`, `attr=weight:>notnum`} {
		if _, err := graphml.ParseFilter(bad); err == nil {
			t.Errorf("expected error for invalid filter %q", bad)
		}
	}
}

func TestComputeStatsTopology(t *testing.T) {
	st, err := graphml.ComputeStats(context.Background(), strings.NewReader(sampleClusterGraphML))
	if err != nil {
		t.Fatalf("ComputeStats failed: %v", err)
	}
	if st.Nodes != 4 || st.Edges != 3 || st.SelfLoops != 1 {
		t.Fatalf("unexpected node/edge counts: %+v", st)
	}
	if st.DirectedEdges != 2 || st.UndirectedEdges != 1 {
		t.Fatalf("unexpected directed/undirected counts: %+v", st)
	}
	if st.ConnectedComponents != 2 || st.LargestComponent != 3 || st.IsolatedNodes != 1 {
		t.Fatalf("unexpected topology stats: %+v", st)
	}
}

func TestComputeStatsClustersAndFASTA(t *testing.T) {
	ctx := context.Background()
	fidx, err := fastaindex.Open(buildTestFASTAIndex(t))
	if err != nil {
		t.Fatal(err)
	}
	st, err := graphml.ComputeStats(ctx, strings.NewReader(sampleClusterGraphML), graphml.WithFASTAIndex(fidx))
	if err != nil {
		t.Fatalf("ComputeStats failed: %v", err)
	}
	c := st.Clusters
	if c == nil {
		t.Fatal("expected non-nil ClusterStats")
	}
	wantSummary := struct {
		clusters, items, memberships int64
		minSz, maxSz                 int
		multi                        int64
	}{4, 6, 8, 1, 3, 2}
	gotSummary := struct {
		clusters, items, memberships int64
		minSz, maxSz                 int
		multi                        int64
	}{c.NumClusters, c.NumItems, c.TotalMemberships, c.MinClusterSize, c.MaxClusterSize, c.MultiClusterItems}
	if gotSummary != wantSummary {
		t.Fatalf("got cluster summary %+v, want %+v", gotSummary, wantSummary)
	}
	wantMult := []graphml.MultiplicityCount{
		{Clusters: 0, Items: 1},
		{Clusters: 1, Items: 4},
		{Clusters: 2, Items: 2},
	}
	if !slices.Equal(c.ItemsByClusterCount, wantMult) {
		t.Fatalf("multiplicity=%+v, want %+v", c.ItemsByClusterCount, wantMult)
	}
	if c.FASTAItemsTotal != 4 || c.FASTAItemsMatched != 3 || c.FASTATotalMatchedBase != 12+16+8 {
		t.Fatalf("unexpected FASTA cross-ref stats: %+v", c)
	}
	if !strings.Contains(st.String(), "item_multiplicity:") {
		t.Fatalf("unexpected Stats.String():\n%s", st.String())
	}
}

func TestComputeStatsContigLengthDistribution(t *testing.T) {
	ctx := context.Background()
	fidx, err := fastaindex.Open(buildTestFASTAIndex(t))
	if err != nil {
		t.Fatal(err)
	}
	st, err := graphml.ComputeStats(ctx, strings.NewReader(sampleClusterGraphML), graphml.WithFASTAIndex(fidx))
	if err != nil {
		t.Fatal(err)
	}
	cl := st.Clusters.ContigLengths
	if cl == nil {
		t.Fatal("expected ContigLengths")
	}
	wantLen := [3]uint64{8, 12, 16}
	gotLen := [3]uint64{cl.MinLength, cl.MedianLength, cl.MaxLength}
	if gotLen != wantLen || cl.Span != 8 || cl.Ratio != 2.0 || len(cl.Histogram) == 0 {
		t.Fatalf("unexpected ContigLengths: %+v", cl)
	}
	sp := st.Clusters.WithinClusterSpread
	if sp == nil {
		t.Fatal("expected WithinClusterSpread")
	}
	if [3]int64{sp.MeasuredClusters, sp.VariableClusters, int64(sp.MaxSpan)} != [3]int64{3, 2, 8} {
		t.Fatalf("unexpected WithinClusterSpread: %+v", sp)
	}
	out := st.String()
	if !strings.Contains(out, "contig_lengths_bp:") || !strings.Contains(out, "within_cluster_spread:") {
		t.Fatalf("missing length sections in Stats.String():\n%s", out)
	}
}

func TestScanStatsSystemsClusterAttr(t *testing.T) {
	ctx := context.Background()
	sc := graphml.NewScanner(strings.NewReader(sampleClusterGraphML))
	defer func() { _ = sc.Close() }()
	sysStats, err := graphml.ScanStats(ctx, sc,
		graphml.WithClusterAttr("systems"),
		graphml.WithClusterSeparator("|"),
		graphml.WithMemberAttr("contigs"),
	)
	if err != nil {
		t.Fatalf("ScanStats systems failed: %v", err)
	}
	if sysStats.Clusters == nil || sysStats.Clusters.NumClusters != 3 {
		t.Fatalf("expected 3 systems (PS1, PS2, PS3), got %+v", sysStats.Clusters)
	}
}

func TestParseErrors(t *testing.T) {
	ctx := context.Background()
	for _, bad := range []string{
		``,
		`<notgraphml/>`,
		`<graphml><graph><node/></graph></graphml>`,
		`<graphml><graph><edge source="a"/></graph></graphml>`,
		`<graphml><key for="invalid" id="k"/><graph/></graphml>`,
		`<graphml><graph edgedefault="bogus"/></graphml>`,
	} {
		if _, err := graphml.Parse(ctx, strings.NewReader(bad)); err == nil {
			t.Errorf("expected parse error for %q", bad)
		}
	}
}
