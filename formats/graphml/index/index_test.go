// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index_test

import (
	"bytes"
	"context"
	"errors"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"

	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
)

const clusterGraphML = `<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="v_cluster" for="node" attr.name="cluster" attr.type="double"/>
  <key id="v_cluster_type" for="node" attr.name="cluster_type" attr.type="string"/>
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
      <data key="v_systems">PS1</data>
    </node>
    <node id="n1">
      <data key="v_cluster">1</data>
      <data key="v_cluster_type">compound</data>
      <data key="v_contigs">ctg2|ctg3|ctg4</data>
      <data key="v_rep">ctg3</data>
      <data key="v_systems">PS1|PS2</data>
    </node>
    <node id="n2">
      <data key="v_cluster">2</data>
      <data key="v_cluster_type">backbone</data>
      <data key="v_contigs">ctg3|ctg5</data>
      <data key="v_rep">ctg5</data>
      <data key="v_systems">PS2</data>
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

const contigGraphML = `<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="v_cluster" for="node" attr.name="cluster" attr.type="double"/>
  <key id="v_name" for="node" attr.name="name" attr.type="string"/>
  <key id="e_ani" for="edge" attr.name="ANI" attr.type="double"/>
  <graph id="G" edgedefault="undirected">
    <node id="v0">
      <data key="v_cluster">10</data>
      <data key="v_name">ctg1</data>
    </node>
    <node id="v1">
      <data key="v_cluster">10</data>
      <data key="v_name">ctg2</data>
    </node>
    <node id="v2">
      <data key="v_cluster">20</data>
      <data key="v_name">ctg3</data>
    </node>
    <edge source="v0" target="v1">
      <data key="e_ani">99.5</data>
    </edge>
  </graph>
</graphml>
`

const testFASTA = "" +
	">ctg1 alpha plasmid\n" +
	"AAAAAAAAACCCCCCCCC\n" +
	">ctg2 beta plasmid\n" +
	"GGGGGGGGTT\n" +
	">ctg3 gamma\n" +
	"ACGTACGTACGT\n" +
	">ctg_extra unused\n" +
	"TTTTGGGG\n"

func buildTestFASTA(t *testing.T, mode fastaindex.Mode) *fastaindex.T {
	t.Helper()
	idx, err := fastaindex.Build(context.Background(), strings.NewReader(testFASTA),
		fastaindex.WithMode(mode), fastaindex.WithSASampleRate(1))
	if err != nil {
		t.Fatal(err)
	}
	return idx
}

func buildSavedIndex(t *testing.T, xmlData string) *graphmlidx.T {
	t.Helper()
	ctx := context.Background()
	idx, err := graphmlidx.Build(ctx, strings.NewReader(xmlData))
	if err != nil {
		t.Fatalf("Build failed: %v", err)
	}
	path := filepath.Join(t.TempDir(), "test.gidx")
	if err := idx.Save(path); err != nil {
		t.Fatalf("Save failed: %v", err)
	}
	opened, err := graphmlidx.Open(path)
	if err != nil {
		t.Fatalf("Open failed: %v", err)
	}
	return opened
}

func TestBuildSaveOpenCounts(t *testing.T) {
	opened := buildSavedIndex(t, clusterGraphML)
	if opened.NumNodes() != 3 || opened.NumEdges() != 2 {
		t.Fatalf("unexpected graph counts: nodes=%d edges=%d", opened.NumNodes(), opened.NumEdges())
	}
	if opened.NumClusters() != 3 || opened.NumItems() != 5 {
		t.Fatalf("unexpected cluster counts: clusters=%d items=%d", opened.NumClusters(), opened.NumItems())
	}
}

func TestClusterAndItemQueries(t *testing.T) {
	opened := buildSavedIndex(t, clusterGraphML)

	members, ok := opened.ClusterMembers("1.0")
	if !ok || !slices.Equal(members, []string{"ctg2", "ctg3", "ctg4"}) {
		t.Fatalf("ClusterMembers(1.0) = %v, ok=%v", members, ok)
	}
	ci, ok := opened.ClusterInfo("0")
	if !ok || ci.MemberCount != 2 || !slices.Equal(ci.NodeIDs, []string{"n0"}) {
		t.Fatalf("ClusterInfo(0) = %+v, ok=%v", ci, ok)
	}

	cList, ok := opened.ItemClusters("ctg2")
	if !ok || len(cList) != 2 || cList[0].Name != "0" || cList[1].Name != "1" {
		t.Fatalf("ItemClusters(ctg2) = %+v, ok=%v", cList, ok)
	}

	multi := opened.ItemsWithClusterCount(2, 0)
	if len(multi) != 2 || multi[0].Name != "ctg2" || multi[1].Name != "ctg3" {
		t.Fatalf("ItemsWithClusterCount(2,0) = %+v", multi)
	}
}

func TestTopologyFilterAndStats(t *testing.T) {
	opened := buildSavedIndex(t, clusterGraphML)

	inD, outD, ok := opened.Degree("n1")
	if !ok || inD != 1 || outD != 1 {
		t.Fatalf("Degree(n1) = (%d, %d, %v)", inD, outD, ok)
	}
	nbrsOut, _ := opened.Neighbors("n1", graphmlidx.DirOut)
	nbrsBoth, _ := opened.Neighbors("n1", graphmlidx.DirBoth)
	if !slices.Equal(nbrsOut, []string{"n2"}) || !slices.Equal(nbrsBoth, []string{"n2", "n0"}) {
		t.Fatalf("Neighbors(n1) out=%v both=%v", nbrsOut, nbrsBoth)
	}

	expr, err := graphml.ParseFilter(`kind=node && attr=cluster_type:backbone`)
	if err != nil {
		t.Fatal(err)
	}
	var filteredIDs []string
	for n := range opened.FilterNodes(expr) {
		filteredIDs = append(filteredIDs, n.ID)
	}
	if !slices.Equal(filteredIDs, []string{"n0", "n2"}) {
		t.Fatalf("FilterNodes backbone got %v", filteredIDs)
	}

	st := opened.Stats()
	if st.Nodes != 3 || st.Edges != 2 || st.ConnectedComponents != 1 || st.LargestComponent != 3 {
		t.Fatalf("unexpected Stats(): %+v", st)
	}
	wantMult := []graphml.MultiplicityCount{{Clusters: 1, Items: 3}, {Clusters: 2, Items: 2}}
	if st.Clusters == nil || !slices.Equal(st.Clusters.ItemsByClusterCount, wantMult) {
		t.Fatalf("unexpected cluster multiplicity: %+v", st.Clusters)
	}
}

func TestContigNodeModeAndNoAttrs(t *testing.T) {
	ctx := context.Background()
	idx, err := graphmlidx.Build(ctx, strings.NewReader(contigGraphML), graphmlidx.WithIncludeAttrs(false))
	if err != nil {
		t.Fatalf("Build contigGraphML failed: %v", err)
	}
	var buf bytes.Buffer
	if _, err := idx.WriteTo(&buf); err != nil {
		t.Fatal(err)
	}
	reread, err := graphmlidx.Read(&buf)
	if err != nil {
		t.Fatal(err)
	}
	if reread.Meta().IncludeAttrs {
		t.Fatal("expected IncludeAttrs=false")
	}
	members, ok := reread.ClusterMembers("10")
	if !ok || !slices.Equal(members, []string{"ctg1", "ctg2"}) {
		t.Fatalf("contig-mode ClusterMembers(10) = %v, ok=%v", members, ok)
	}
	if n, ok := reread.Node("v0"); !ok || len(n.Attrs) != 0 {
		t.Fatalf("expected attrs omitted when IncludeAttrs=false, got %+v ok=%v", n, ok)
	}
}

func TestFASTAClusterAndStatsIntegration(t *testing.T) {
	idx, err := graphmlidx.Build(context.Background(), strings.NewReader(clusterGraphML))
	if err != nil {
		t.Fatal(err)
	}
	fmIdx := buildTestFASTA(t, fastaindex.ModeFMIndex)
	idIdx := buildTestFASTA(t, fastaindex.ModeIDOnly)

	rc, ok := idx.ResolveClusterMembers("1", fmIdx)
	if !ok {
		t.Fatal("expected cluster 1")
	}
	l := rc.Lengths
	wantL := [6]uint64{uint64(l.FoundInFASTA), uint64(l.MissingFromFASTA), l.TotalBases, l.MinLength, l.MaxLength, l.N50}
	if wantL != [6]uint64{2, 1, 22, 10, 12, 12} {
		t.Fatalf("unexpected ResolvedCluster lengths: %+v", l)
	}
	if rc.Members[0].Description != "beta plasmid" || !rc.Members[0].InFASTA || rc.Members[2].InFASTA {
		t.Fatalf("unexpected member resolution: %+v", rc.Members)
	}

	st := idx.StatsWithFASTA(idIdx)
	if st.Clusters == nil || st.Clusters.FASTAItemsTotal != 4 || st.Clusters.FASTAItemsMatched != 3 {
		t.Fatalf("unexpected StatsWithFASTA: %+v", st.Clusters)
	}
	if st.Clusters.ContigLengths == nil || st.Clusters.WithinClusterSpread == nil {
		t.Fatalf("expected ContigLengths and WithinClusterSpread: %+v", st.Clusters)
	}
	if st.Clusters.WithinClusterSpread.VariableClusters != 2 {
		t.Fatalf("unexpected VariableClusters: %+v", st.Clusters.WithinClusterSpread)
	}
}

func TestClusterLengthsAndSpread(t *testing.T) {
	idx, err := graphmlidx.Build(context.Background(), strings.NewReader(clusterGraphML))
	if err != nil {
		t.Fatal(err)
	}
	fmIdx := buildTestFASTA(t, fastaindex.ModeFMIndex)
	cls := idx.ClusterLengths(fmIdx)
	if len(cls) != 3 {
		t.Fatalf("got %d cluster lengths, want 3", len(cls))
	}
	// Cluster 0 has ctg1 (18bp) and ctg2 (10bp): span=8, ratio=1.8.
	if cls[0].Name != "0" || cls[0].Lengths.MinLength != 10 || cls[0].Lengths.MaxLength != 18 || cls[0].Lengths.Span != 8 {
		t.Fatalf("unexpected cluster 0 lengths: %+v", cls[0])
	}
	forC0, ok := idx.ClusterLengthsFor("0", fmIdx)
	if !ok || forC0.TotalBases != 28 {
		t.Fatalf("ClusterLengthsFor(0) = %+v, ok=%v", forC0, ok)
	}
}

func TestFASTALookupAndSequenceSearch(t *testing.T) {
	idx, err := graphmlidx.Build(context.Background(), strings.NewReader(clusterGraphML))
	if err != nil {
		t.Fatal(err)
	}
	fmIdx := buildTestFASTA(t, fastaindex.ModeFMIndex)
	idIdx := buildTestFASTA(t, fastaindex.ModeIDOnly)

	fRes := idx.LookupFASTAIndex(idIdx, true)
	if fRes.TotalClusters != 3 || fRes.MatchedClusters != 3 {
		t.Fatalf("unexpected cluster totals in LookupFASTAIndex: %+v", fRes)
	}
	if fRes.TotalFASTAEntries != 4 || fRes.MatchedInGraphML != 3 || fRes.MissingFromGraphML != 1 || len(fRes.Items) != 4 {
		t.Fatalf("unexpected LookupFASTAIndex: %+v", fRes)
	}
	wantFHist := []graphml.MultiplicityCount{{Clusters: 0, Items: 1}, {Clusters: 1, Items: 1}, {Clusters: 2, Items: 2}}
	if !slices.Equal(fRes.ItemsByClusterCount, wantFHist) {
		t.Fatalf("LookupFASTAIndex hist=%+v, want %+v", fRes.ItemsByClusterCount, wantFHist)
	}

	hits, err := idx.FindSequences([]byte("AAAAAAAAA"), fmIdx, false)
	if err != nil {
		t.Fatalf("FindSequences failed: %v", err)
	}
	if len(hits) != 1 || hits[0].Name != "ctg1" || !reflect.DeepEqual(hits[0].Clusters, []string{"0"}) {
		t.Fatalf("unexpected FindSequences hits: %+v", hits)
	}
	if _, err := idx.FindSequences([]byte("AAAA"), idIdx, false); err == nil {
		t.Fatal("expected error calling FindSequences on ID-only FASTA index")
	}
}

func TestIndexCorruptionRejected(t *testing.T) {
	idx, err := graphmlidx.Build(context.Background(), strings.NewReader(clusterGraphML))
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	if _, err := idx.WriteTo(&buf); err != nil {
		t.Fatal(err)
	}
	data := buf.Bytes()
	data[len(data)-10] ^= 0xff
	if _, err := graphmlidx.Read(bytes.NewReader(data)); !errors.Is(err, graphmlidx.ErrChecksum) {
		t.Fatalf("got err=%v, want ErrChecksum", err)
	}
	if _, err := graphmlidx.Open(filepath.Join(t.TempDir(), "missing.gidx")); !errors.Is(err, os.ErrNotExist) {
		t.Fatalf("expected os.ErrNotExist, got %v", err)
	}
}
