// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"bytes"
	"context"
	"encoding/json"
	"fmt"
	"math"
	"path/filepath"
	"slices"
	"strconv"
	"testing"

	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
)

const graphMLOraclePy = `
import collections
import json
import sys
import xml.etree.ElementTree as ET
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

NS = "{http://graphml.graphdrawing.org/xmlns}"

def strip_ns(tag):
    return tag[len(NS):] if tag.startswith(NS) else tag

def parse_graphml(path):
    tree = ET.parse(path)
    root = tree.getroot()
    keys = {}
    graph_el = None
    for child in root:
        t = strip_ns(child.tag)
        if t == "key":
            kid = child.attrib["id"]
            keys[kid] = (child.attrib.get("attr.name", kid), child.attrib.get("attr.type", "string"))
        elif t == "graph":
            graph_el = child
    default_dir = graph_el.attrib.get("edgedefault", "undirected") == "directed"
    nodes = {}
    edges = []
    for child in graph_el:
        t = strip_ns(child.tag)
        if t == "node":
            attrs = {}
            for d in child:
                if strip_ns(d.tag) == "data":
                    k = d.attrib["key"]
                    name = keys.get(k, (k, "string"))[0]
                    attrs[name] = (d.text or "").strip()
            nodes[child.attrib["id"]] = attrs
        elif t == "edge":
            attrs = {}
            for d in child:
                if strip_ns(d.tag) == "data":
                    k = d.attrib["key"]
                    name = keys.get(k, (k, "string"))[0]
                    attrs[name] = (d.text or "").strip()
            if "directed" in child.attrib:
                directed = child.attrib["directed"].lower() == "true"
            else:
                directed = default_dir
            edges.append({
                "source": child.attrib["source"],
                "target": child.attrib["target"],
                "directed": directed,
                "attrs": attrs,
            })
    return nodes, edges

def compute_topology(nodes, edges):
    verts = list(nodes.keys())
    idx = {nid: i for i, nid in enumerate(verts)}
    for e in edges:
        for ep in (e["source"], e["target"]):
            if ep not in idx:
                idx[ep] = len(verts)
                verts.append(ep)
    nv = len(verts)
    in_deg = [0] * nv
    out_deg = [0] * nv
    rows, cols = [], []
    dir_cnt, undir_cnt, loops = 0, 0, 0
    for e in edges:
        u, v = idx[e["source"]], idx[e["target"]]
        out_deg[u] += 1
        in_deg[v] += 1
        if e["directed"]:
            dir_cnt += 1
        else:
            undir_cnt += 1
        if u == v:
            loops += 1
        rows.extend([u, v])
        cols.extend([v, u])
    if nv > 0:
        adj = csr_matrix(([1] * len(rows), (rows, cols)), shape=(nv, nv))
        n_comp, labels = connected_components(adj, directed=False)
        comp_sizes = collections.Counter(labels.tolist())
        largest = max(comp_sizes.values())
    else:
        n_comp, largest = 0, 0
    explicit_idx = [idx[nid] for nid in nodes]
    degs = [in_deg[i] + out_deg[i] for i in explicit_idx]
    ins = [in_deg[i] for i in explicit_idx]
    outs = [out_deg[i] for i in explicit_idx]
    return {
        "nodes": len(nodes),
        "edges": len(edges),
        "directed_edges": dir_cnt,
        "undirected_edges": undir_cnt,
        "self_loops": loops,
        "isolated_nodes": sum(1 for d in degs if d == 0),
        "min_degree": min(degs) if degs else 0,
        "max_degree": max(degs) if degs else 0,
        "min_in_degree": min(ins) if ins else 0,
        "max_in_degree": max(ins) if ins else 0,
        "min_out_degree": min(outs) if outs else 0,
        "max_out_degree": max(outs) if outs else 0,
        "connected_components": int(n_comp),
        "largest_component": int(largest),
    }

def summarize_lengths(lengths):
    if not lengths:
        return None
    s = sorted(lengths)
    n = len(s)
    total = sum(s)
    half = (total + 1) // 2
    cum, n50 = 0, 0
    for l in reversed(s):
        cum += l
        if cum >= half:
            n50 = l
            break
    span = s[-1] - s[0]
    return {
        "found": n,
        "total_bases": total,
        "min": s[0],
        "p25": s[(n - 1) // 4],
        "median": s[(n - 1) // 2],
        "p75": s[3 * (n - 1) // 4],
        "p90": s[9 * (n - 1) // 10],
        "max": s[-1],
        "mean": total / n,
        "n50": n50,
        "span": span,
        "ratio": (s[-1] / s[0]) if s[0] > 0 else 0.0,
    }

def compute_clusters(nodes, cluster_attr, cluster_sep, member_attr, member_sep, fasta_lens):
    c_to_items = collections.defaultdict(set)
    i_to_clusters = collections.defaultdict(set)
    for nid, attrs in nodes.items():
        raw_c = attrs.get(cluster_attr, "")
        if not raw_c:
            continue
        cnames = [x.strip() for x in raw_c.split(cluster_sep) if x.strip()] if cluster_sep else [raw_c]
        if member_attr in attrs:
            items = [x.strip() for x in attrs[member_attr].split(member_sep) if x.strip()]
        else:
            items = [attrs.get("name") or nid]
        for c in cnames:
            for it in items:
                c_to_items[c].add(it)
                i_to_clusters[it].add(c)

    c_sizes = sorted(len(v) for v in c_to_items.values())
    mult_counts = collections.Counter(len(v) for v in i_to_clusters.values())
    if fasta_lens is not None:
        zero_cnt = sum(1 for k in fasta_lens if k not in i_to_clusters)
        if zero_cnt > 0:
            mult_counts[0] = zero_cnt

    res = {
        "num_clusters": len(c_to_items),
        "num_items": len(i_to_clusters),
        "total_memberships": sum(len(v) for v in c_to_items.values()),
        "min_cluster_size": c_sizes[0] if c_sizes else 0,
        "max_cluster_size": c_sizes[-1] if c_sizes else 0,
        "median_cluster_size": c_sizes[(len(c_sizes) - 1) // 2] if c_sizes else 0,
        "multi_cluster_items": sum(1 for v in i_to_clusters.values() if len(v) > 1),
        "multiplicity": {str(k): int(v) for k, v in sorted(mult_counts.items())},
        "clusters": {k: sorted(v) for k, v in c_to_items.items()},
        "items": {k: sorted(v) for k, v in i_to_clusters.items()},
    }
    if fasta_lens is not None:
        matched_lens = [fasta_lens[it] for it in i_to_clusters if it in fasta_lens]
        res["fasta_matched"] = len(matched_lens)
        res["fasta_total_bases"] = sum(matched_lens)
        res["contig_lengths"] = summarize_lengths(matched_lens)
        per_c = []
        for members in c_to_items.values():
            ls = [fasta_lens[it] for it in members if it in fasta_lens]
            if ls:
                per_c.append(summarize_lengths(ls))
        spans = sorted(x["span"] for x in per_c)
        ratios = sorted(x["ratio"] for x in per_c if x["min"] > 0)
        res["spread"] = {
            "measured": len(spans),
            "variable": sum(1 for x in spans if x > 0),
            "min_span": spans[0] if spans else 0,
            "median_span": spans[(len(spans) - 1) // 2] if spans else 0,
            "max_span": spans[-1] if spans else 0,
            "max_ratio": ratios[-1] if ratios else 0.0,
        }
    return res

def main():
    mode = sys.argv[1]
    graph_path = sys.argv[2]
    nodes, edges = parse_graphml(graph_path)
    if mode == "dump":
        print(json.dumps({"nodes": nodes, "edges": edges}, sort_keys=True))
        return
    cluster_attr = sys.argv[3]
    cluster_sep = sys.argv[4]
    member_attr = sys.argv[5]
    member_sep = sys.argv[6]
    fx_path = sys.argv[7]
    fasta_lens = None
    if fx_path:
        fasta_lens = {}
        with open(fx_path) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    fasta_lens[parts[0]] = int(parts[1])
    out = compute_topology(nodes, edges)
    out["cluster_stats"] = compute_clusters(nodes, cluster_attr, cluster_sep, member_attr, member_sep, fasta_lens)
    print(json.dumps(out))

if __name__ == "__main__":
    main()
`

type pyLengthSummary struct {
	Found      int     `json:"found"`
	TotalBases uint64  `json:"total_bases"`
	Min        uint64  `json:"min"`
	P25        uint64  `json:"p25"`
	Median     uint64  `json:"median"`
	P75        uint64  `json:"p75"`
	P90        uint64  `json:"p90"`
	Max        uint64  `json:"max"`
	Mean       float64 `json:"mean"`
	N50        uint64  `json:"n50"`
	Span       uint64  `json:"span"`
	Ratio      float64 `json:"ratio"`
}

type pyClusterOracle struct {
	NumClusters       int64               `json:"num_clusters"`
	NumItems          int64               `json:"num_items"`
	TotalMemberships  int64               `json:"total_memberships"`
	MinClusterSize    int                 `json:"min_cluster_size"`
	MaxClusterSize    int                 `json:"max_cluster_size"`
	MedianClusterSize int                 `json:"median_cluster_size"`
	MultiClusterItems int64               `json:"multi_cluster_items"`
	Multiplicity      map[string]int64    `json:"multiplicity"`
	Clusters          map[string][]string `json:"clusters"`
	Items             map[string][]string `json:"items"`
	FASTAMatched      int64               `json:"fasta_matched"`
	FASTATotalBases   uint64              `json:"fasta_total_bases"`
	ContigLengths     *pyLengthSummary    `json:"contig_lengths"`
	Spread            *struct {
		Measured   int64   `json:"measured"`
		Variable   int64   `json:"variable"`
		MinSpan    uint64  `json:"min_span"`
		MedianSpan uint64  `json:"median_span"`
		MaxSpan    uint64  `json:"max_span"`
		MaxRatio   float64 `json:"max_ratio"`
	} `json:"spread"`
}

type pyGraphOracle struct {
	Nodes               int64           `json:"nodes"`
	Edges               int64           `json:"edges"`
	DirectedEdges       int64           `json:"directed_edges"`
	UndirectedEdges     int64           `json:"undirected_edges"`
	SelfLoops           int64           `json:"self_loops"`
	IsolatedNodes       int64           `json:"isolated_nodes"`
	MinDegree           int             `json:"min_degree"`
	MaxDegree           int             `json:"max_degree"`
	MinInDegree         int             `json:"min_in_degree"`
	MaxInDegree         int             `json:"max_in_degree"`
	MinOutDegree        int             `json:"min_out_degree"`
	MaxOutDegree        int             `json:"max_out_degree"`
	ConnectedComponents int64           `json:"connected_components"`
	LargestComponent    int64           `json:"largest_component"`
	ClusterStats        pyClusterOracle `json:"cluster_stats"`
}

type graphMLFixture struct {
	name        string
	graphPath   string
	fastaPath   string
	clusterAttr string
	clusterSep  string
	memberAttr  string
	memberSep   string
}

func makeGraphMLFixtures(t *testing.T) []graphMLFixture {
	t.Helper()
	dir := t.TempDir()
	s := newSynth(77)

	// Build 14 synthetic contigs + 2 extra orphan contigs in FASTA.
	var recs []record
	for i := range 16 {
		ln := 400 + ((i*317)%9)*600
		recs = append(recs, record{
			id:  fmt.Sprintf("ctg%02d", i),
			seq: s.genome(ln),
		})
	}
	fastaPath := filepath.Join(dir, "contigs.fa")
	writeFile(t, fastaPath, fastaBytes(80, recs...))

	clusterXML := `<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="v_cluster" for="node" attr.name="cluster" attr.type="double"/>
  <key id="v_type" for="node" attr.name="cluster_type" attr.type="string"/>
  <key id="v_contigs" for="node" attr.name="contigs" attr.type="string"/>
  <key id="v_systems" for="node" attr.name="systems" attr.type="string"/>
  <key id="v_note" for="node" attr.name="note" attr.type="string"/>
  <key id="e_weight" for="edge" attr.name="weight" attr.type="double"/>
  <graph id="G" edgedefault="directed">
    <node id="n0">
      <data key="v_cluster">0</data>
      <data key="v_type">backbone</data>
      <data key="v_contigs">ctg00|ctg01|ctg02</data>
      <data key="v_systems">PS1|PS2</data>
      <data key="v_note">alpha &amp; &lt;beta&gt;</data>
    </node>
    <node id="n1">
      <data key="v_cluster">1</data>
      <data key="v_type">compound</data>
      <data key="v_contigs">ctg02|ctg03|ctg04|ctg05</data>
      <data key="v_systems">PS1|PS3</data>
      <data key="v_note">line1
line2</data>
    </node>
    <node id="n2">
      <data key="v_cluster">2</data>
      <data key="v_type">fragment</data>
      <data key="v_contigs">ctg05|ctg06|ctg07</data>
      <data key="v_systems">PS2</data>
    </node>
    <node id="n3">
      <data key="v_cluster">3</data>
      <data key="v_type">backbone</data>
      <data key="v_contigs">ctg08|ctg09|ctg10|ctg11</data>
      <data key="v_systems">PS3|PS4</data>
    </node>
    <node id="n4">
      <data key="v_cluster">4</data>
      <data key="v_type">backbone</data>
      <data key="v_contigs">ctg12|ctg13</data>
      <data key="v_systems"></data>
    </node>
    <edge source="n0" target="n1"><data key="e_weight">12.5</data></edge>
    <edge source="n1" target="n2" directed="false"><data key="e_weight">4</data></edge>
    <edge source="n2" target="n2"><data key="e_weight">1</data></edge>
    <edge source="n0" target="n3"><data key="e_weight">7</data></edge>
  </graph>
</graphml>
`
	clusterPath := filepath.Join(dir, "cluster_graph.graphml")
	writeFile(t, clusterPath, []byte(clusterXML))

	contigXML := `<?xml version="1.0" encoding="UTF-8"?>
<graphml xmlns="http://graphml.graphdrawing.org/xmlns">
  <key id="v_cluster" for="node" attr.name="cluster" attr.type="double"/>
  <key id="v_name" for="node" attr.name="name" attr.type="string"/>
  <key id="e_ani" for="edge" attr.name="ANI" attr.type="double"/>
  <graph id="C" edgedefault="undirected">
    <node id="v0"><data key="v_cluster">10</data><data key="v_name">ctg00</data></node>
    <node id="v1"><data key="v_cluster">10</data><data key="v_name">ctg01</data></node>
    <node id="v2"><data key="v_cluster">20</data><data key="v_name">ctg04</data></node>
    <node id="v3"><data key="v_cluster">20</data><data key="v_name">ctg05</data></node>
    <node id="v4"><data key="v_cluster">30</data><data key="v_name">ctg08</data></node>
    <edge source="v0" target="v1"><data key="e_ani">99.2</data></edge>
    <edge source="v2" target="v3" directed="true"><data key="e_ani">98.5</data></edge>
  </graph>
</graphml>
`
	contigPath := filepath.Join(dir, "contig_graph.graphml")
	writeFile(t, contigPath, []byte(contigXML))

	return []graphMLFixture{
		{
			name:        "cluster-graph",
			graphPath:   clusterPath,
			fastaPath:   fastaPath,
			clusterAttr: "cluster",
			memberAttr:  "contigs",
			memberSep:   "|",
		},
		{
			name:        "systems-overlapping",
			graphPath:   clusterPath,
			fastaPath:   fastaPath,
			clusterAttr: "systems",
			clusterSep:  "|",
			memberAttr:  "contigs",
			memberSep:   "|",
		},
		{
			name:        "contig-graph",
			graphPath:   contigPath,
			fastaPath:   fastaPath,
			clusterAttr: "cluster",
		},
	}
}

func runPythonOracle(t *testing.T, fx graphMLFixture, fxTabPath string) pyGraphOracle {
	t.Helper()
	dir := t.TempDir()
	script := filepath.Join(dir, "oracle.py")
	writeFile(t, script, []byte(graphMLOraclePy))
	out := runTool(t, dir, "python3", script, "stats", fx.graphPath, fx.clusterAttr, fx.clusterSep, fx.memberAttr, fx.memberSep, fxTabPath)
	var res pyGraphOracle
	if err := json.Unmarshal(out, &res); err != nil {
		t.Fatalf("decode python oracle JSON: %v\n%s", err, out)
	}
	return res
}

func runSeqkitLengths(t *testing.T, fastaPath string) string {
	t.Helper()
	return runToolTo(t, t.TempDir(), "lengths.tsv", "seqkit", "fx2tab", "--name", "--length", fastaPath)
}

func compareGraphMLStats(t *testing.T, got graphml.Stats, want pyGraphOracle) {
	t.Helper()
	if [6]int64{got.Nodes, got.Edges, got.DirectedEdges, got.UndirectedEdges, got.SelfLoops, got.IsolatedNodes} !=
		[6]int64{want.Nodes, want.Edges, want.DirectedEdges, want.UndirectedEdges, want.SelfLoops, want.IsolatedNodes} {
		t.Fatalf("topology counts mismatch:\n got=%+v\nwant=%+v", got, want)
	}
	if [2]int64{got.ConnectedComponents, got.LargestComponent} != [2]int64{want.ConnectedComponents, want.LargestComponent} {
		t.Fatalf("components mismatch: got=(%d,%d) want=(%d,%d)",
			got.ConnectedComponents, got.LargestComponent, want.ConnectedComponents, want.LargestComponent)
	}
	if [6]int{got.MinDegree, got.MaxDegree, got.MinInDegree, got.MaxInDegree, got.MinOutDegree, got.MaxOutDegree} !=
		[6]int{want.MinDegree, want.MaxDegree, want.MinInDegree, want.MaxInDegree, want.MinOutDegree, want.MaxOutDegree} {
		t.Fatalf("degree bounds mismatch:\n got=%+v\nwant=%+v", got, want)
	}
}

func compareClusterStats(t *testing.T, got *graphml.ClusterStats, want pyClusterOracle) {
	t.Helper()
	if got == nil {
		t.Fatal("expected non-nil ClusterStats")
	}
	if [4]int64{got.NumClusters, got.NumItems, got.TotalMemberships, got.MultiClusterItems} !=
		[4]int64{want.NumClusters, want.NumItems, want.TotalMemberships, want.MultiClusterItems} {
		t.Fatalf("cluster totals mismatch:\n got=%+v\nwant=%+v", got, want)
	}
	if [3]int{got.MinClusterSize, got.MaxClusterSize, got.MedianClusterSize} !=
		[3]int{want.MinClusterSize, want.MaxClusterSize, want.MedianClusterSize} {
		t.Fatalf("cluster sizes mismatch:\n got=%+v\nwant=%+v", got, want)
	}
	gotMult := map[string]int64{}
	for _, b := range got.ItemsByClusterCount {
		gotMult[strconv.Itoa(b.Clusters)] = b.Items
	}
	if len(gotMult) != len(want.Multiplicity) {
		t.Fatalf("multiplicity len mismatch: got=%v want=%v", gotMult, want.Multiplicity)
	}
	for k, wv := range want.Multiplicity {
		if gotMult[k] != wv {
			t.Errorf("multiplicity[%s]: got=%d want=%d", k, gotMult[k], wv)
		}
	}
	compareLengthStats(t, got, want)
}

func compareLengthStats(t *testing.T, got *graphml.ClusterStats, want pyClusterOracle) {
	t.Helper()
	if got.FASTAItemsMatched != want.FASTAMatched || got.FASTATotalMatchedBase != want.FASTATotalBases {
		t.Fatalf("FASTA match mismatch: got=(%d,%d) want=(%d,%d)",
			got.FASTAItemsMatched, got.FASTATotalMatchedBase, want.FASTAMatched, want.FASTATotalBases)
	}
	cl, wl := got.ContigLengths, want.ContigLengths
	if cl == nil || wl == nil {
		t.Fatalf("missing contig length summary: got=%+v want=%+v", cl, wl)
	}
	if [8]uint64{uint64(cl.FoundInFASTA), cl.TotalBases, cl.MinLength, cl.P25Length, cl.MedianLength, cl.P75Length, cl.P90Length, cl.MaxLength} !=
		[8]uint64{uint64(wl.Found), wl.TotalBases, wl.Min, wl.P25, wl.Median, wl.P75, wl.P90, wl.Max} {
		t.Fatalf("contig lengths mismatch:\n got=%+v\nwant=%+v", cl, wl)
	}
	if [2]uint64{cl.N50, cl.Span} != [2]uint64{wl.N50, wl.Span} || math.Abs(cl.MeanLength-wl.Mean) > 1e-6 || math.Abs(cl.Ratio-wl.Ratio) > 1e-6 {
		t.Fatalf("contig N50/span/mean/ratio mismatch:\n got=%+v\nwant=%+v", cl, wl)
	}
	compareSpreadStats(t, got.WithinClusterSpread, want)
}

func compareSpreadStats(t *testing.T, gs *graphml.ClusterSpreadStats, want pyClusterOracle) {
	t.Helper()
	if gs == nil || want.Spread == nil {
		t.Fatalf("missing cluster spread: got=%+v want=%+v", gs, want.Spread)
	}
	ws := want.Spread
	if [2]int64{gs.MeasuredClusters, gs.VariableClusters} != [2]int64{ws.Measured, ws.Variable} {
		t.Fatalf("cluster spread counts mismatch: got=%+v want=%+v", gs, ws)
	}
	if [2]uint64{gs.MaxSpan, gs.MedianSpan} != [2]uint64{ws.MaxSpan, ws.MedianSpan} || math.Abs(gs.MaxRatio-ws.MaxRatio) > 1e-6 {
		t.Fatalf("cluster spread span/ratio mismatch: got=%+v want=%+v", gs, ws)
	}
}

// TestGraphMLStatsAndIndexVsPythonSeqkit cross-checks streaming GraphML
// statistics and binary .gidx index queries/length distributions against an
// independent Python (xml.etree.ElementTree + scipy.sparse.csgraph) and
// seqkit oracle.
func TestGraphMLStatsAndIndexVsPythonSeqkit(t *testing.T) {
	requireTools(t, "python3", "seqkit")
	ctx := context.Background()

	for _, fx := range makeGraphMLFixtures(t) {
		t.Run(fx.name, func(t *testing.T) {
			fxTab := runSeqkitLengths(t, fx.fastaPath)
			want := runPythonOracle(t, fx, fxTab)

			fidx, err := fastaindex.Build(ctx, openData(t, fx.fastaPath), fastaindex.WithMode(fastaindex.ModeIDOnly))
			if err != nil {
				t.Fatal(err)
			}

			gotStream, err := graphml.ComputeStats(ctx, openData(t, fx.graphPath),
				graphml.WithClusterAttr(fx.clusterAttr),
				graphml.WithClusterSeparator(fx.clusterSep),
				graphml.WithMemberAttr(fx.memberAttr),
				graphml.WithMemberSeparator(fx.memberSep),
				graphml.WithFASTAIndex(fidx),
			)
			if err != nil {
				t.Fatal(err)
			}
			compareGraphMLStats(t, gotStream, want)
			compareClusterStats(t, gotStream.Clusters, want.ClusterStats)

			idx, err := graphmlidx.Build(ctx, openData(t, fx.graphPath),
				graphmlidx.WithClusterAttr(fx.clusterAttr),
				graphmlidx.WithClusterSeparator(fx.clusterSep),
				graphmlidx.WithMemberAttr(fx.memberAttr),
				graphmlidx.WithMemberSeparator(fx.memberSep),
			)
			if err != nil {
				t.Fatal(err)
			}
			idxPath := filepath.Join(t.TempDir(), "test.gidx")
			if err := idx.Save(idxPath); err != nil {
				t.Fatal(err)
			}
			reopened, err := graphmlidx.Open(idxPath)
			if err != nil {
				t.Fatal(err)
			}

			gotIdx := reopened.StatsWithFASTA(fidx)
			compareGraphMLStats(t, gotIdx, want)
			compareClusterStats(t, gotIdx.Clusters, want.ClusterStats)
			verifyIndexMembershipsVsOracle(t, reopened, want.ClusterStats)
		})
	}
}

func verifyIndexMembershipsVsOracle(t *testing.T, idx *graphmlidx.T, want pyClusterOracle) {
	t.Helper()
	for cName, wantMembers := range want.Clusters {
		gotMembers, ok := idx.ClusterMembers(cName)
		if !ok || !slices.Equal(gotMembers, wantMembers) {
			t.Errorf("cluster %q members: got=%v want=%v (ok=%v)", cName, gotMembers, wantMembers, ok)
		}
	}
	for itName, wantClusters := range want.Items {
		summaries, ok := idx.ItemClusters(itName)
		if !ok {
			t.Errorf("item %q missing from index", itName)
			continue
		}
		gotClusters := make([]string, len(summaries))
		for i, s := range summaries {
			gotClusters[i] = s.Name
		}
		if !slices.Equal(gotClusters, wantClusters) {
			t.Errorf("item %q clusters: got=%v want=%v", itName, gotClusters, wantClusters)
		}
	}
}

// TestGraphMLRoundTripVsPythonXML parses GraphML files, writes them back via
// Graph.WriteTo, and verifies with Python's xml.etree.ElementTree that every
// node, edge, directedness, and attribute survives identically.
func TestGraphMLRoundTripVsPythonXML(t *testing.T) {
	requireTools(t, "python3")
	ctx := context.Background()
	dir := t.TempDir()
	script := filepath.Join(dir, "oracle.py")
	writeFile(t, script, []byte(graphMLOraclePy))

	for _, fx := range makeGraphMLFixtures(t) {
		if fx.name == "systems-overlapping" {
			continue // same XML as cluster-graph
		}
		t.Run(fx.name, func(t *testing.T) {
			g, err := graphml.Parse(ctx, openData(t, fx.graphPath))
			if err != nil {
				t.Fatal(err)
			}
			var buf bytes.Buffer
			if _, err := g.WriteTo(&buf); err != nil {
				t.Fatal(err)
			}
			rtPath := filepath.Join(t.TempDir(), "roundtrip.graphml")
			writeFile(t, rtPath, buf.Bytes())

			origDump := string(runTool(t, dir, "python3", script, "dump", fx.graphPath))
			rtDump := string(runTool(t, dir, "python3", script, "dump", rtPath))
			if origDump != rtDump {
				t.Fatalf("round-trip XML semantic mismatch:\norig=%s\n  rt=%s", origDump, rtDump)
			}
		})
	}
}
