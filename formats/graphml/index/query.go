// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"iter"
	"sort"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/graphml"
	"cloudeng.io/cmdutil/boolexpr"
)

// Direction selects edge traversal direction in [T.Neighbors].
type Direction uint8

const (
	// DirOut traverses outgoing edges (source -> target).
	DirOut Direction = iota
	// DirIn traverses incoming edges (target <- source).
	DirIn
	// DirBoth traverses both outgoing and incoming edges.
	DirBoth
)

// Meta returns the clustering and GraphML metadata captured when t was built.
func (t *T) Meta() ClusterMeta { return t.meta }

// Keys returns the GraphML <key> definitions stored in t.
func (t *T) Keys() []graphml.Key { return append([]graphml.Key(nil), t.keys...) }

// NumNodes returns the number of explicitly declared <node> elements.
func (t *T) NumNodes() int { return t.declaredNodes }

// NumEdges returns the total number of edges in t.
func (t *T) NumEdges() int { return len(t.edgeSrc) }

// NumClusters returns the number of indexed clusters.
func (t *T) NumClusters() int { return len(t.clusterName) }

// NumItems returns the number of distinct indexed items/contigs across all clusters.
func (t *T) NumItems() int { return len(t.itemName) }

func (t *T) findVertex(id string) (uint32, bool) {
	n := len(t.vertOrder)
	pos := sort.Search(n, func(i int) bool {
		return t.str(t.vertID[t.vertOrder[i]]) >= id
	})
	if pos < n && t.str(t.vertID[t.vertOrder[pos]]) == id {
		return t.vertOrder[pos], true
	}
	return 0, false
}

func (t *T) findSortedString(table []uint32, target string) (uint32, bool) {
	n := len(table)
	pos := sort.Search(n, func(i int) bool {
		return t.str(table[i]) >= target
	})
	if pos < n && t.str(table[pos]) == target {
		return uint32(pos), true
	}
	return 0, false
}

func (t *T) findClusterIdx(cluster string) (uint32, bool) {
	if idx, ok := t.findSortedString(t.clusterName, cluster); ok {
		return idx, true
	}
	trimmed := strings.TrimSpace(cluster)
	if trimmed != cluster {
		if idx, ok := t.findSortedString(t.clusterName, trimmed); ok {
			return idx, true
		}
	}
	// Fallback between integer "1" and igraph float string "1.0".
	if f, err := strconv.ParseFloat(trimmed, 64); err == nil && float64(int64(f)) == f {
		intForm := strconv.FormatInt(int64(f), 10)
		if idx, ok := t.findSortedString(t.clusterName, intForm); ok {
			return idx, true
		}
		if idx, ok := t.findSortedString(t.clusterName, intForm+".0"); ok {
			return idx, true
		}
	}
	return 0, false
}

func (t *T) nodeAttrs(vIdx uint32) []graphml.Attr {
	if !t.meta.IncludeAttrs || int(vIdx)+1 >= len(t.nodeAttrOff) {
		return nil
	}
	lo, hi := t.nodeAttrOff[vIdx], t.nodeAttrOff[vIdx+1]
	return t.materializeAttrs(t.nodeAttrSchema[lo:hi], t.nodeAttrVal[lo:hi])
}

func (t *T) edgeAttrs(eIdx uint32) []graphml.Attr {
	if !t.meta.IncludeAttrs || int(eIdx)+1 >= len(t.edgeAttrOff) {
		return nil
	}
	lo, hi := t.edgeAttrOff[eIdx], t.edgeAttrOff[eIdx+1]
	return t.materializeAttrs(t.edgeAttrSchema[lo:hi], t.edgeAttrVal[lo:hi])
}

func (t *T) materializeAttrs(schemas, vals []uint32) []graphml.Attr {
	if len(schemas) == 0 {
		return nil
	}
	out := make([]graphml.Attr, len(schemas))
	for i, sIdx := range schemas {
		sc := t.schemas[sIdx]
		out[i] = graphml.Attr{
			Key:   t.str(sc.key),
			Name:  t.str(sc.name),
			Type:  sc.typ,
			Value: t.str(vals[i]),
		}
	}
	return out
}

func (t *T) vertexToNode(vIdx uint32) graphml.Node {
	return graphml.Node{
		ID:    t.str(t.vertID[vIdx]),
		Attrs: t.nodeAttrs(vIdx),
	}
}

func (t *T) edgeToEdge(eIdx uint32) (graphml.Edge, bool) {
	flags := t.edgeFlags[eIdx]
	dir := (flags & 1) != 0
	var dirPtr *bool
	if (flags & 2) != 0 {
		d := dir
		dirPtr = &d
	}
	return graphml.Edge{
		ID:       t.str(t.edgeID[eIdx]),
		Source:   t.str(t.vertID[t.edgeSrc[eIdx]]),
		Target:   t.str(t.vertID[t.edgeDst[eIdx]]),
		Directed: dirPtr,
		Attrs:    t.edgeAttrs(eIdx),
	}, dir
}

// Node looks up an explicitly declared <node> by its GraphML ID.
func (t *T) Node(id string) (graphml.Node, bool) {
	vIdx, ok := t.findVertex(id)
	if !ok || t.vertDeclared[vIdx] == 0 {
		return graphml.Node{}, false
	}
	return t.vertexToNode(vIdx), true
}

// Nodes returns an iterator over all declared nodes in input order.
func (t *T) Nodes() iter.Seq[graphml.Node] {
	return func(yield func(graphml.Node) bool) {
		for vIdx := range t.vertID {
			if t.vertDeclared[vIdx] == 0 {
				continue
			}
			if !yield(t.vertexToNode(uint32(vIdx))) {
				return
			}
		}
	}
}

// Edges returns an iterator over all edges in input order.
func (t *T) Edges() iter.Seq[graphml.Edge] {
	return func(yield func(graphml.Edge) bool) {
		for eIdx := range t.edgeSrc {
			e, _ := t.edgeToEdge(uint32(eIdx))
			if !yield(e) {
				return
			}
		}
	}
}

// FilterNodes yields all declared nodes matching expr.
func (t *T) FilterNodes(expr boolexpr.T) iter.Seq[graphml.Node] {
	return func(yield func(graphml.Node) bool) {
		hasFilter := !expr.IsEmpty()
		var rec graphml.Record
		rec.Kind = graphml.KindNode
		rec.GraphID = t.meta.GraphID
		rec.Directed = t.meta.EdgeDefault == graphml.Directed
		for vIdx := range t.vertID {
			if t.vertDeclared[vIdx] == 0 {
				continue
			}
			node := t.vertexToNode(uint32(vIdx))
			if hasFilter {
				rec.Node = node
				if !expr.Eval(&rec) {
					continue
				}
			}
			if !yield(node) {
				return
			}
		}
	}
}

// FilterEdges yields all edges matching expr.
func (t *T) FilterEdges(expr boolexpr.T) iter.Seq[graphml.Edge] {
	return func(yield func(graphml.Edge) bool) {
		hasFilter := !expr.IsEmpty()
		var rec graphml.Record
		rec.Kind = graphml.KindEdge
		rec.GraphID = t.meta.GraphID
		for eIdx := range t.edgeSrc {
			edge, dir := t.edgeToEdge(uint32(eIdx))
			if hasFilter {
				rec.Directed = dir
				rec.Edge = edge
				if !expr.Eval(&rec) {
					continue
				}
			}
			if !yield(edge) {
				return
			}
		}
	}
}

// Degree returns the in-degree and out-degree of nodeID.
func (t *T) Degree(nodeID string) (inDeg, outDeg int, ok bool) {
	vIdx, found := t.findVertex(nodeID)
	if !found || t.vertDeclared[vIdx] == 0 {
		return 0, 0, false
	}
	return int(t.inOff[vIdx+1] - t.inOff[vIdx]), int(t.outOff[vIdx+1] - t.outOff[vIdx]), true
}

// OutEdges returns the outgoing edges from nodeID.
func (t *T) OutEdges(nodeID string) ([]graphml.Edge, bool) {
	vIdx, ok := t.findVertex(nodeID)
	if !ok || t.vertDeclared[vIdx] == 0 {
		return nil, false
	}
	eIDs := t.outEdges[t.outOff[vIdx]:t.outOff[vIdx+1]]
	out := make([]graphml.Edge, len(eIDs))
	for i, eIdx := range eIDs {
		out[i], _ = t.edgeToEdge(eIdx)
	}
	return out, true
}

// InEdges returns the incoming edges targeting nodeID.
func (t *T) InEdges(nodeID string) ([]graphml.Edge, bool) {
	vIdx, ok := t.findVertex(nodeID)
	if !ok || t.vertDeclared[vIdx] == 0 {
		return nil, false
	}
	eIDs := t.inEdges[t.inOff[vIdx]:t.inOff[vIdx+1]]
	out := make([]graphml.Edge, len(eIDs))
	for i, eIdx := range eIDs {
		out[i], _ = t.edgeToEdge(eIdx)
	}
	return out, true
}

// Neighbors returns the deduplicated neighbor node IDs of nodeID in the given
// direction.
func (t *T) Neighbors(nodeID string, dir Direction) ([]string, bool) {
	vIdx, ok := t.findVertex(nodeID)
	if !ok || t.vertDeclared[vIdx] == 0 {
		return nil, false
	}
	seen := make(map[uint32]struct{})
	var out []string
	addNeighbor := func(u uint32) {
		if _, dup := seen[u]; dup {
			return
		}
		seen[u] = struct{}{}
		out = append(out, t.str(t.vertID[u]))
	}
	if dir == DirOut || dir == DirBoth {
		for _, eIdx := range t.outEdges[t.outOff[vIdx]:t.outOff[vIdx+1]] {
			addNeighbor(t.edgeDst[eIdx])
		}
	}
	if dir == DirIn || dir == DirBoth {
		for _, eIdx := range t.inEdges[t.inOff[vIdx]:t.inOff[vIdx+1]] {
			addNeighbor(t.edgeSrc[eIdx])
		}
	}
	return out, true
}

// ClusterSummary describes metadata for a cluster without expanding all members.
type ClusterSummary struct {
	Name        string         `json:"name"`
	MemberCount int            `json:"member_count"`
	NodeIDs     []string       `json:"node_ids,omitempty"`
	NodeAttrs   []graphml.Attr `json:"attrs,omitempty"`
}

// ClusterInfo describes a cluster along with all of its member items.
type ClusterInfo struct {
	ClusterSummary
	Members []string `json:"members"`
}

// ItemInfo describes an indexed item/contig and all clusters it belongs to.
type ItemInfo struct {
	Name     string   `json:"name"`
	Clusters []string `json:"clusters"`
	NodeIDs  []string `json:"node_ids,omitempty"`
}

// HasCluster reports whether cluster is present in t.
func (t *T) HasCluster(cluster string) bool {
	_, ok := t.findClusterIdx(cluster)
	return ok
}

func (t *T) clusterSummaryAt(cIdx uint32) ClusterSummary {
	nIDs := t.clusterNodes[t.clusterNodeOff[cIdx]:t.clusterNodeOff[cIdx+1]]
	nodeNames := make([]string, len(nIDs))
	for i, vIdx := range nIDs {
		nodeNames[i] = t.str(t.vertID[vIdx])
	}
	var attrs []graphml.Attr
	if len(nIDs) == 1 {
		attrs = t.nodeAttrs(nIDs[0])
	}
	return ClusterSummary{
		Name:        t.str(t.clusterName[cIdx]),
		MemberCount: int(t.clusterItemOff[cIdx+1] - t.clusterItemOff[cIdx]),
		NodeIDs:     nodeNames,
		NodeAttrs:   attrs,
	}
}

// ClusterMembers returns the sorted list of member items in cluster.
func (t *T) ClusterMembers(cluster string) ([]string, bool) {
	cIdx, ok := t.findClusterIdx(cluster)
	if !ok {
		return nil, false
	}
	ids := t.clusterItems[t.clusterItemOff[cIdx]:t.clusterItemOff[cIdx+1]]
	out := make([]string, len(ids))
	for i, iid := range ids {
		out[i] = t.str(t.itemName[iid])
	}
	return out, true
}

// ClusterInfo returns metadata and member items for cluster.
func (t *T) ClusterInfo(cluster string) (ClusterInfo, bool) {
	cIdx, ok := t.findClusterIdx(cluster)
	if !ok {
		return ClusterInfo{}, false
	}
	ids := t.clusterItems[t.clusterItemOff[cIdx]:t.clusterItemOff[cIdx+1]]
	members := make([]string, len(ids))
	for i, iid := range ids {
		members[i] = t.str(t.itemName[iid])
	}
	return ClusterInfo{
		ClusterSummary: t.clusterSummaryAt(cIdx),
		Members:        members,
	}, true
}

// Clusters returns an iterator over all indexed cluster summaries in sorted
// cluster-name order.
func (t *T) Clusters() iter.Seq[ClusterSummary] {
	return func(yield func(ClusterSummary) bool) {
		for cIdx := range t.clusterName {
			if !yield(t.clusterSummaryAt(uint32(cIdx))) {
				return
			}
		}
	}
}

// HasItem reports whether item/contig name exists in t.
func (t *T) HasItem(item string) bool {
	_, ok := t.findSortedString(t.itemName, item)
	return ok
}

// ItemClusters returns summaries for every cluster containing item.
func (t *T) ItemClusters(item string) ([]ClusterSummary, bool) {
	iIdx, ok := t.findSortedString(t.itemName, item)
	if !ok {
		return nil, false
	}
	cIDs := t.itemClusters[t.itemClusterOff[iIdx]:t.itemClusterOff[iIdx+1]]
	out := make([]ClusterSummary, len(cIDs))
	for i, cIdx := range cIDs {
		out[i] = t.clusterSummaryAt(cIdx)
	}
	return out, true
}

func (t *T) itemInfoAt(iIdx uint32) ItemInfo {
	cIDs := t.itemClusters[t.itemClusterOff[iIdx]:t.itemClusterOff[iIdx+1]]
	clusters := make([]string, len(cIDs))
	for i, cIdx := range cIDs {
		clusters[i] = t.str(t.clusterName[cIdx])
	}
	nIDs := t.itemNodes[t.itemNodeOff[iIdx]:t.itemNodeOff[iIdx+1]]
	var nodes []string
	if len(nIDs) > 0 {
		nodes = make([]string, len(nIDs))
		for i, vIdx := range nIDs {
			nodes[i] = t.str(t.vertID[vIdx])
		}
	}
	return ItemInfo{
		Name:     t.str(t.itemName[iIdx]),
		Clusters: clusters,
		NodeIDs:  nodes,
	}
}

// Items returns an iterator over all indexed items in lexicographic order.
func (t *T) Items() iter.Seq[ItemInfo] {
	return func(yield func(ItemInfo) bool) {
		for iIdx := range t.itemName {
			if !yield(t.itemInfoAt(uint32(iIdx))) {
				return
			}
		}
	}
}

// ItemsWithClusterCount returns all items belonging to between minClusters and
// maxClusters clusters (inclusive; maxClusters <= 0 leaves the upper bound
// open).
func (t *T) ItemsWithClusterCount(minClusters, maxClusters int) []ItemInfo {
	var out []ItemInfo
	for iIdx := range t.itemName {
		cnt := int(t.itemClusterOff[iIdx+1] - t.itemClusterOff[iIdx])
		if cnt < minClusters {
			continue
		}
		if maxClusters > 0 && cnt > maxClusters {
			continue
		}
		out = append(out, t.itemInfoAt(uint32(iIdx)))
	}
	return out
}

// Stats computes aggregate graph, connected-component, and cluster
// multiplicity statistics directly from the binary index in O(V + E + C + I)
// time.
func (t *T) Stats() graphml.Stats {
	s := graphml.Stats{
		Nodes: int64(t.declaredNodes),
		Edges: int64(len(t.edgeSrc)),
	}
	for eIdx := range t.edgeSrc {
		if (t.edgeFlags[eIdx] & 1) != 0 {
			s.DirectedEdges++
		} else {
			s.UndirectedEdges++
		}
		if t.edgeSrc[eIdx] == t.edgeDst[eIdx] {
			s.SelfLoops++
		}
	}
	t.computeIndexTopology(&s)
	s.Clusters = t.computeClusterStats(0)
	return s
}

func (t *T) computeIndexTopology(s *graphml.Stats) {
	nv := len(t.vertID)
	if nv == 0 {
		return
	}
	parent := make([]uint32, nv)
	size := make([]uint32, nv)
	for i := range nv {
		parent[i] = uint32(i)
		size[i] = 1
	}
	find := func(x uint32) uint32 {
		for parent[x] != x {
			parent[x] = parent[parent[x]]
			x = parent[x]
		}
		return x
	}
	for eIdx := range t.edgeSrc {
		rx, ry := find(t.edgeSrc[eIdx]), find(t.edgeDst[eIdx])
		if rx == ry {
			continue
		}
		if size[rx] < size[ry] {
			rx, ry = ry, rx
		}
		parent[ry] = rx
		size[rx] += size[ry]
	}

	seenRoots := make(map[uint32]struct{})
	hasExplicit := t.declaredNodes > 0
	first := true
	for i := range nv {
		r := find(uint32(i))
		if _, ok := seenRoots[r]; !ok {
			seenRoots[r] = struct{}{}
			s.ConnectedComponents++
			s.LargestComponent = max(s.LargestComponent, int64(size[r]))
		}
		if hasExplicit && t.vertDeclared[i] == 0 {
			continue
		}
		inD := int(t.inOff[i+1] - t.inOff[i])
		outD := int(t.outOff[i+1] - t.outOff[i])
		deg := inD + outD
		if deg == 0 {
			s.IsolatedNodes++
		}
		if first {
			first = false
			s.MinDegree, s.MaxDegree = deg, deg
			s.MinInDegree, s.MaxInDegree = inD, inD
			s.MinOutDegree, s.MaxOutDegree = outD, outD
		} else {
			s.MinDegree = min(s.MinDegree, deg)
			s.MaxDegree = max(s.MaxDegree, deg)
			s.MinInDegree = min(s.MinInDegree, inD)
			s.MaxInDegree = max(s.MaxInDegree, inD)
			s.MinOutDegree = min(s.MinOutDegree, outD)
			s.MaxOutDegree = max(s.MaxOutDegree, outD)
		}
	}
}

func (t *T) computeClusterStats(zeroFASTA int64) *graphml.ClusterStats {
	nc := len(t.clusterName)
	ni := len(t.itemName)
	if nc == 0 && zeroFASTA == 0 {
		return nil
	}
	cs := &graphml.ClusterStats{
		ClusterAttr:      t.meta.ClusterAttr,
		ClusterSep:       t.meta.ClusterSep,
		MemberAttr:       t.meta.MemberAttr,
		MemberSep:        t.meta.MemberSep,
		NameAttr:         t.meta.NameAttr,
		NumClusters:      int64(nc),
		NumItems:         int64(ni),
		TotalMemberships: int64(len(t.clusterItems)),
	}
	cSizes := make([]int, nc)
	for i := range nc {
		cSizes[i] = int(t.clusterItemOff[i+1] - t.clusterItemOff[i])
	}
	graphml.SummarizeClusterSizes(cs, cSizes)

	iCounts := make([]int, ni)
	for i := range ni {
		iCounts[i] = int(t.itemClusterOff[i+1] - t.itemClusterOff[i])
	}
	graphml.SummarizeItemMultiplicity(cs, iCounts, zeroFASTA)
	return cs
}
