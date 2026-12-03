// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"fmt"
	"sort"

	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
)

// ResolvedItem combines GraphML cluster memberships with FASTA index metadata
// for a single item/contig name.
type ResolvedItem struct {
	Name        string   `json:"name"`
	InGraphML   bool     `json:"in_graphml"`
	Clusters    []string `json:"clusters,omitempty"`
	NodeIDs     []string `json:"node_ids,omitempty"`
	InFASTA     bool     `json:"in_fasta"`
	Length      uint64   `json:"length,omitempty"`
	Offset      uint64   `json:"offset,omitempty"`
	Description string   `json:"description,omitempty"`
}

// LengthSummary summarizes sequence lengths across cluster members found in a
// FASTA index.
type LengthSummary = graphml.LengthSummary

// ResolvedCluster describes a cluster together with FASTA-resolved metadata
// for every member item.
type ResolvedCluster struct {
	ClusterSummary
	Members []ResolvedItem `json:"members"`
	Lengths LengthSummary  `json:"lengths"`
}

// FASTAResolution summarizes cross-referencing a FASTA index against a
// GraphML index.
type FASTAResolution struct {
	TotalClusters       int64                       `json:"total_clusters"`
	MatchedClusters     int64                       `json:"matched_clusters"`
	TotalFASTAEntries   int64                       `json:"total_fasta_entries"`
	MatchedInGraphML    int64                       `json:"matched_in_graphml"`
	MissingFromGraphML  int64                       `json:"missing_from_graphml"`
	TotalMatchedBases   uint64                      `json:"total_matched_bases"`
	TotalMissingBases   uint64                      `json:"total_missing_bases"`
	ItemsByClusterCount []graphml.MultiplicityCount `json:"items_by_cluster_count,omitempty"`
	Items               []ResolvedItem              `json:"items,omitempty"`
}

// LookupItem resolves name in both the GraphML index t and (if non-nil) the
// FASTA index fidx. Returns found=true if name exists in either index.
func (t *T) LookupItem(name string, fidx *fastaindex.T) (ResolvedItem, bool) {
	res := ResolvedItem{Name: name}
	if iIdx, ok := t.findSortedString(t.itemName, name); ok {
		info := t.itemInfoAt(iIdx)
		res.InGraphML = true
		res.Clusters = info.Clusters
		res.NodeIDs = info.NodeIDs
	} else if vIdx, ok := t.findVertex(name); ok && t.vertDeclared[vIdx] != 0 {
		res.InGraphML = true
		res.NodeIDs = []string{t.str(t.vertID[vIdx])}
	}
	if fidx != nil {
		if entry, ok := fidx.Info(name); ok {
			res.InFASTA = true
			res.Length = entry.Length
			res.Offset = entry.Offset
			res.Description = entry.Description
		}
	}
	return res, res.InGraphML || res.InFASTA
}

// ResolveItems resolves each item name against t and optional fidx.
func (t *T) ResolveItems(names []string, fidx *fastaindex.T) []ResolvedItem {
	out := make([]ResolvedItem, len(names))
	for i, name := range names {
		out[i], _ = t.LookupItem(name, fidx)
	}
	return out
}

// ResolveClusterMembers looks up cluster in t and annotates each member with
// FASTA length, offset, and description from fidx, along with aggregate bp
// statistics.
func (t *T) ResolveClusterMembers(cluster string, fidx *fastaindex.T) (ResolvedCluster, bool) {
	cIdx, ok := t.findClusterIdx(cluster)
	if !ok {
		return ResolvedCluster{}, false
	}
	ids := t.clusterItems[t.clusterItemOff[cIdx]:t.clusterItemOff[cIdx+1]]
	members := make([]ResolvedItem, len(ids))
	for i, iid := range ids {
		name := t.str(t.itemName[iid])
		resolved, _ := t.LookupItem(name, fidx)
		members[i] = resolved
	}
	return ResolvedCluster{
		ClusterSummary: t.clusterSummaryAt(cIdx),
		Members:        members,
		Lengths:        summarizeLengths(members),
	}, true
}

func summarizeLengths(items []ResolvedItem) LengthSummary {
	lengths := make([]uint64, 0, len(items))
	var missing int
	for _, it := range items {
		if !it.InFASTA {
			missing++
			continue
		}
		lengths = append(lengths, it.Length)
	}
	return graphml.SummarizeContigLengths(lengths, missing)
}

func (t *T) itemLengthTable(fidx *fastaindex.T) ([]uint64, []bool, []uint64, int) {
	itemLens := make([]uint64, len(t.itemName))
	itemFound := make([]bool, len(t.itemName))
	matched := make([]uint64, 0, len(t.itemName))
	var missing int
	for i, itemID := range t.itemName {
		if entry, ok := fidx.Info(t.str(itemID)); ok {
			itemLens[i] = entry.Length
			itemFound[i] = true
			matched = append(matched, entry.Length)
		} else {
			missing++
		}
	}
	return itemLens, itemFound, matched, missing
}

// ClusterLengths computes contig sequence-length summaries for the named
// cluster using cached per-item lengths if supplied.
func (t *T) clusterLengthAt(cIdx uint32, itemLens []uint64, itemFound []bool) LengthSummary {
	ids := t.clusterItems[t.clusterItemOff[cIdx]:t.clusterItemOff[cIdx+1]]
	lengths := make([]uint64, 0, len(ids))
	var missing int
	for _, iid := range ids {
		if itemFound[iid] {
			lengths = append(lengths, itemLens[iid])
		} else {
			missing++
		}
	}
	return graphml.SummarizeContigLengths(lengths, missing)
}

// ClusterLengthSummary pairs a cluster summary with its member contig length
// statistics from a FASTA index.
type ClusterLengthSummary struct {
	ClusterSummary
	Lengths LengthSummary `json:"lengths"`
}

// ClusterLengths computes the member contig length distribution for every
// cluster in t using fidx in a single O(NumItems + TotalMemberships) pass.
func (t *T) ClusterLengths(fidx *fastaindex.T) []ClusterLengthSummary {
	if fidx == nil {
		return nil
	}
	itemLens, itemFound, _, _ := t.itemLengthTable(fidx)
	out := make([]ClusterLengthSummary, len(t.clusterName))
	for cIdx := range t.clusterName {
		ci := uint32(cIdx)
		out[cIdx] = ClusterLengthSummary{
			ClusterSummary: t.clusterSummaryAt(ci),
			Lengths:        t.clusterLengthAt(ci, itemLens, itemFound),
		}
	}
	return out
}

// ClusterLengthsFor returns the contig length summary for cluster using a
// cached lookup over fidx.
func (t *T) ClusterLengthsFor(cluster string, fidx *fastaindex.T) (LengthSummary, bool) {
	if fidx == nil {
		return LengthSummary{}, false
	}
	cIdx, ok := t.findClusterIdx(cluster)
	if !ok {
		return LengthSummary{}, false
	}
	ids := t.clusterItems[t.clusterItemOff[cIdx]:t.clusterItemOff[cIdx+1]]
	lengths := make([]uint64, 0, len(ids))
	var missing int
	for _, iid := range ids {
		if entry, found := fidx.Info(t.str(t.itemName[iid])); found {
			lengths = append(lengths, entry.Length)
		} else {
			missing++
		}
	}
	return graphml.SummarizeContigLengths(lengths, missing), true
}

// StatsWithFASTA computes GraphML index statistics cross-referenced against
// fidx (recording matched/missing counts, matched bases, contig length
// distributions, within-cluster spread, and FASTA entries in zero clusters).
func (t *T) StatsWithFASTA(fidx *fastaindex.T) graphml.Stats {
	s := t.Stats()
	if fidx == nil {
		return s
	}
	itemLens, itemFound, matchedLens, missing := t.itemLengthTable(fidx)
	var totalBases uint64
	for _, l := range matchedLens {
		totalBases += l
	}
	var zeroFASTA int64
	for entry := range fidx.Entries() {
		if !t.HasItem(entry.ID) {
			zeroFASTA++
		}
	}
	perCluster := make([]LengthSummary, len(t.clusterName))
	for cIdx := range t.clusterName {
		perCluster[cIdx] = t.clusterLengthAt(uint32(cIdx), itemLens, itemFound)
	}
	cs := t.computeClusterStats(zeroFASTA)
	if cs != nil {
		cs.FASTAItemsTotal = int64(fidx.NumSeqs())
		cs.FASTAItemsMatched = int64(len(matchedLens))
		cs.FASTAItemsMissing = int64(missing)
		cs.FASTATotalMatchedBase = totalBases
		ls := graphml.SummarizeContigLengths(matchedLens, missing)
		cs.ContigLengths = &ls
		cs.WithinClusterSpread = graphml.SummarizeClusterSpread(perCluster)
		s.Clusters = cs
	}
	return s
}

// LookupFASTAIndex cross-references every sequence entry in fidx against the
// GraphML index t. Set includeItems to retain per-item resolution details.
func (t *T) LookupFASTAIndex(fidx *fastaindex.T, includeItems bool) FASTAResolution {
	res := FASTAResolution{
		TotalClusters: int64(t.NumClusters()),
	}
	if fidx == nil {
		return res
	}
	buckets := make(map[int]int64)
	matchedClusters := make(map[string]struct{})
	if includeItems {
		res.Items = make([]ResolvedItem, 0, fidx.NumSeqs())
	}
	for entry := range fidx.Entries() {
		res.TotalFASTAEntries++
		it, _ := t.LookupItem(entry.ID, fidx)
		nClusters := len(it.Clusters)
		buckets[nClusters]++
		if it.InGraphML {
			res.MatchedInGraphML++
			res.TotalMatchedBases += entry.Length
			for _, cname := range it.Clusters {
				matchedClusters[cname] = struct{}{}
			}
		} else {
			res.MissingFromGraphML++
			res.TotalMissingBases += entry.Length
		}
		if includeItems {
			res.Items = append(res.Items, it)
		}
	}
	res.MatchedClusters = int64(len(matchedClusters))
	hist := make([]graphml.MultiplicityCount, 0, len(buckets))
	for k, v := range buckets {
		hist = append(hist, graphml.MultiplicityCount{Clusters: k, Items: v})
	}
	sort.Slice(hist, func(i, j int) bool { return hist[i].Clusters < hist[j].Clusters })
	res.ItemsByClusterCount = hist
	return res
}

// FindSequences locates exact sequence occurrences of seq inside fidx (which
// must be a ModeFMIndex with suffix-array samples) and resolves each hit
// contig against the GraphML index t.
func (t *T) FindSequences(seq []byte, fidx *fastaindex.T, rc bool) ([]ResolvedItem, error) {
	if fidx == nil {
		return nil, fmt.Errorf("graphml/index: nil FASTA index")
	}
	if fidx.Mode() != fastaindex.ModeFMIndex {
		return nil, fmt.Errorf("graphml/index: sequence search requires an fm FASTA index, got %s", fidx.Mode())
	}
	if fidx.SASampleRate() == 0 {
		return nil, fmt.Errorf("graphml/index: FASTA index has no suffix array samples (--sa-sample-rate=0)")
	}
	var matches []fastaindex.Match
	if rc {
		matches = fidx.LocateRC(seq, 0)
	} else {
		matches = fidx.Locate(seq, 0)
	}
	seen := make(map[string]struct{}, len(matches))
	out := make([]ResolvedItem, 0, len(matches))
	for _, m := range matches {
		if _, dup := seen[m.ID]; dup {
			continue
		}
		seen[m.ID] = struct{}{}
		it, _ := t.LookupItem(m.ID, fidx)
		out = append(out, it)
	}
	return out, nil
}
