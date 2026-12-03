// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package graphml

import (
	"context"
	"fmt"
	"io"
	"math"
	"sort"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/cmdutil/boolexpr"
)

const (
	maxTrackedUniqueValues = 4096
	topCategoricalValues   = 10
	topSizeBuckets         = 10
)

// ValueCount pairs an attribute value with its occurrence count.
type ValueCount struct {
	Value string `json:"value"`
	Count int64  `json:"count"`
}

// AttrStats summarizes a single node or edge attribute across the graph.
type AttrStats struct {
	Name         string       `json:"name"`
	Key          string       `json:"key"`
	Scope        string       `json:"scope"` // "node", "edge", or "both"
	Type         AttrType     `json:"type"`
	Count        int64        `json:"count"`
	NumericCount int64        `json:"numeric_count,omitempty"`
	Min          float64      `json:"min,omitempty"`
	Max          float64      `json:"max,omitempty"`
	Sum          float64      `json:"sum,omitempty"`
	UniqueValues int          `json:"unique_values"`
	UniqueCapped bool         `json:"unique_capped,omitempty"`
	TopValues    []ValueCount `json:"top_values,omitempty"`
}

// Mean returns the arithmetic mean of numeric values seen for a, or 0 if none.
func (a AttrStats) Mean() float64 {
	if a.NumericCount == 0 {
		return 0
	}
	return a.Sum / float64(a.NumericCount)
}

// SizeCount records how many clusters have a given member count.
type SizeCount struct {
	Size     int   `json:"size"`
	Clusters int64 `json:"clusters"`
}

// MultiplicityCount records how many distinct items belong to Clusters clusters.
type MultiplicityCount struct {
	Clusters int   `json:"clusters"`
	Items    int64 `json:"items"`
}

// LengthBucket counts sequences whose base-pair length lies in [Min, Max)
// (or >= Min when Max == 0).
type LengthBucket struct {
	Label string `json:"label"`
	Min   uint64 `json:"min"`
	Max   uint64 `json:"max,omitempty"`
	Count int64  `json:"count"`
}

// LengthSummary summarizes sequence lengths across a set of FASTA-resolved
// items.
type LengthSummary struct {
	FoundInFASTA     int            `json:"found_in_fasta"`
	MissingFromFASTA int            `json:"missing_from_fasta"`
	TotalBases       uint64         `json:"total_bases"`
	MinLength        uint64         `json:"min_length,omitempty"`
	MaxLength        uint64         `json:"max_length,omitempty"`
	MeanLength       float64        `json:"mean_length,omitempty"`
	P25Length        uint64         `json:"p25_length,omitempty"`
	MedianLength     uint64         `json:"median_length,omitempty"`
	P75Length        uint64         `json:"p75_length,omitempty"`
	P90Length        uint64         `json:"p90_length,omitempty"`
	N50              uint64         `json:"n50,omitempty"`
	Span             uint64         `json:"span,omitempty"`
	Ratio            float64        `json:"ratio,omitempty"`
	Histogram        []LengthBucket `json:"histogram,omitempty"`
}

// ClusterSpreadStats summarizes how much contig lengths vary within each
// cluster (span = max - min, ratio = max / min) across all clusters that have
// at least one FASTA-resolved member.
type ClusterSpreadStats struct {
	MeasuredClusters int64   `json:"measured_clusters"`
	VariableClusters int64   `json:"variable_clusters"`
	MinSpan          uint64  `json:"min_span"`
	MedianSpan       uint64  `json:"median_span"`
	MaxSpan          uint64  `json:"max_span"`
	MeanSpan         float64 `json:"mean_span"`
	MinRatio         float64 `json:"min_ratio"`
	MedianRatio      float64 `json:"median_ratio"`
	MaxRatio         float64 `json:"max_ratio"`
	MeanRatio        float64 `json:"mean_ratio"`
}

// ClusterStats summarizes cluster membership and item multiplicity.
type ClusterStats struct {
	ClusterAttr           string              `json:"cluster_attr"`
	ClusterSep            string              `json:"cluster_sep,omitempty"`
	MemberAttr            string              `json:"member_attr,omitempty"`
	MemberSep             string              `json:"member_sep,omitempty"`
	NameAttr              string              `json:"name_attr,omitempty"`
	NumClusters           int64               `json:"num_clusters"`
	NumItems              int64               `json:"num_items"`
	TotalMemberships      int64               `json:"total_memberships"`
	MinClusterSize        int                 `json:"min_cluster_size"`
	MaxClusterSize        int                 `json:"max_cluster_size"`
	MedianClusterSize     int                 `json:"median_cluster_size"`
	ClusterSizeHistogram  []SizeCount         `json:"cluster_size_histogram,omitempty"`
	MinClustersPerItem    int                 `json:"min_clusters_per_item"`
	MaxClustersPerItem    int                 `json:"max_clusters_per_item"`
	MultiClusterItems     int64               `json:"multi_cluster_items"`
	ItemsByClusterCount   []MultiplicityCount `json:"items_by_cluster_count,omitempty"`
	FASTAItemsTotal       int64               `json:"fasta_items_total,omitempty"`
	FASTAItemsMatched     int64               `json:"fasta_items_matched,omitempty"`
	FASTAItemsMissing     int64               `json:"fasta_items_missing,omitempty"`
	FASTATotalMatchedBase uint64              `json:"fasta_total_matched_bases,omitempty"`
	ContigLengths         *LengthSummary      `json:"contig_lengths,omitempty"`
	WithinClusterSpread   *ClusterSpreadStats `json:"within_cluster_spread,omitempty"`
}

// MeanClusterSize returns the average number of items per cluster.
func (c ClusterStats) MeanClusterSize() float64 {
	if c.NumClusters == 0 {
		return 0
	}
	return float64(c.TotalMemberships) / float64(c.NumClusters)
}

// MeanClustersPerItem returns the average number of clusters an item belongs to.
func (c ClusterStats) MeanClustersPerItem() float64 {
	if c.NumItems == 0 {
		return 0
	}
	return float64(c.TotalMemberships) / float64(c.NumItems)
}

// Stats holds aggregate topology, attribute, and optional cluster statistics
// for a GraphML dataset.
type Stats struct {
	Nodes               int64         `json:"nodes"`
	Edges               int64         `json:"edges"`
	FilteredOut         int64         `json:"filtered_out"`
	DirectedEdges       int64         `json:"directed_edges"`
	UndirectedEdges     int64         `json:"undirected_edges"`
	SelfLoops           int64         `json:"self_loops"`
	IsolatedNodes       int64         `json:"isolated_nodes"`
	MinDegree           int           `json:"min_degree"`
	MaxDegree           int           `json:"max_degree"`
	MinInDegree         int           `json:"min_in_degree"`
	MaxInDegree         int           `json:"max_in_degree"`
	MinOutDegree        int           `json:"min_out_degree"`
	MaxOutDegree        int           `json:"max_out_degree"`
	ConnectedComponents int64         `json:"connected_components"`
	LargestComponent    int64         `json:"largest_component"`
	Attributes          []AttrStats   `json:"attributes,omitempty"`
	Clusters            *ClusterStats `json:"clusters,omitempty"`
}

// MeanDegree returns the average total degree across all nodes (2*Edges/Nodes
// when nodes were present and edges fall on those nodes).
func (s *Stats) MeanDegree() float64 {
	if s.Nodes == 0 {
		return 0
	}
	return float64(2*s.Edges) / float64(s.Nodes)
}

// String returns a human-readable summary of the GraphML statistics.
func (s *Stats) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "nodes: %d  edges: %d", s.Nodes, s.Edges)
	if s.FilteredOut > 0 {
		fmt.Fprintf(&sb, " (filtered out: %d)", s.FilteredOut)
	}
	fmt.Fprintf(&sb, "\nedges: directed=%d undirected=%d self_loops=%d",
		s.DirectedEdges, s.UndirectedEdges, s.SelfLoops)
	fmt.Fprintf(&sb, "\ndegree: min=%d max=%d mean=%.2f in=[%d..%d] out=[%d..%d] isolated=%d",
		s.MinDegree, s.MaxDegree, s.MeanDegree(), s.MinInDegree, s.MaxInDegree, s.MinOutDegree, s.MaxOutDegree, s.IsolatedNodes)
	fmt.Fprintf(&sb, "\ncomponents: count=%d largest=%d", s.ConnectedComponents, s.LargestComponent)
	for _, a := range s.Attributes {
		fmt.Fprintf(&sb, "\nattr %s (%s, %s): count=%d unique=%d", a.Name, a.Scope, a.Type, a.Count, a.UniqueValues)
		if a.UniqueCapped {
			sb.WriteString("+")
		}
		if a.NumericCount > 0 {
			fmt.Fprintf(&sb, " min=%.4g max=%.4g mean=%.4g", a.Min, a.Max, a.Mean())
		}
	}
	if c := s.Clusters; c != nil {
		appendClusterStatsString(&sb, c)
	}
	return sb.String()
}

func appendClusterStatsString(sb *strings.Builder, c *ClusterStats) {
	fmt.Fprintf(sb, "\nclusters (%s): count=%d items=%d memberships=%d",
		c.ClusterAttr, c.NumClusters, c.NumItems, c.TotalMemberships)
	fmt.Fprintf(sb, "\ncluster_size: min=%d max=%d median=%d mean=%.2f",
		c.MinClusterSize, c.MaxClusterSize, c.MedianClusterSize, c.MeanClusterSize())
	fmt.Fprintf(sb, "\nclusters_per_item: min=%d max=%d mean=%.2f multi_cluster_items=%d",
		c.MinClustersPerItem, c.MaxClustersPerItem, c.MeanClustersPerItem(), c.MultiClusterItems)
	if len(c.ItemsByClusterCount) > 0 {
		sb.WriteString("\nitem_multiplicity:")
		for _, m := range c.ItemsByClusterCount {
			fmt.Fprintf(sb, " %dc=%d", m.Clusters, m.Items)
		}
	}
	if c.FASTAItemsTotal > 0 {
		fmt.Fprintf(sb, "\nfasta_index: total=%d matched=%d missing=%d matched_bases=%d",
			c.FASTAItemsTotal, c.FASTAItemsMatched, c.FASTAItemsMissing, c.FASTATotalMatchedBase)
	}
	if cl := c.ContigLengths; cl != nil && cl.FoundInFASTA > 0 {
		fmt.Fprintf(sb, "\ncontig_lengths_bp: min=%d p25=%d median=%d p75=%d p90=%d max=%d mean=%.1f n50=%d span=%d ratio=%.2f",
			cl.MinLength, cl.P25Length, cl.MedianLength, cl.P75Length, cl.P90Length, cl.MaxLength, cl.MeanLength, cl.N50, cl.Span, cl.Ratio)
		if len(cl.Histogram) > 0 {
			sb.WriteString("\ncontig_length_bins:")
			for _, b := range cl.Histogram {
				fmt.Fprintf(sb, " %s=%d", b.Label, b.Count)
			}
		}
	}
	if sp := c.WithinClusterSpread; sp != nil && sp.MeasuredClusters > 0 {
		fmt.Fprintf(sb, "\nwithin_cluster_spread: clusters=%d variable=%d span=[min=%d median=%d max=%d mean=%.1f] ratio=[min=%.2f median=%.2f max=%.2f mean=%.2f]",
			sp.MeasuredClusters, sp.VariableClusters, sp.MinSpan, sp.MedianSpan, sp.MaxSpan, sp.MeanSpan,
			sp.MinRatio, sp.MedianRatio, sp.MaxRatio, sp.MeanRatio)
	}
}

type statsExtra struct {
	clusterAttr     string
	clusterSep      string
	memberAttr      string
	memberSep       string
	nameAttr        string
	autoCluster     bool
	disableTopology bool
	fastaIdx        *index.T
}

// StatsOption configures [ComputeStats] and [ScanStats].
type StatsOption func(*statsConfig)

type statsConfig struct {
	base  streamutil.StatsOptions[Option]
	extra statsExtra
}

func defaultStatsConfig() statsConfig {
	return statsConfig{
		extra: statsExtra{
			memberSep:   "|",
			autoCluster: true,
		},
	}
}

// WithFilter applies expr to each record before including it in the statistics.
func WithFilter(expr boolexpr.T) StatsOption {
	return func(c *statsConfig) { c.base.SetFilter(expr) }
}

// WithFilterExpr parses expr using [ParseFilter] and applies it before
// computing statistics.
func WithFilterExpr(expr string) StatsOption {
	return func(c *statsConfig) { c.base.SetFilterExpr(expr) }
}

// WithGraphMLOptions passes additional [Option] values to [NewScanner] when
// invoked by [ComputeStats].
func WithGraphMLOptions(opts ...Option) StatsOption {
	return func(c *statsConfig) { c.base.AddFormatOptions(opts...) }
}

// WithClusterAttr selects the node attribute identifying clusters (for example
// "cluster" or "systems"). When empty and auto-detection is enabled, a node
// attribute named "cluster" is detected automatically.
func WithClusterAttr(attr string) StatsOption {
	return func(c *statsConfig) { c.extra.clusterAttr = attr }
}

// WithClusterSeparator splits multi-valued cluster attributes on sep (for
// example "|" for "systems").
func WithClusterSeparator(sep string) StatsOption {
	return func(c *statsConfig) { c.extra.clusterSep = sep }
}

// WithMemberAttr selects a delimited node attribute listing cluster members
// (for example "contigs"). When empty and auto-detection is enabled, a node
// attribute named "contigs" is used if present; otherwise each node's item
// name comes from WithNameAttr (defaulting to "name" or the node ID).
func WithMemberAttr(attr string) StatsOption {
	return func(c *statsConfig) { c.extra.memberAttr = attr }
}

// WithMemberSeparator sets the delimiter splitting WithMemberAttr (default "|").
func WithMemberSeparator(sep string) StatsOption {
	return func(c *statsConfig) { c.extra.memberSep = sep }
}

// WithNameAttr selects the node attribute used as the item/contig name when
// MemberAttr is not present (defaulting to "name", then Node.ID).
func WithNameAttr(attr string) StatsOption {
	return func(c *statsConfig) { c.extra.nameAttr = attr }
}

// WithAutoDetectCluster enables or disables automatic detection of "cluster"
// and "contigs" node attributes (default true).
func WithAutoDetectCluster(v bool) StatsOption {
	return func(c *statsConfig) { c.extra.autoCluster = v }
}

// WithTopologyStats enables or disables per-node degree and connected
// component computation (default true).
func WithTopologyStats(v bool) StatsOption {
	return func(c *statsConfig) { c.extra.disableTopology = !v }
}

// WithFASTAIndex attaches a FASTA index for cross-referencing item/contig
// names and computing sequence base coverage.
func WithFASTAIndex(idx *index.T) StatsOption {
	return func(c *statsConfig) { c.extra.fastaIdx = idx }
}

// ComputeStats streams records from r and computes aggregate graph, attribute,
// and optional cluster statistics.
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error) {
	cfg, err := resolveStatsConfig(opts)
	if err != nil {
		return Stats{}, err
	}
	sc := NewScanner(r, cfg.base.FormatOpts...)
	defer func() { _ = sc.Close() }()
	return scanStats(ctx, sc, cfg)
}

// ScanStats consumes records from sc and computes aggregate graph, attribute,
// and optional cluster statistics.
func ScanStats(ctx context.Context, sc *stream.Scanner[Record], opts ...StatsOption) (Stats, error) {
	cfg, err := resolveStatsConfig(opts)
	if err != nil {
		return Stats{}, err
	}
	return scanStats(ctx, sc, cfg)
}

func resolveStatsConfig(opts []StatsOption) (statsConfig, error) {
	cfg := defaultStatsConfig()
	for _, fn := range opts {
		fn(&cfg)
	}
	baseOpts := []func(*streamutil.StatsOptions[Option]){
		func(o *streamutil.StatsOptions[Option]) { *o = cfg.base },
	}
	resolved, err := streamutil.ResolveStatsOptions(baseOpts, ParseFilter)
	if err != nil {
		return statsConfig{}, err
	}
	cfg.base = resolved
	return cfg, nil
}

func scanStats(ctx context.Context, sc *stream.Scanner[Record], cfg statsConfig) (Stats, error) {
	acc := newStatsAccumulator(cfg.extra)
	filteredOut, err := streamutil.ScanFiltered(ctx, sc, cfg.base.Filter(), acc.add)
	if err != nil {
		return Stats{}, err
	}
	out := acc.finalize()
	out.FilteredOut = filteredOut
	return out, nil
}

type attrAcc struct {
	name         string
	key          string
	sawNode      bool
	sawEdge      bool
	typ          AttrType
	count        int64
	numericCount int64
	minVal       float64
	maxVal       float64
	sum          float64
	values       map[string]int64
	uniqueCapped bool
}

type membershipPair struct {
	cluster uint32
	item    uint32
}

type statsAccumulator struct {
	extra statsExtra

	stats Stats

	attrs     map[string]*attrAcc
	attrOrder []string

	// Topology structures (indexed by dense vertex ID).
	vertexIdx    map[string]uint32
	explicitNode []bool
	inDeg        []int
	outDeg       []int
	ufParent     []uint32
	ufSize       []uint32

	// Cluster structures.
	seenClusterAttr bool
	seenMemberAttr  bool
	clusterMap      map[string]uint32
	clusterNames    []string
	itemMap         map[string]uint32
	itemNames       []string
	memberships     []membershipPair
}

func newStatsAccumulator(extra statsExtra) *statsAccumulator {
	a := &statsAccumulator{
		extra:      extra,
		attrs:      make(map[string]*attrAcc),
		clusterMap: make(map[string]uint32),
		itemMap:    make(map[string]uint32),
	}
	if !extra.disableTopology {
		a.vertexIdx = make(map[string]uint32)
	}
	return a
}

func (a *statsAccumulator) add(rec Record) {
	if rec.Kind == KindNode {
		a.addNode(rec.Node)
		return
	}
	a.addEdge(rec.Edge, rec.Directed)
}

func (a *statsAccumulator) addNode(n Node) {
	a.stats.Nodes++
	a.recordAttrs(true, n.Attrs)
	if !a.extra.disableTopology {
		idx := a.ensureVertex(n.ID)
		a.explicitNode[idx] = true
	}
	a.recordClusterMemberships(n)
}

func (a *statsAccumulator) addEdge(e Edge, directed bool) {
	a.stats.Edges++
	if directed {
		a.stats.DirectedEdges++
	} else {
		a.stats.UndirectedEdges++
	}
	if e.Source == e.Target {
		a.stats.SelfLoops++
	}
	a.recordAttrs(false, e.Attrs)
	if !a.extra.disableTopology {
		u := a.ensureVertex(e.Source)
		v := a.ensureVertex(e.Target)
		a.outDeg[u]++
		a.inDeg[v]++
		a.union(u, v)
	}
}

func (a *statsAccumulator) ensureVertex(id string) uint32 {
	if idx, ok := a.vertexIdx[id]; ok {
		return idx
	}
	idx := uint32(len(a.ufParent))
	a.vertexIdx[id] = idx
	a.explicitNode = append(a.explicitNode, false)
	a.inDeg = append(a.inDeg, 0)
	a.outDeg = append(a.outDeg, 0)
	a.ufParent = append(a.ufParent, idx)
	a.ufSize = append(a.ufSize, 1)
	return idx
}

func (a *statsAccumulator) find(x uint32) uint32 {
	for a.ufParent[x] != x {
		a.ufParent[x] = a.ufParent[a.ufParent[x]]
		x = a.ufParent[x]
	}
	return x
}

func (a *statsAccumulator) union(x, y uint32) {
	rx, ry := a.find(x), a.find(y)
	if rx == ry {
		return
	}
	if a.ufSize[rx] < a.ufSize[ry] {
		rx, ry = ry, rx
	}
	a.ufParent[ry] = rx
	a.ufSize[rx] += a.ufSize[ry]
}

func (a *statsAccumulator) recordAttrs(isNode bool, attrs []Attr) {
	for _, at := range attrs {
		if isNode {
			switch at.Name {
			case "cluster":
				a.seenClusterAttr = true
			case "contigs":
				a.seenMemberAttr = true
			}
		}
		acc, ok := a.attrs[at.Name]
		if !ok {
			acc = &attrAcc{
				name:   at.Name,
				key:    at.Key,
				typ:    at.Type,
				values: make(map[string]int64),
			}
			a.attrs[at.Name] = acc
			a.attrOrder = append(a.attrOrder, at.Name)
		}
		if isNode {
			acc.sawNode = true
		} else {
			acc.sawEdge = true
		}
		acc.count++
		if acc.typ == TypeString && at.Type != TypeString {
			acc.typ = at.Type
		}
		if fv, err := at.Float(); err == nil && !math.IsNaN(fv) && !math.IsInf(fv, 0) {
			if acc.numericCount == 0 {
				acc.minVal, acc.maxVal = fv, fv
			} else {
				acc.minVal = min(acc.minVal, fv)
				acc.maxVal = max(acc.maxVal, fv)
			}
			acc.numericCount++
			acc.sum += fv
		}
		if _, exists := acc.values[at.Value]; exists {
			acc.values[at.Value]++
		} else if len(acc.values) < maxTrackedUniqueValues {
			acc.values[at.Value] = 1
		} else {
			acc.uniqueCapped = true
		}
	}
}

func (a *statsAccumulator) recordClusterMemberships(n Node) {
	cAttr := a.extra.clusterAttr
	if cAttr == "" {
		if !a.extra.autoCluster {
			return
		}
		cAttr = "cluster"
	}
	rawCluster, ok := n.Value(cAttr)
	if !ok {
		return
	}
	clusters := SplitAttr(rawCluster, a.extra.clusterSep)
	if len(clusters) == 0 {
		return
	}
	var items []string
	if mAttr := a.extra.memberAttr; mAttr != "" {
		items = n.Split(mAttr, a.extra.memberSep)
	} else if a.extra.autoCluster {
		if v, hasContigs := n.Value("contigs"); hasContigs {
			items = SplitAttr(v, a.extra.memberSep)
		} else {
			items = []string{nodeItemName(n, a.extra.nameAttr)}
		}
	} else {
		items = []string{nodeItemName(n, a.extra.nameAttr)}
	}
	for _, cName := range clusters {
		cid := internDense(a.clusterMap, &a.clusterNames, cName)
		for _, itemName := range items {
			iid := internDense(a.itemMap, &a.itemNames, itemName)
			a.memberships = append(a.memberships, membershipPair{cluster: cid, item: iid})
		}
	}
}

func nodeItemName(n Node, nameAttr string) string {
	if nameAttr != "" {
		if v, ok := n.Value(nameAttr); ok && v != "" {
			return v
		}
		return n.ID
	}
	if v, ok := n.Value("name"); ok && v != "" {
		return v
	}
	return n.ID
}

func internDense(m map[string]uint32, names *[]string, val string) uint32 {
	if id, ok := m[val]; ok {
		return id
	}
	id := uint32(len(*names))
	m[val] = id
	*names = append(*names, val)
	return id
}

func (a *statsAccumulator) finalize() Stats {
	s := a.stats
	a.finalizeTopology(&s)
	s.Attributes = a.finalizeAttrs()
	s.Clusters = a.finalizeClusters()
	return s
}

func (a *statsAccumulator) finalizeTopology(s *Stats) {
	if a.extra.disableTopology || len(a.ufParent) == 0 {
		return
	}
	hasExplicit := a.stats.Nodes > 0
	first := true
	seenRoots := make(map[uint32]struct{})
	for i := range a.ufParent {
		if r := a.find(uint32(i)); true {
			if _, ok := seenRoots[r]; !ok {
				seenRoots[r] = struct{}{}
				s.ConnectedComponents++
				s.LargestComponent = max(s.LargestComponent, int64(a.ufSize[r]))
			}
		}
		if hasExplicit && !a.explicitNode[i] {
			continue
		}
		deg := a.inDeg[i] + a.outDeg[i]
		if deg == 0 {
			s.IsolatedNodes++
		}
		if first {
			first = false
			s.MinDegree, s.MaxDegree = deg, deg
			s.MinInDegree, s.MaxInDegree = a.inDeg[i], a.inDeg[i]
			s.MinOutDegree, s.MaxOutDegree = a.outDeg[i], a.outDeg[i]
		} else {
			s.MinDegree = min(s.MinDegree, deg)
			s.MaxDegree = max(s.MaxDegree, deg)
			s.MinInDegree = min(s.MinInDegree, a.inDeg[i])
			s.MaxInDegree = max(s.MaxInDegree, a.inDeg[i])
			s.MinOutDegree = min(s.MinOutDegree, a.outDeg[i])
			s.MaxOutDegree = max(s.MaxOutDegree, a.outDeg[i])
		}
	}
}

func (a *statsAccumulator) finalizeAttrs() []AttrStats {
	out := make([]AttrStats, 0, len(a.attrOrder))
	for _, name := range a.attrOrder {
		acc := a.attrs[name]
		scope := "node"
		if acc.sawNode && acc.sawEdge {
			scope = "both"
		} else if acc.sawEdge {
			scope = "edge"
		}
		as := AttrStats{
			Name:         acc.name,
			Key:          acc.key,
			Scope:        scope,
			Type:         acc.typ,
			Count:        acc.count,
			NumericCount: acc.numericCount,
			Min:          acc.minVal,
			Max:          acc.maxVal,
			Sum:          acc.sum,
			UniqueValues: len(acc.values),
			UniqueCapped: acc.uniqueCapped,
		}
		if len(acc.values) > 0 {
			vals := make([]ValueCount, 0, len(acc.values))
			for v, c := range acc.values {
				vals = append(vals, ValueCount{Value: v, Count: c})
			}
			sort.Slice(vals, func(i, j int) bool {
				if vals[i].Count != vals[j].Count {
					return vals[i].Count > vals[j].Count
				}
				return vals[i].Value < vals[j].Value
			})
			if len(vals) > topCategoricalValues {
				vals = vals[:topCategoricalValues]
			}
			as.TopValues = vals
		}
		out = append(out, as)
	}
	return out
}

func (a *statsAccumulator) finalizeClusters() *ClusterStats {
	if len(a.memberships) == 0 {
		return nil
	}
	cAttr := a.extra.clusterAttr
	if cAttr == "" && a.seenClusterAttr {
		cAttr = "cluster"
	}
	mAttr := a.extra.memberAttr
	if mAttr == "" && a.extra.autoCluster && a.seenMemberAttr {
		mAttr = "contigs"
	}
	cs := &ClusterStats{
		ClusterAttr: cAttr,
		ClusterSep:  a.extra.clusterSep,
		MemberAttr:  mAttr,
		MemberSep:   a.extra.memberSep,
		NameAttr:    a.extra.nameAttr,
	}

	// Deduplicate (cluster, item) pairs and aggregate cluster sizes.
	sort.Slice(a.memberships, func(i, j int) bool {
		if a.memberships[i].cluster != a.memberships[j].cluster {
			return a.memberships[i].cluster < a.memberships[j].cluster
		}
		return a.memberships[i].item < a.memberships[j].item
	})
	dedup := a.memberships[:0]
	for _, p := range a.memberships {
		if len(dedup) == 0 || dedup[len(dedup)-1] != p {
			dedup = append(dedup, p)
		}
	}

	cs.TotalMemberships = int64(len(dedup))
	cs.NumClusters = int64(len(a.clusterNames))
	cs.NumItems = int64(len(a.itemNames))

	// Cluster sizes.
	cSizes := make([]int, len(a.clusterNames))
	for _, p := range dedup {
		cSizes[p.cluster]++
	}
	SummarizeClusterSizes(cs, cSizes)

	// Per-item cluster counts.
	iCounts := make([]int, len(a.itemNames))
	for _, p := range dedup {
		iCounts[p.item]++
	}
	zeroFASTA := a.finalizeFASTAClusters(cs, dedup)
	SummarizeItemMultiplicity(cs, iCounts, zeroFASTA)
	return cs
}

func (a *statsAccumulator) finalizeFASTAClusters(cs *ClusterStats, dedup []membershipPair) int64 {
	if a.extra.fastaIdx == nil {
		return 0
	}
	cs.FASTAItemsTotal = int64(a.extra.fastaIdx.NumSeqs())
	itemLens := make([]uint64, len(a.itemNames))
	itemFound := make([]bool, len(a.itemNames))
	matchedLens := make([]uint64, 0, len(a.itemNames))
	for i, item := range a.itemNames {
		if entry, ok := a.extra.fastaIdx.Info(item); ok {
			cs.FASTAItemsMatched++
			cs.FASTATotalMatchedBase += entry.Length
			itemLens[i] = entry.Length
			itemFound[i] = true
			matchedLens = append(matchedLens, entry.Length)
		} else {
			cs.FASTAItemsMissing++
		}
	}
	if len(matchedLens) > 0 || cs.FASTAItemsMissing > 0 {
		ls := SummarizeContigLengths(matchedLens, int(cs.FASTAItemsMissing))
		cs.ContigLengths = &ls
	}
	cs.WithinClusterSpread = summarizeDedupClusterSpread(dedup, itemLens, itemFound)

	var zeroFASTA int64
	for e := range a.extra.fastaIdx.Entries() {
		if _, ok := a.itemMap[e.ID]; !ok {
			zeroFASTA++
		}
	}
	return zeroFASTA
}

func summarizeDedupClusterSpread(dedup []membershipPair, itemLens []uint64, itemFound []bool) *ClusterSpreadStats {
	if len(dedup) == 0 {
		return nil
	}
	var perCluster []LengthSummary
	var clusterLens []uint64
	var missing int
	curCluster := dedup[0].cluster
	flush := func() {
		if len(clusterLens) > 0 {
			perCluster = append(perCluster, SummarizeContigLengths(clusterLens, missing))
		}
		clusterLens = clusterLens[:0]
		missing = 0
	}
	for _, p := range dedup {
		if p.cluster != curCluster {
			flush()
			curCluster = p.cluster
		}
		if itemFound[p.item] {
			clusterLens = append(clusterLens, itemLens[p.item])
		} else {
			missing++
		}
	}
	flush()
	return SummarizeClusterSpread(perCluster)
}

var defaultLengthBins = []struct {
	label string
	min   uint64
	max   uint64
}{
	{"<1kb", 0, 1000},
	{"1kb-5kb", 1000, 5000},
	{"5kb-10kb", 5000, 10000},
	{"10kb-50kb", 10000, 50000},
	{"50kb-100kb", 50000, 100000},
	{"100kb-500kb", 100000, 500000},
	{">=500kb", 500000, 0},
}

// SummarizeContigLengths computes min/max/mean/percentiles/N50/span/ratio and
// a size-bin histogram across lengths.
func SummarizeContigLengths(lengths []uint64, missing int) LengthSummary {
	summary := LengthSummary{
		FoundInFASTA:     len(lengths),
		MissingFromFASTA: missing,
	}
	if len(lengths) == 0 {
		return summary
	}
	sorted := append([]uint64(nil), lengths...)
	sort.Slice(sorted, func(i, j int) bool { return sorted[i] < sorted[j] })

	var total uint64
	for _, l := range sorted {
		total += l
	}
	n := len(sorted)
	summary.TotalBases = total
	summary.MinLength = sorted[0]
	summary.MaxLength = sorted[n-1]
	summary.MeanLength = float64(total) / float64(n)
	summary.P25Length = sorted[(n-1)/4]
	summary.MedianLength = sorted[(n-1)/2]
	summary.P75Length = sorted[3*(n-1)/4]
	summary.P90Length = sorted[9*(n-1)/10]
	summary.Span = summary.MaxLength - summary.MinLength
	if summary.MinLength > 0 {
		summary.Ratio = float64(summary.MaxLength) / float64(summary.MinLength)
	}
	summary.N50 = computeN50(sorted, total)
	summary.Histogram = binLengths(sorted)
	return summary
}

func computeN50(sorted []uint64, total uint64) uint64 {
	half := (total + 1) / 2
	var cum uint64
	for i := len(sorted) - 1; i >= 0; i-- {
		cum += sorted[i]
		if cum >= half {
			return sorted[i]
		}
	}
	return 0
}

func binLengths(sorted []uint64) []LengthBucket {
	counts := make([]int64, len(defaultLengthBins))
	for _, l := range sorted {
		for i, b := range defaultLengthBins {
			if l >= b.min && (b.max == 0 || l < b.max) {
				counts[i]++
				break
			}
		}
	}
	out := make([]LengthBucket, 0, len(defaultLengthBins))
	for i, b := range defaultLengthBins {
		if counts[i] == 0 {
			continue
		}
		out = append(out, LengthBucket{
			Label: b.label,
			Min:   b.min,
			Max:   b.max,
			Count: counts[i],
		})
	}
	return out
}

// SummarizeClusterSpread aggregates per-cluster bp span (max-min) and ratio
// (max/min) distributions across clusters.
func SummarizeClusterSpread(perCluster []LengthSummary) *ClusterSpreadStats {
	spans := make([]uint64, 0, len(perCluster))
	ratios := make([]float64, 0, len(perCluster))
	var sumSpan uint64
	var sumRatio float64
	var variable int64

	for _, ls := range perCluster {
		if ls.FoundInFASTA == 0 {
			continue
		}
		if ls.Span > 0 {
			variable++
		}
		spans = append(spans, ls.Span)
		sumSpan += ls.Span
		if ls.MinLength > 0 {
			ratios = append(ratios, ls.Ratio)
			sumRatio += ls.Ratio
		}
	}
	if len(spans) == 0 {
		return nil
	}
	sort.Slice(spans, func(i, j int) bool { return spans[i] < spans[j] })
	sort.Float64s(ratios)

	sp := &ClusterSpreadStats{
		MeasuredClusters: int64(len(spans)),
		VariableClusters: variable,
		MinSpan:          spans[0],
		MedianSpan:       spans[(len(spans)-1)/2],
		MaxSpan:          spans[len(spans)-1],
		MeanSpan:         float64(sumSpan) / float64(len(spans)),
	}
	if len(ratios) > 0 {
		sp.MinRatio = ratios[0]
		sp.MedianRatio = ratios[(len(ratios)-1)/2]
		sp.MaxRatio = ratios[len(ratios)-1]
		sp.MeanRatio = sumRatio / float64(len(ratios))
	}
	return sp
}

// SummarizeClusterSizes populates size min/max/median and top size buckets on
// cs from per-cluster member counts.
func SummarizeClusterSizes(cs *ClusterStats, sizes []int) {
	if len(sizes) == 0 {
		return
	}
	sorted := append([]int(nil), sizes...)
	sort.Ints(sorted)
	cs.MinClusterSize = sorted[0]
	cs.MaxClusterSize = sorted[len(sorted)-1]
	cs.MedianClusterSize = sorted[(len(sorted)-1)/2]

	buckets := make(map[int]int64)
	for _, sz := range sorted {
		buckets[sz]++
	}
	sc := make([]SizeCount, 0, len(buckets))
	for sz, cnt := range buckets {
		sc = append(sc, SizeCount{Size: sz, Clusters: cnt})
	}
	sort.Slice(sc, func(i, j int) bool { return sc[i].Size < sc[j].Size })
	if len(sc) > topSizeBuckets {
		sc = sc[:topSizeBuckets]
	}
	cs.ClusterSizeHistogram = sc
}

// SummarizeItemMultiplicity populates item multiplicity fields on cs from the
// per-item cluster counts, optionally including zeroClusterItems (e.g. FASTA
// sequences absent from all clusters) as a Clusters=0 bucket.
func SummarizeItemMultiplicity(cs *ClusterStats, counts []int, zeroClusterItems int64) {
	if len(counts) == 0 && zeroClusterItems == 0 {
		return
	}
	buckets := make(map[int]int64)
	first := true
	for _, cnt := range counts {
		if first {
			first = false
			cs.MinClustersPerItem, cs.MaxClustersPerItem = cnt, cnt
		} else {
			cs.MinClustersPerItem = min(cs.MinClustersPerItem, cnt)
			cs.MaxClustersPerItem = max(cs.MaxClustersPerItem, cnt)
		}
		if cnt > 1 {
			cs.MultiClusterItems++
		}
		buckets[cnt]++
	}
	if zeroClusterItems > 0 {
		buckets[0] = zeroClusterItems
	}
	hist := make([]MultiplicityCount, 0, len(buckets))
	for k, v := range buckets {
		hist = append(hist, MultiplicityCount{Clusters: k, Items: v})
	}
	sort.Slice(hist, func(i, j int) bool { return hist[i].Clusters < hist[j].Clusters })
	cs.ItemsByClusterCount = hist
}
