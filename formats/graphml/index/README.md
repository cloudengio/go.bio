# Package [cloudeng.io/bio/formats/graphml/index](https://pkg.go.dev/cloudeng.io/bio/formats/graphml/index?tab=doc)

```go
import cloudeng.io/bio/formats/graphml/index
```

Package index builds, serializes, and queries a compact binary index (.gidx)
for GraphML files.

An index stores a deduplicated string arena, node and edge attribute schemas
and values in Compressed Sparse Row (CSR) layout, directed/undirected CSR
adjacency lists, and a bidirectional bipartite index mapping clusters to
member items (e.g. contigs) and items back to all clusters they belong to.
Files are integrity-checked with a CRC-32C (Castagnoli) checksum on load.

Queries include O(log N) lookups for cluster members, item-to-cluster
memberships, item multiplicity histograms ("how many items are in
how many clusters"), attribute filtering via [graphml.ParseFilter],
connected components, and cross-referencing against a FASTA sequence index
(cloudeng.io/bio/formats/fasta/index.T).

## Variables
### ErrChecksum
```go
ErrChecksum = errors.New("graphml/index: index file checksum mismatch")

```
ErrChecksum is returned by [Read] when an index file fails its CRC-32C
check.



## Types
### Type ClusterInfo
```go
type ClusterInfo struct {
	ClusterSummary
	Members []string `json:"members"`
}
```
ClusterInfo describes a cluster along with all of its member items.


### Type ClusterLengthSummary
```go
type ClusterLengthSummary struct {
	ClusterSummary
	Lengths LengthSummary `json:"lengths"`
}
```
ClusterLengthSummary pairs a cluster summary with its member contig length
statistics from a FASTA index.


### Type ClusterMeta
```go
type ClusterMeta struct {
	GraphID      string              `json:"graph_id,omitempty"`
	EdgeDefault  graphml.EdgeDefault `json:"edgedefault"`
	ClusterAttr  string              `json:"cluster_attr,omitempty"`
	ClusterSep   string              `json:"cluster_sep,omitempty"`
	MemberAttr   string              `json:"member_attr,omitempty"`
	MemberSep    string              `json:"member_sep,omitempty"`
	NameAttr     string              `json:"name_attr,omitempty"`
	IncludeAttrs bool                `json:"include_attrs"`
}
```
ClusterMeta describes how clusters and items were indexed from GraphML.


### Type ClusterSummary
```go
type ClusterSummary struct {
	Name        string         `json:"name"`
	MemberCount int            `json:"member_count"`
	NodeIDs     []string       `json:"node_ids,omitempty"`
	NodeAttrs   []graphml.Attr `json:"attrs,omitempty"`
}
```
ClusterSummary describes metadata for a cluster without expanding all
members.


### Type Direction
```go
type Direction uint8
```
Direction selects edge traversal direction in [T.Neighbors].

### Constants
### DirOut, DirIn, DirBoth
```go
const (
	// DirOut traverses outgoing edges (source -> target).
	DirOut Direction = iota
	// DirIn traverses incoming edges (target <- source).
	DirIn
	// DirBoth traverses both outgoing and incoming edges.
	DirBoth
)
```




### Type FASTAResolution
```go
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
```
FASTAResolution summarizes cross-referencing a FASTA index against a GraphML
index.


### Type ItemInfo
```go
type ItemInfo struct {
	Name     string   `json:"name"`
	Clusters []string `json:"clusters"`
	NodeIDs  []string `json:"node_ids,omitempty"`
}
```
ItemInfo describes an indexed item/contig and all clusters it belongs to.


### Type LengthSummary
```go
type LengthSummary = graphml.LengthSummary
```
LengthSummary summarizes sequence lengths across cluster members found in a
FASTA index.


### Type Option
```go
type Option func(*buildConfig)
```
Option configures [Build].

### Functions

```go
func WithAutoDetectCluster(v bool) Option
```
WithAutoDetectCluster enables or disables auto-detection of "cluster" and
"contigs" node attributes (default true).


```go
func WithClusterAttr(attr string) Option
```
WithClusterAttr selects the node attribute identifying clusters (for example
"cluster" or "systems"). When unset and [WithAutoDetectCluster] is enabled,
a node attribute named "cluster" is detected automatically.


```go
func WithClusterSeparator(sep string) Option
```
WithClusterSeparator splits multi-valued cluster attributes on sep.


```go
func WithGraphMLOptions(opts ...graphml.Option) Option
```
WithGraphMLOptions passes additional options to [graphml.NewReader].


```go
func WithIncludeAttrs(v bool) Option
```
WithIncludeAttrs controls whether all node and edge attributes are stored
in the binary index (default true). Setting false omits general attribute
tables while retaining graph topology and cluster/item memberships.


```go
func WithMemberAttr(attr string) Option
```
WithMemberAttr selects a delimited node attribute listing cluster members
(for example "contigs"). When unset and [WithAutoDetectCluster] is enabled,
"contigs" is used if present on nodes.


```go
func WithMemberSeparator(sep string) Option
```
WithMemberSeparator sets the delimiter splitting MemberAttr (default "|").


```go
func WithNameAttr(attr string) Option
```
WithNameAttr selects the node attribute used as the item name when no member
list attribute applies (defaulting to "name", then Node.ID).




### Type ResolvedCluster
```go
type ResolvedCluster struct {
	ClusterSummary
	Members []ResolvedItem `json:"members"`
	Lengths LengthSummary  `json:"lengths"`
}
```
ResolvedCluster describes a cluster together with FASTA-resolved metadata
for every member item.


### Type ResolvedItem
```go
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
```
ResolvedItem combines GraphML cluster memberships with FASTA index metadata
for a single item/contig name.


### Type T
```go
type T struct {
	// contains filtered or unexported fields
}
```
T is an in-memory binary GraphML index supporting fast topology, attribute,
cluster, item, and FASTA cross-reference queries.

### Functions

```go
func Build(ctx context.Context, r io.Reader, opts ...Option) (*T, error)
```
Build streams GraphML records from r and constructs a binary index *T.


```go
func Open(path string) (*T, error)
```
Open reads and verifies a GraphML binary index from path.


```go
func Read(r io.Reader) (*T, error)
```
Read deserializes a binary index from r and verifies its CRC-32C checksum
and structural invariants.



### Methods

```go
func (t *T) ClusterInfo(cluster string) (ClusterInfo, bool)
```
ClusterInfo returns metadata and member items for cluster.


```go
func (t *T) ClusterLengths(fidx *fastaindex.T) []ClusterLengthSummary
```
ClusterLengths computes the member contig length distribution for every
cluster in t using fidx in a single O(NumItems + TotalMemberships) pass.


```go
func (t *T) ClusterLengthsFor(cluster string, fidx *fastaindex.T) (LengthSummary, bool)
```
ClusterLengthsFor returns the contig length summary for cluster using a
cached lookup over fidx.


```go
func (t *T) ClusterMembers(cluster string) ([]string, bool)
```
ClusterMembers returns the sorted list of member items in cluster.


```go
func (t *T) Clusters() iter.Seq[ClusterSummary]
```
Clusters returns an iterator over all indexed cluster summaries in sorted
cluster-name order.


```go
func (t *T) Degree(nodeID string) (inDeg, outDeg int, ok bool)
```
Degree returns the in-degree and out-degree of nodeID.


```go
func (t *T) Edges() iter.Seq[graphml.Edge]
```
Edges returns an iterator over all edges in input order.


```go
func (t *T) FilterEdges(expr boolexpr.T) iter.Seq[graphml.Edge]
```
FilterEdges yields all edges matching expr.


```go
func (t *T) FilterNodes(expr boolexpr.T) iter.Seq[graphml.Node]
```
FilterNodes yields all declared nodes matching expr.


```go
func (t *T) FindSequences(seq []byte, fidx *fastaindex.T, rc bool) ([]ResolvedItem, error)
```
FindSequences locates exact sequence occurrences of seq inside fidx (which
must be a ModeFMIndex with suffix-array samples) and resolves each hit
contig against the GraphML index t.


```go
func (t *T) HasCluster(cluster string) bool
```
HasCluster reports whether cluster is present in t.


```go
func (t *T) HasItem(item string) bool
```
HasItem reports whether item/contig name exists in t.


```go
func (t *T) InEdges(nodeID string) ([]graphml.Edge, bool)
```
InEdges returns the incoming edges targeting nodeID.


```go
func (t *T) ItemClusters(item string) ([]ClusterSummary, bool)
```
ItemClusters returns summaries for every cluster containing item.


```go
func (t *T) Items() iter.Seq[ItemInfo]
```
Items returns an iterator over all indexed items in lexicographic order.


```go
func (t *T) ItemsWithClusterCount(minClusters, maxClusters int) []ItemInfo
```
ItemsWithClusterCount returns all items belonging to between minClusters
and maxClusters clusters (inclusive; maxClusters <= 0 leaves the upper bound
open).


```go
func (t *T) Keys() []graphml.Key
```
Keys returns the GraphML <key> definitions stored in t.


```go
func (t *T) LookupFASTAIndex(fidx *fastaindex.T, includeItems bool) FASTAResolution
```
LookupFASTAIndex cross-references every sequence entry in fidx against the
GraphML index t. Set includeItems to retain per-item resolution details.


```go
func (t *T) LookupItem(name string, fidx *fastaindex.T) (ResolvedItem, bool)
```
LookupItem resolves name in both the GraphML index t and (if non-nil) the
FASTA index fidx. Returns found=true if name exists in either index.


```go
func (t *T) Meta() ClusterMeta
```
Meta returns the clustering and GraphML metadata captured when t was built.


```go
func (t *T) Neighbors(nodeID string, dir Direction) ([]string, bool)
```
Neighbors returns the deduplicated neighbor node IDs of nodeID in the given
direction.


```go
func (t *T) Node(id string) (graphml.Node, bool)
```
Node looks up an explicitly declared <node> by its GraphML ID.


```go
func (t *T) Nodes() iter.Seq[graphml.Node]
```
Nodes returns an iterator over all declared nodes in input order.


```go
func (t *T) NumClusters() int
```
NumClusters returns the number of indexed clusters.


```go
func (t *T) NumEdges() int
```
NumEdges returns the total number of edges in t.


```go
func (t *T) NumItems() int
```
NumItems returns the number of distinct indexed items/contigs across all
clusters.


```go
func (t *T) NumNodes() int
```
NumNodes returns the number of explicitly declared <node> elements.


```go
func (t *T) OutEdges(nodeID string) ([]graphml.Edge, bool)
```
OutEdges returns the outgoing edges from nodeID.


```go
func (t *T) ResolveClusterMembers(cluster string, fidx *fastaindex.T) (ResolvedCluster, bool)
```
ResolveClusterMembers looks up cluster in t and annotates each member with
FASTA length, offset, and description from fidx, along with aggregate bp
statistics.


```go
func (t *T) ResolveItems(names []string, fidx *fastaindex.T) []ResolvedItem
```
ResolveItems resolves each item name against t and optional fidx.


```go
func (t *T) Save(path string) error
```
Save writes the index atomically to path with mode 0644 and a synced rename.


```go
func (t *T) Stats() graphml.Stats
```
Stats computes aggregate graph, connected-component, and cluster
multiplicity statistics directly from the binary index in O(V + E + C + I)
time.


```go
func (t *T) StatsWithFASTA(fidx *fastaindex.T) graphml.Stats
```
StatsWithFASTA computes GraphML index statistics cross-referenced against
fidx (recording matched/missing counts, matched bases, contig length
distributions, within-cluster spread, and FASTA entries in zero clusters).


```go
func (t *T) WriteTo(w io.Writer) (int64, error)
```
WriteTo serializes the binary GraphML index followed by a CRC-32C checksum.







