# Package [cloudeng.io/bio/formats/graphml](https://pkg.go.dev/cloudeng.io/bio/formats/graphml?tab=doc)

```go
import cloudeng.io/bio/formats/graphml
```

Package graphml provides streaming parsing, writing, boolean filtering,
and aggregate statistics for GraphML files.

Input streams are decoded token-by-token using [Reader] and [NewScanner]
in O(1) memory with respect to the number of nodes and edges, making it
suitable for multi-gigabyte GraphML graphs as well as cluster graphs.
For small or medium graphs that fit in memory, [Parse] loads the complete
graph into a [Graph] value.

Filtering reuses cloudeng.io/cmdutil/boolexpr via [NewFilterParser] and
[ParseFilter], including FASTA sequence-ID membership checks backed by
cloudeng.io/bio/formats/fasta/index. Aggregate statistics via [ComputeStats]
summarize graph topology, per-attribute distributions, connected components,
cluster sizes, item-to-cluster multiplicity, and optional FASTA index
cross-references.

For repeated queries, cluster/item lookups, and cross-referencing against a
FASTA index, see cloudeng.io/bio/formats/graphml/index.

## Variables
### ErrInvalidXML, ErrUnexpectedElement, ErrMissingAttr, ErrInvalidAttr
```go
ErrInvalidXML = errors.New("graphml: invalid XML")
ErrUnexpectedElement = errors.New("graphml: unexpected element")
ErrMissingAttr = errors.New("graphml: missing required XML attribute")
ErrInvalidAttr = errors.New("graphml: invalid attribute value")

```
Sentinel errors returned (wrapped) by GraphML parsers and writers.



## Functions
### Func Iter
```go
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[Record, error]
```
Iter returns a single-use iterator over [Record] values from r.

### Func NewFilterParser
```go
func NewFilterParser(opts ...FilterOption) *boolexpr.Parser
```
NewFilterParser returns a [boolexpr.Parser] pre-populated with operands for
filtering GraphML [Record] values:
  - kind=<node|edge>: match element kind
  - id=<glob>, id-re=<regexp>, id-in=<fidx>: match Node.ID or Edge.ID
  - source=<glob>, source-re=<regexp>, source-in=<fidx>: match Edge.Source
  - target=<glob>, target-re=<regexp>, target-in=<fidx>: match Edge.Target
  - endpoint=<glob>, endpoint-re=<regexp>, endpoint-in=<fidx>: match either
    Edge.Source or Edge.Target
  - directed=<true|false>: match edge directedness
  - has-attr=<name>: true if the element carries attribute name (by
    attr.name or key id)
  - attr=<name>[:[==|!=|>=|<=|>|<]<value>]: match attribute by presence,
    string equality, or numeric comparison
  - attr-glob=<name>:<glob>, attr-re=<name>:<regexp>: match attribute value
    by glob or regexp
  - attr-contains=<name>:<item>: match delimited item inside an attribute
    (default sep "|")
  - attr-in=<name>:<fidx>: true if attribute value exists in the FASTA index
  - member-in=<name>:<fidx>: true if any delimited item of attribute exists
    in the FASTA index

### Func NewScanner
```go
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[Record]
```
NewScanner returns a [stream.Scanner] yielding [Record] values from r.

### Func ParseFilter
```go
func ParseFilter(expr string) (boolexpr.T, error)
```
ParseFilter parses a boolean filter expression for GraphML records using
[NewFilterParser].

### Func SplitAttr
```go
func SplitAttr(val, sep string) []string
```
SplitAttr splits val on sep, trimming surrounding whitespace from each
non-empty token.

### Func SummarizeClusterSizes
```go
func SummarizeClusterSizes(cs *ClusterStats, sizes []int)
```
SummarizeClusterSizes populates size min/max/median and top size buckets on
cs from per-cluster member counts.

### Func SummarizeItemMultiplicity
```go
func SummarizeItemMultiplicity(cs *ClusterStats, counts []int, zeroClusterItems int64)
```
SummarizeItemMultiplicity populates item multiplicity fields on cs from
the per-item cluster counts, optionally including zeroClusterItems (e.g.
FASTA sequences absent from all clusters) as a Clusters=0 bucket.

### Func WriteFooter
```go
func WriteFooter(w io.Writer) (int64, error)
```
WriteFooter writes the closing </graph> and </graphml> tags to w.

### Func WriteHeader
```go
func WriteHeader(w io.Writer, keys []Key, meta GraphMeta) (int64, error)
```
WriteHeader writes the XML declaration, <graphml> root, <key> declarations,
and opening <graph> tag to w.



## Types
### Type Attr
```go
type Attr struct {
	Key   string   `json:"key"`
	Name  string   `json:"name"`
	Type  AttrType `json:"type"`
	Value string   `json:"value"`
}
```
Attr represents a single <data key="...">...</data> attribute attached to a
GraphML element.

### Methods

```go
func (a Attr) Bool() (bool, error)
```
Bool parses the attribute value as a boolean ("true"/"false"/"1"/"0").


```go
func (a Attr) Float() (float64, error)
```
Float parses the attribute value as a 64-bit floating-point number.


```go
func (a Attr) Int() (int64, error)
```
Int parses the attribute value as a signed 64-bit integer. If the attribute
has an integral floating representation such as "42.0", ParseInt fails
and callers expecting GraphML double-encoded integers can fall back to
[Attr.Float].




### Type AttrStats
```go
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
```
AttrStats summarizes a single node or edge attribute across the graph.

### Methods

```go
func (a AttrStats) Mean() float64
```
Mean returns the arithmetic mean of numeric values seen for a, or 0 if none.




### Type AttrType
```go
type AttrType uint8
```
AttrType identifies the GraphML attribute value type declared on a <key>.

### Constants
### TypeString, TypeBoolean, TypeInt, TypeLong, TypeFloat, TypeDouble
```go
const (
	TypeString AttrType = iota
	TypeBoolean
	TypeInt
	TypeLong
	TypeFloat
	TypeDouble
)
```



### Functions

```go
func ParseAttrType(s string) (AttrType, error)
```
ParseAttrType parses a GraphML attr.type string. An empty string defaults to
TypeString.



### Methods

```go
func (t AttrType) IsNumeric() bool
```
IsNumeric reports whether t is one of the numeric GraphML types (int, long,
float, or double).


```go
func (t AttrType) String() string
```
String returns the GraphML attr.type string.




### Type ClusterSpreadStats
```go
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
```
ClusterSpreadStats summarizes how much contig lengths vary within each
cluster (span = max - min, ratio = max / min) across all clusters that have
at least one FASTA-resolved member.

### Functions

```go
func SummarizeClusterSpread(perCluster []LengthSummary) *ClusterSpreadStats
```
SummarizeClusterSpread aggregates per-cluster bp span (max-min) and ratio
(max/min) distributions across clusters.




### Type ClusterStats
```go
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
```
ClusterStats summarizes cluster membership and item multiplicity.

### Methods

```go
func (c ClusterStats) MeanClusterSize() float64
```
MeanClusterSize returns the average number of items per cluster.


```go
func (c ClusterStats) MeanClustersPerItem() float64
```
MeanClustersPerItem returns the average number of clusters an item belongs
to.




### Type Edge
```go
type Edge struct {
	ID         string `json:"id,omitempty"`
	Source     string `json:"source"`
	Target     string `json:"target"`
	SourcePort string `json:"source_port,omitempty"`
	TargetPort string `json:"target_port,omitempty"`
	Directed   *bool  `json:"directed,omitempty"`
	Attrs      []Attr `json:"attrs,omitempty"`
}
```
Edge represents an <edge> element and its data attributes.

### Methods

```go
func (e Edge) Attr(nameOrKey string) (Attr, bool)
```
Attr returns the first attribute matching nameOrKey by Name or Key.


```go
func (e Edge) Value(nameOrKey string) (string, bool)
```
Value returns the string value of the first attribute matching nameOrKey.




### Type EdgeDefault
```go
type EdgeDefault uint8
```
EdgeDefault identifies the default edge direction of a <graph>.

### Constants
### Undirected, Directed
```go
const (
	// Undirected marks edges as undirected unless overridden per edge.
	Undirected EdgeDefault = iota
	// Directed marks edges as directed unless overridden per edge.
	Directed
)
```



### Functions

```go
func ParseEdgeDefault(s string) (EdgeDefault, error)
```
ParseEdgeDefault parses "directed" or "undirected" (case-insensitive).



### Methods

```go
func (e EdgeDefault) String() string
```
String returns "undirected" or "directed".




### Type FilterOption
```go
type FilterOption func(*filterConfig)
```
FilterOption configures [NewFilterParser].

### Functions

```go
func WithFilterSeparator(sep string) FilterOption
```
WithFilterSeparator sets the delimiter used by attr-contains and member-in
operands (default "|").




### Type Graph
```go
type Graph struct {
	Keys  []Key     `json:"keys,omitempty"`
	Attrs []Attr    `json:"attrs,omitempty"`
	Meta  GraphMeta `json:"meta"`
	Nodes []Node    `json:"nodes,omitempty"`
	Edges []Edge    `json:"edges,omitempty"`
	// contains filtered or unexported fields
}
```
Graph holds a complete parsed GraphML document in memory.

### Functions

```go
func Parse(ctx context.Context, r io.Reader, opts ...Option) (*Graph, error)
```
Parse reads a complete GraphML document from r into memory.



### Methods

```go
func (g *Graph) WriteTo(w io.Writer) (int64, error)
```
WriteTo serializes g as a GraphML XML document to w.




### Type GraphMeta
```go
type GraphMeta struct {
	ID          string      `json:"id,omitempty"`
	EdgeDefault EdgeDefault `json:"edgedefault"`
	Attrs       []Attr      `json:"attrs,omitempty"`
}
```
GraphMeta records the metadata of a <graph> element.


### Type Key
```go
type Key struct {
	ID         string   `json:"id"`
	For        KeyFor   `json:"for"`
	Name       string   `json:"name"`
	Type       AttrType `json:"type"`
	Default    string   `json:"default,omitempty"`
	HasDefault bool     `json:"has_default,omitempty"`
}
```
Key declares a GraphML <key> attribute definition.


### Type KeyFor
```go
type KeyFor uint8
```
KeyFor identifies which GraphML element scope a <key> applies to.

### Constants
### KeyForAll, KeyForNode, KeyForEdge, KeyForGraph, KeyForGraphML
```go
const (
	KeyForAll KeyFor = iota
	KeyForNode
	KeyForEdge
	KeyForGraph
	KeyForGraphML
)
```



### Functions

```go
func ParseKeyFor(s string) (KeyFor, error)
```
ParseKeyFor parses a GraphML <key for="..."> value. Empty strings default to
KeyForAll per the GraphML 1.0 specification.



### Methods

```go
func (k KeyFor) String() string
```
String returns the GraphML "for" attribute value ("all", "node", "edge",
"graph", or "graphml").




### Type Kind
```go
type Kind uint8
```
Kind identifies whether a streamed [Record] represents a node or an edge.

### Constants
### KindNode, KindEdge
```go
const (
	// KindNode identifies a <node> record.
	KindNode Kind = iota
	// KindEdge identifies an <edge> record.
	KindEdge
)
```



### Methods

```go
func (k Kind) String() string
```
String returns "node" or "edge".




### Type LengthBucket
```go
type LengthBucket struct {
	Label string `json:"label"`
	Min   uint64 `json:"min"`
	Max   uint64 `json:"max,omitempty"`
	Count int64  `json:"count"`
}
```
LengthBucket counts sequences whose base-pair length lies in [Min, Max) (or
>= Min when Max == 0).


### Type LengthSummary
```go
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
```
LengthSummary summarizes sequence lengths across a set of FASTA-resolved
items.

### Functions

```go
func SummarizeContigLengths(lengths []uint64, missing int) LengthSummary
```
SummarizeContigLengths computes min/max/mean/percentiles/N50/span/ratio and
a size-bin histogram across lengths.




### Type MultiplicityCount
```go
type MultiplicityCount struct {
	Clusters int   `json:"clusters"`
	Items    int64 `json:"items"`
}
```
MultiplicityCount records how many distinct items belong to Clusters
clusters.


### Type Node
```go
type Node struct {
	ID    string `json:"id"`
	Attrs []Attr `json:"attrs,omitempty"`
}
```
Node represents a <node> element and its data attributes.

### Methods

```go
func (n Node) Attr(nameOrKey string) (Attr, bool)
```
Attr returns the first attribute matching nameOrKey by Name or Key.


```go
func (n Node) Split(nameOrKey, sep string) []string
```
Split returns the non-empty, trimmed tokens obtained by splitting the named
attribute on sep.


```go
func (n Node) Value(nameOrKey string) (string, bool)
```
Value returns the string value of the first attribute matching nameOrKey.




### Type Option
```go
type Option func(*options)
```
Option configures [NewReader], [NewScanner], [Iter], and [Parse].

### Functions

```go
func WithBatchSize(n int) Option
```
WithBatchSize sets the scanner batch size (default 256).


```go
func WithBufferSize(n int) Option
```
WithBufferSize sets the XML reader buffer size in bytes (default 256 KiB).


```go
func WithInternValues(v bool) Option
```
WithInternValues enables or disables interning of short repeated attribute
values such as categorical flags (default true).


```go
func WithStreamOptions(opts ...stream.Option) Option
```
WithStreamOptions passes additional [stream.Option] values to [NewScanner]
and [Iter].




### Type Reader
```go
type Reader struct {
	// contains filtered or unexported fields
}
```
Reader streams <node> and <edge> records from a GraphML XML input.

After scanning has begun, [Reader.Keys], [Reader.Graphs], and
[Reader.GraphMLAttrs] expose the schema keys and graph metadata seen so far.

### Functions

```go
func NewReader(r io.Reader, opts ...Option) *Reader
```
NewReader returns a streaming [Reader] reading GraphML from r.



### Methods

```go
func (r *Reader) GraphMLAttrs() []Attr
```
GraphMLAttrs returns a copy of the top-level <graphml><data> attributes
parsed so far.


```go
func (r *Reader) Graphs() []GraphMeta
```
Graphs returns a copy of the <graph> metadata elements parsed so far.


```go
func (r *Reader) Keys() []Key
```
Keys returns a copy of the <key> definitions parsed so far.


```go
func (r *Reader) PopN(ctx context.Context, items []Record) (int, bool, error)
```
PopN implements [stream.PopN] by parsing up to len(items) node or edge
records from the underlying XML stream.




### Type Record
```go
type Record struct {
	Kind     Kind
	GraphID  string
	Directed bool
	Node     Node
	Edge     Edge
}
```
Record represents a single streamed <node> or <edge> element yielded by
[Reader] and [NewScanner].

### Methods

```go
func (r Record) AppendXML(dst []byte) []byte
```
AppendXML appends the GraphML XML representation of the node or edge element
to dst without a trailing newline.


```go
func (r Record) Attr(nameOrKey string) (Attr, bool)
```
Attr returns the first attribute matching nameOrKey by Name or Key.


```go
func (r Record) Attrs() []Attr
```
Attrs returns the element's attributes slice.


```go
func (r Record) Filter(expr boolexpr.T) bool
```
Filter evaluates expr against the GraphML record. Callers filtering many
records should declare a single Record outside their loop and pass &rec to
expr.Eval directly to avoid per-record interface copies.


```go
func (r Record) ID() string
```
ID returns the element's ID (Node.ID for nodes, Edge.ID for edges).


```go
func (r Record) String() string
```
String returns the GraphML XML element for r without a trailing newline.


```go
func (r Record) Value(nameOrKey string) (string, bool)
```
Value returns the value of the first attribute matching nameOrKey.




### Type SizeCount
```go
type SizeCount struct {
	Size     int   `json:"size"`
	Clusters int64 `json:"clusters"`
}
```
SizeCount records how many clusters have a given member count.


### Type Stats
```go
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
```
Stats holds aggregate topology, attribute, and optional cluster statistics
for a GraphML dataset.

### Functions

```go
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error)
```
ComputeStats streams records from r and computes aggregate graph, attribute,
and optional cluster statistics.


```go
func ScanStats(ctx context.Context, sc *stream.Scanner[Record], opts ...StatsOption) (Stats, error)
```
ScanStats consumes records from sc and computes aggregate graph, attribute,
and optional cluster statistics.



### Methods

```go
func (s *Stats) MeanDegree() float64
```
MeanDegree returns the average total degree across all nodes (2*Edges/Nodes
when nodes were present and edges fall on those nodes).


```go
func (s *Stats) String() string
```
String returns a human-readable summary of the GraphML statistics.




### Type StatsOption
```go
type StatsOption func(*statsConfig)
```
StatsOption configures [ComputeStats] and [ScanStats].

### Functions

```go
func WithAutoDetectCluster(v bool) StatsOption
```
WithAutoDetectCluster enables or disables automatic detection of "cluster"
and "contigs" node attributes (default true).


```go
func WithClusterAttr(attr string) StatsOption
```
WithClusterAttr selects the node attribute identifying clusters (for
example "cluster" or "systems"). When empty and auto-detection is enabled,
a node attribute named "cluster" is detected automatically.


```go
func WithClusterSeparator(sep string) StatsOption
```
WithClusterSeparator splits multi-valued cluster attributes on sep (for
example "|" for "systems").


```go
func WithFASTAIndex(idx *index.T) StatsOption
```
WithFASTAIndex attaches a FASTA index for cross-referencing item/contig
names and computing sequence base coverage.


```go
func WithFilter(expr boolexpr.T) StatsOption
```
WithFilter applies expr to each record before including it in the
statistics.


```go
func WithFilterExpr(expr string) StatsOption
```
WithFilterExpr parses expr using [ParseFilter] and applies it before
computing statistics.


```go
func WithGraphMLOptions(opts ...Option) StatsOption
```
WithGraphMLOptions passes additional [Option] values to [NewScanner] when
invoked by [ComputeStats].


```go
func WithMemberAttr(attr string) StatsOption
```
WithMemberAttr selects a delimited node attribute listing cluster members
(for example "contigs"). When empty and auto-detection is enabled, a node
attribute named "contigs" is used if present; otherwise each node's item
name comes from WithNameAttr (defaulting to "name" or the node ID).


```go
func WithMemberSeparator(sep string) StatsOption
```
WithMemberSeparator sets the delimiter splitting WithMemberAttr (default
"|").


```go
func WithNameAttr(attr string) StatsOption
```
WithNameAttr selects the node attribute used as the item/contig name when
MemberAttr is not present (defaulting to "name", then Node.ID).


```go
func WithTopologyStats(v bool) StatsOption
```
WithTopologyStats enables or disables per-node degree and connected
component computation (default true).




### Type ValueCount
```go
type ValueCount struct {
	Value string `json:"value"`
	Count int64  `json:"count"`
}
```
ValueCount pairs an attribute value with its occurrence count.





