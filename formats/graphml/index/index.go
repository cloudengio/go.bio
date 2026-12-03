// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"bufio"
	"context"
	"encoding/binary"
	"errors"
	"fmt"
	"hash/crc32"
	"io"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strings"

	"cloudeng.io/bio/formats/graphml"
)

// ErrChecksum is returned by [Read] when an index file fails its CRC-32C check.
var ErrChecksum = errors.New("graphml/index: index file checksum mismatch")

var (
	fileMagic = [8]byte{'G', 'I', 'D', 'X', 1, 0, 0, 0}
	crcTable  = crc32.MakeTable(crc32.Castagnoli)
)

// ClusterMeta describes how clusters and items were indexed from GraphML.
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

type buildConfig struct {
	clusterAttr  string
	clusterSep   string
	memberAttr   string
	memberSep    string
	nameAttr     string
	autoCluster  bool
	includeAttrs bool
	graphmlOpts  []graphml.Option
}

func defaultBuildConfig() buildConfig {
	return buildConfig{
		memberSep:    "|",
		autoCluster:  true,
		includeAttrs: true,
	}
}

// Option configures [Build].
type Option func(*buildConfig)

// WithClusterAttr selects the node attribute identifying clusters (for example
// "cluster" or "systems"). When unset and [WithAutoDetectCluster] is enabled,
// a node attribute named "cluster" is detected automatically.
func WithClusterAttr(attr string) Option {
	return func(c *buildConfig) { c.clusterAttr = attr }
}

// WithClusterSeparator splits multi-valued cluster attributes on sep.
func WithClusterSeparator(sep string) Option {
	return func(c *buildConfig) { c.clusterSep = sep }
}

// WithMemberAttr selects a delimited node attribute listing cluster members
// (for example "contigs"). When unset and [WithAutoDetectCluster] is enabled,
// "contigs" is used if present on nodes.
func WithMemberAttr(attr string) Option {
	return func(c *buildConfig) { c.memberAttr = attr }
}

// WithMemberSeparator sets the delimiter splitting MemberAttr (default "|").
func WithMemberSeparator(sep string) Option {
	return func(c *buildConfig) { c.memberSep = sep }
}

// WithNameAttr selects the node attribute used as the item name when no member
// list attribute applies (defaulting to "name", then Node.ID).
func WithNameAttr(attr string) Option {
	return func(c *buildConfig) { c.nameAttr = attr }
}

// WithAutoDetectCluster enables or disables auto-detection of "cluster" and
// "contigs" node attributes (default true).
func WithAutoDetectCluster(v bool) Option {
	return func(c *buildConfig) { c.autoCluster = v }
}

// WithIncludeAttrs controls whether all node and edge attributes are stored in
// the binary index (default true). Setting false omits general attribute tables
// while retaining graph topology and cluster/item memberships.
func WithIncludeAttrs(v bool) Option {
	return func(c *buildConfig) { c.includeAttrs = v }
}

// WithGraphMLOptions passes additional options to [graphml.NewReader].
func WithGraphMLOptions(opts ...graphml.Option) Option {
	return func(c *buildConfig) { c.graphmlOpts = append(c.graphmlOpts, opts...) }
}

type schemaEntry struct {
	key  uint32 // string ID
	name uint32 // string ID
	typ  graphml.AttrType
}

// T is an in-memory binary GraphML index supporting fast topology, attribute,
// cluster, item, and FASTA cross-reference queries.
type T struct {
	meta ClusterMeta
	keys []graphml.Key

	// String arena: string s is strData[strOff[s]:strOff[s+1]].
	strData string
	strOff  []uint64

	// Attribute schema entries referenced by nodeAttrSchema / edgeAttrSchema.
	schemas []schemaEntry

	// Vertices (0..numVerts-1); declaredNodes <= numVerts.
	declaredNodes  int
	vertID         []uint32 // string ID per vertex
	vertDeclared   []uint8  // 1 if explicitly emitted as <node>
	vertOrder      []uint32 // vertex indices sorted by str(vertID)
	nodeAttrOff    []uint32 // len V+1 when IncludeAttrs
	nodeAttrSchema []uint32
	nodeAttrVal    []uint32

	// Edges (0..numEdges-1) + CSR outgoing/incoming adjacency.
	edgeID         []uint32
	edgeSrc        []uint32
	edgeDst        []uint32
	edgeFlags      []uint8 // bit 0: directed, bit 1: explicit override
	edgeAttrOff    []uint32
	edgeAttrSchema []uint32
	edgeAttrVal    []uint32
	outOff         []uint32
	outEdges       []uint32
	inOff          []uint32
	inEdges        []uint32

	// Sorted clusters (0..C-1) -> nodes & items.
	clusterName    []uint32
	clusterNodeOff []uint32
	clusterNodes   []uint32
	clusterItemOff []uint32
	clusterItems   []uint32

	// Sorted items (0..I-1) -> clusters & nodes.
	itemName       []uint32
	itemClusterOff []uint32
	itemClusters   []uint32
	itemNodeOff    []uint32
	itemNodes      []uint32
}

func (t *T) str(id uint32) string {
	if int(id)+1 >= len(t.strOff) {
		return ""
	}
	return t.strData[t.strOff[id]:t.strOff[id+1]]
}

// Build streams GraphML records from r and constructs a binary index *T.
func Build(ctx context.Context, r io.Reader, opts ...Option) (*T, error) {
	cfg := defaultBuildConfig()
	for _, fn := range opts {
		fn(&cfg)
	}
	b := newBuilder(cfg)
	rd := graphml.NewReader(r, cfg.graphmlOpts...)
	items := make([]graphml.Record, 256)
	for {
		n, _, err := rd.PopN(ctx, items)
		for i := range n {
			b.addRecord(items[i])
		}
		if err != nil {
			return nil, err
		}
		if n == 0 {
			break
		}
	}
	return b.finish(rd), nil
}

type poolBuilder struct {
	m    map[string]uint32
	data strings.Builder
	off  []uint64
}

func newPoolBuilder() *poolBuilder {
	p := &poolBuilder{
		m:   make(map[string]uint32, 1024),
		off: []uint64{0},
	}
	// Reserve string ID 0 for "".
	p.m[""] = 0
	p.off = append(p.off, 0)
	return p
}

func (p *poolBuilder) intern(s string) uint32 {
	if id, ok := p.m[s]; ok {
		return id
	}
	id := uint32(len(p.off) - 1)
	p.m[s] = id
	p.data.WriteString(s)
	p.off = append(p.off, uint64(p.data.Len()))
	return id
}

type pair32 struct {
	a uint32
	b uint32
}

type rawEdge struct {
	id       uint32
	src      uint32
	dst      uint32
	flags    uint8
	attrKeys []uint32
	attrVals []uint32
}

type builder struct {
	cfg  buildConfig
	pool *poolBuilder

	schemaMap map[schemaEntry]uint32
	schemas   []schemaEntry

	vertMap      map[string]uint32
	vertID       []uint32
	vertDeclared []uint8

	nodeAttrOff    []uint32
	nodeAttrSchema []uint32
	nodeAttrVal    []uint32

	edges []rawEdge

	seenClusterAttr bool
	seenMemberAttr  bool
	clusterMap      map[string]uint32
	clusterNames    []string
	itemMap         map[string]uint32
	itemNames       []string
	clusterToNode   []pair32
	clusterToItem   []pair32
	itemToNode      []pair32
}

func newBuilder(cfg buildConfig) *builder {
	return &builder{
		cfg:         cfg,
		pool:        newPoolBuilder(),
		schemaMap:   make(map[schemaEntry]uint32),
		vertMap:     make(map[string]uint32),
		nodeAttrOff: []uint32{0},
		clusterMap:  make(map[string]uint32),
		itemMap:     make(map[string]uint32),
	}
}

func (b *builder) internSchema(a graphml.Attr) uint32 {
	se := schemaEntry{
		key:  b.pool.intern(a.Key),
		name: b.pool.intern(a.Name),
		typ:  a.Type,
	}
	if id, ok := b.schemaMap[se]; ok {
		return id
	}
	id := uint32(len(b.schemas))
	b.schemaMap[se] = id
	b.schemas = append(b.schemas, se)
	return id
}

func (b *builder) ensureVert(id string) uint32 {
	if idx, ok := b.vertMap[id]; ok {
		return idx
	}
	idx := uint32(len(b.vertID))
	b.vertMap[id] = idx
	b.vertID = append(b.vertID, b.pool.intern(id))
	b.vertDeclared = append(b.vertDeclared, 0)
	if b.cfg.includeAttrs {
		b.nodeAttrOff = append(b.nodeAttrOff, uint32(len(b.nodeAttrSchema)))
	}
	return idx
}

func (b *builder) addRecord(rec graphml.Record) {
	if rec.Kind == graphml.KindNode {
		b.addNode(rec.Node)
		return
	}
	b.addEdge(rec.Edge, rec.Directed)
}

func (b *builder) addNode(n graphml.Node) {
	vIdx := b.ensureVert(n.ID)
	b.vertDeclared[vIdx] = 1
	if b.cfg.includeAttrs {
		// Append node attributes directly onto this vertex if it is the latest
		// or rewrite via compact per-node slice; since XML emits <node> before
		// edges reference it in nearly all files, append fast path works, and
		// if an edge previously created the stub vertex, splice cleanly.
		start := b.nodeAttrOff[vIdx]
		if int(vIdx) == len(b.vertID)-1 && start == uint32(len(b.nodeAttrSchema)) {
			for _, a := range n.Attrs {
				b.nodeAttrSchema = append(b.nodeAttrSchema, b.internSchema(a))
				b.nodeAttrVal = append(b.nodeAttrVal, b.pool.intern(a.Value))
			}
			b.nodeAttrOff[vIdx+1] = uint32(len(b.nodeAttrSchema))
		} else if len(n.Attrs) > 0 {
			b.insertNodeAttrs(vIdx, n.Attrs)
		}
	}
	b.recordClusters(vIdx, n)
}

func (b *builder) insertNodeAttrs(vIdx uint32, attrs []graphml.Attr) {
	pos := int(b.nodeAttrOff[vIdx+1])
	addLen := len(attrs)
	b.nodeAttrSchema = slices.Grow(b.nodeAttrSchema, addLen)
	b.nodeAttrVal = slices.Grow(b.nodeAttrVal, addLen)
	b.nodeAttrSchema = append(b.nodeAttrSchema, make([]uint32, addLen)...)
	b.nodeAttrVal = append(b.nodeAttrVal, make([]uint32, addLen)...)
	copy(b.nodeAttrSchema[pos+addLen:], b.nodeAttrSchema[pos:])
	copy(b.nodeAttrVal[pos+addLen:], b.nodeAttrVal[pos:])
	for i, a := range attrs {
		b.nodeAttrSchema[pos+i] = b.internSchema(a)
		b.nodeAttrVal[pos+i] = b.pool.intern(a.Value)
	}
	for k := int(vIdx) + 1; k < len(b.nodeAttrOff); k++ {
		b.nodeAttrOff[k] += uint32(addLen)
	}
}

func (b *builder) addEdge(e graphml.Edge, directed bool) {
	u := b.ensureVert(e.Source)
	v := b.ensureVert(e.Target)
	var flags uint8
	if directed {
		flags |= 1
	}
	if e.Directed != nil {
		flags |= 2
	}
	re := rawEdge{
		id:    b.pool.intern(e.ID),
		src:   u,
		dst:   v,
		flags: flags,
	}
	if b.cfg.includeAttrs && len(e.Attrs) > 0 {
		re.attrKeys = make([]uint32, len(e.Attrs))
		re.attrVals = make([]uint32, len(e.Attrs))
		for i, a := range e.Attrs {
			re.attrKeys[i] = b.internSchema(a)
			re.attrVals[i] = b.pool.intern(a.Value)
		}
	}
	b.edges = append(b.edges, re)
}

func (b *builder) recordClusters(vIdx uint32, n graphml.Node) {
	if _, ok := n.Value("cluster"); ok {
		b.seenClusterAttr = true
	}
	if _, ok := n.Value("contigs"); ok {
		b.seenMemberAttr = true
	}
	cAttr := b.cfg.clusterAttr
	if cAttr == "" {
		if !b.cfg.autoCluster {
			return
		}
		cAttr = "cluster"
	}
	rawCluster, ok := n.Value(cAttr)
	if !ok {
		return
	}
	clusters := graphml.SplitAttr(rawCluster, b.cfg.clusterSep)
	if len(clusters) == 0 {
		return
	}

	var items []string
	var itemsAreNodes bool
	switch {
	case b.cfg.memberAttr != "":
		items = n.Split(b.cfg.memberAttr, b.cfg.memberSep)
	case b.cfg.autoCluster:
		if v, hasContigs := n.Value("contigs"); hasContigs {
			items = graphml.SplitAttr(v, b.cfg.memberSep)
		} else {
			items = []string{itemNameFromNode(n, b.cfg.nameAttr)}
			itemsAreNodes = true
		}
	default:
		items = []string{itemNameFromNode(n, b.cfg.nameAttr)}
		itemsAreNodes = true
	}

	for _, cName := range clusters {
		cid := b.internCluster(cName)
		b.clusterToNode = append(b.clusterToNode, pair32{a: cid, b: vIdx})
		for _, itemName := range items {
			iid := b.internItem(itemName)
			b.clusterToItem = append(b.clusterToItem, pair32{a: cid, b: iid})
			if itemsAreNodes {
				b.itemToNode = append(b.itemToNode, pair32{a: iid, b: vIdx})
			}
		}
	}
}

func itemNameFromNode(n graphml.Node, nameAttr string) string {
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

func (b *builder) internCluster(name string) uint32 {
	if id, ok := b.clusterMap[name]; ok {
		return id
	}
	id := uint32(len(b.clusterNames))
	b.clusterMap[name] = id
	b.clusterNames = append(b.clusterNames, name)
	return id
}

func (b *builder) internItem(name string) uint32 {
	if id, ok := b.itemMap[name]; ok {
		return id
	}
	id := uint32(len(b.itemNames))
	b.itemMap[name] = id
	b.itemNames = append(b.itemNames, name)
	return id
}

func (b *builder) finish(rd *graphml.Reader) *T {
	t := &T{
		keys:           rd.Keys(),
		schemas:        b.schemas,
		vertID:         b.vertID,
		vertDeclared:   b.vertDeclared,
		nodeAttrOff:    b.nodeAttrOff,
		nodeAttrSchema: b.nodeAttrSchema,
		nodeAttrVal:    b.nodeAttrVal,
	}
	if !b.cfg.includeAttrs {
		t.nodeAttrOff = nil
	}
	for _, d := range b.vertDeclared {
		if d != 0 {
			t.declaredNodes++
		}
	}
	graphs := rd.Graphs()
	var gID string
	ed := graphml.Undirected
	if len(graphs) > 0 {
		gID = graphs[0].ID
		ed = graphs[0].EdgeDefault
	}
	cAttr := b.cfg.clusterAttr
	if cAttr == "" && b.seenClusterAttr {
		cAttr = "cluster"
	}
	mAttr := b.cfg.memberAttr
	if mAttr == "" && b.cfg.autoCluster && b.seenMemberAttr {
		mAttr = "contigs"
	}
	t.meta = ClusterMeta{
		GraphID:      gID,
		EdgeDefault:  ed,
		ClusterAttr:  cAttr,
		ClusterSep:   b.cfg.clusterSep,
		MemberAttr:   mAttr,
		MemberSep:    b.cfg.memberSep,
		NameAttr:     b.cfg.nameAttr,
		IncludeAttrs: b.cfg.includeAttrs,
	}

	b.finalizeClustersAndItems(t)
	// Snapshot the string pool after all cluster and item names are interned.
	t.strData = b.pool.data.String()
	t.strOff = b.pool.off
	b.finalizeVerticesAndEdges(t)
	return t
}

func (b *builder) finalizeVerticesAndEdges(t *T) {
	numVerts := len(t.vertID)
	t.vertOrder = make([]uint32, numVerts)
	for i := range numVerts {
		t.vertOrder[i] = uint32(i)
	}
	sort.Slice(t.vertOrder, func(i, j int) bool {
		return t.str(t.vertID[t.vertOrder[i]]) < t.str(t.vertID[t.vertOrder[j]])
	})

	numEdges := len(b.edges)
	t.edgeID = make([]uint32, numEdges)
	t.edgeSrc = make([]uint32, numEdges)
	t.edgeDst = make([]uint32, numEdges)
	t.edgeFlags = make([]uint8, numEdges)
	if b.cfg.includeAttrs {
		t.edgeAttrOff = make([]uint32, numEdges+1)
	}
	outCounts := make([]uint32, numVerts)
	inCounts := make([]uint32, numVerts)
	for i, e := range b.edges {
		t.edgeID[i] = e.id
		t.edgeSrc[i] = e.src
		t.edgeDst[i] = e.dst
		t.edgeFlags[i] = e.flags
		outCounts[e.src]++
		inCounts[e.dst]++
		if b.cfg.includeAttrs {
			t.edgeAttrSchema = append(t.edgeAttrSchema, e.attrKeys...)
			t.edgeAttrVal = append(t.edgeAttrVal, e.attrVals...)
			t.edgeAttrOff[i+1] = uint32(len(t.edgeAttrSchema))
		}
	}

	t.outOff = prefixSums(outCounts)
	t.inOff = prefixSums(inCounts)
	t.outEdges = make([]uint32, numEdges)
	t.inEdges = make([]uint32, numEdges)
	outPos := append([]uint32(nil), t.outOff[:numVerts]...)
	inPos := append([]uint32(nil), t.inOff[:numVerts]...)
	for i := range numEdges {
		u := t.edgeSrc[i]
		v := t.edgeDst[i]
		t.outEdges[outPos[u]] = uint32(i)
		outPos[u]++
		t.inEdges[inPos[v]] = uint32(i)
		inPos[v]++
	}
}

func (b *builder) finalizeClustersAndItems(t *T) {
	numClusters := len(b.clusterNames)
	cPerm, cRank := sortStringPermutation(b.clusterNames, b.pool)
	t.clusterName = make([]uint32, numClusters)
	for sortedIdx, origIdx := range cPerm {
		t.clusterName[sortedIdx] = b.pool.intern(b.clusterNames[origIdx])
	}

	numItems := len(b.itemNames)
	iPerm, iRank := sortStringPermutation(b.itemNames, b.pool)
	t.itemName = make([]uint32, numItems)
	for sortedIdx, origIdx := range iPerm {
		t.itemName[sortedIdx] = b.pool.intern(b.itemNames[origIdx])
	}

	// Remap pairs to sorted cluster/item indices.
	for idx := range b.clusterToNode {
		b.clusterToNode[idx].a = cRank[b.clusterToNode[idx].a]
	}
	itemToCluster := make([]pair32, len(b.clusterToItem))
	for idx, p := range b.clusterToItem {
		sc := cRank[p.a]
		si := iRank[p.b]
		b.clusterToItem[idx] = pair32{a: sc, b: si}
		itemToCluster[idx] = pair32{a: si, b: sc}
	}
	for idx := range b.itemToNode {
		b.itemToNode[idx].a = iRank[b.itemToNode[idx].a]
	}

	t.clusterNodeOff, t.clusterNodes = buildDedupCSR(numClusters, b.clusterToNode)
	t.clusterItemOff, t.clusterItems = buildDedupCSR(numClusters, b.clusterToItem)
	t.itemClusterOff, t.itemClusters = buildDedupCSR(numItems, itemToCluster)
	t.itemNodeOff, t.itemNodes = buildDedupCSR(numItems, b.itemToNode)
}

func sortStringPermutation(names []string, _ *poolBuilder) (perm, rank []uint32) {
	n := len(names)
	perm = make([]uint32, n)
	for i := range n {
		perm[i] = uint32(i)
	}
	sort.Slice(perm, func(i, j int) bool {
		return names[perm[i]] < names[perm[j]]
	})
	rank = make([]uint32, n)
	for sortedIdx, origIdx := range perm {
		rank[origIdx] = uint32(sortedIdx)
	}
	return perm, rank
}

func prefixSums(counts []uint32) []uint32 {
	off := make([]uint32, len(counts)+1)
	var total uint32
	for i, c := range counts {
		off[i] = total
		total += c
	}
	off[len(counts)] = total
	return off
}

func buildDedupCSR(rows int, pairs []pair32) ([]uint32, []uint32) {
	if len(pairs) == 0 {
		return make([]uint32, rows+1), nil
	}
	sort.Slice(pairs, func(i, j int) bool {
		if pairs[i].a != pairs[j].a {
			return pairs[i].a < pairs[j].a
		}
		return pairs[i].b < pairs[j].b
	})
	off := make([]uint32, rows+1)
	vals := make([]uint32, 0, len(pairs))
	var curRow uint32
	var prev pair32
	hasPrev := false
	for _, p := range pairs {
		if hasPrev && p == prev {
			continue
		}
		hasPrev = true
		prev = p
		for curRow <= p.a {
			off[curRow] = uint32(len(vals))
			curRow++
		}
		vals = append(vals, p.b)
	}
	for int(curRow) <= rows {
		off[curRow] = uint32(len(vals))
		curRow++
	}
	return off, vals
}

// Save writes the index atomically to path with mode 0644 and a synced rename.
func (t *T) Save(path string) error {
	f, err := os.CreateTemp(filepath.Dir(path), "."+filepath.Base(path)+".tmp-*")
	if err != nil {
		return err
	}
	tmp := f.Name()
	if err := t.writeSynced(f); err != nil {
		_ = f.Close()
		_ = os.Remove(tmp)
		return err
	}
	if err := f.Close(); err != nil {
		_ = os.Remove(tmp)
		return err
	}
	if err := os.Rename(tmp, path); err != nil {
		_ = os.Remove(tmp)
		return err
	}
	return nil
}

func (t *T) writeSynced(f *os.File) error {
	if err := f.Chmod(0o644); err != nil { // #nosec G302 -- index files are not secret
		return err
	}
	if _, err := t.WriteTo(f); err != nil {
		return err
	}
	return f.Sync()
}

// Open reads and verifies a GraphML binary index from path.
func Open(path string) (*T, error) {
	f, err := os.Open(path) // #nosec G304 -- user-supplied index path
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	return Read(f)
}

type countingWriter struct {
	w io.Writer
	n int64
}

func (c *countingWriter) Write(p []byte) (int, error) {
	n, err := c.w.Write(p)
	c.n += int64(n)
	return n, err
}

type binWriter struct {
	w   io.Writer
	err error
}

func (b *binWriter) write(v any) {
	if b.err != nil {
		return
	}
	b.err = binary.Write(b.w, binary.LittleEndian, v)
}

func (b *binWriter) writeStr(s string) {
	if b.err != nil {
		return
	}
	b.write(uint32(len(s)))
	if b.err == nil && len(s) > 0 {
		_, b.err = io.WriteString(b.w, s)
	}
}

func (b *binWriter) writeSliceU32(s []uint32) {
	b.write(uint32(len(s)))
	if b.err == nil && len(s) > 0 {
		b.err = binary.Write(b.w, binary.LittleEndian, s)
	}
}

func (b *binWriter) writeSliceU8(s []uint8) {
	b.write(uint32(len(s)))
	if b.err == nil && len(s) > 0 {
		_, b.err = b.w.Write(s)
	}
}

// WriteTo serializes the binary GraphML index followed by a CRC-32C checksum.
func (t *T) WriteTo(w io.Writer) (int64, error) {
	bwBuf := bufio.NewWriterSize(w, 64*1024)
	crc := crc32.New(crcTable)
	cw := &countingWriter{w: io.MultiWriter(bwBuf, crc)}
	bw := &binWriter{w: cw}

	bw.write(fileMagic)
	bw.writeStr(t.meta.GraphID)
	bw.write(uint8(t.meta.EdgeDefault))
	bw.writeStr(t.meta.ClusterAttr)
	bw.writeStr(t.meta.ClusterSep)
	bw.writeStr(t.meta.MemberAttr)
	bw.writeStr(t.meta.MemberSep)
	bw.writeStr(t.meta.NameAttr)
	var inc uint8
	if t.meta.IncludeAttrs {
		inc = 1
	}
	bw.write(inc)
	bw.write(uint32(t.declaredNodes))

	bw.write(uint32(len(t.keys)))
	for _, k := range t.keys {
		bw.writeStr(k.ID)
		bw.write(uint8(k.For))
		bw.writeStr(k.Name)
		bw.write(uint8(k.Type))
		var hd uint8
		if k.HasDefault {
			hd = 1
		}
		bw.write(hd)
		if k.HasDefault {
			bw.writeStr(k.Default)
		}
	}

	// String pool.
	numStrings := max(len(t.strOff)-1, 0)
	bw.write(uint32(numStrings))
	bw.write(uint64(len(t.strData)))
	if bw.err == nil && len(t.strData) > 0 {
		_, bw.err = io.WriteString(bw.w, t.strData)
	}
	lengths := make([]uint32, numStrings)
	for i := range numStrings {
		lengths[i] = uint32(t.strOff[i+1] - t.strOff[i])
	}
	bw.writeSliceU32(lengths)

	// Schemas.
	bw.write(uint32(len(t.schemas)))
	for _, sc := range t.schemas {
		bw.write(sc.key)
		bw.write(sc.name)
		bw.write(uint8(sc.typ))
	}

	// Vertices and edges.
	bw.writeSliceU32(t.vertID)
	bw.writeSliceU8(t.vertDeclared)
	bw.writeSliceU32(t.vertOrder)
	bw.writeSliceU32(t.nodeAttrOff)
	bw.writeSliceU32(t.nodeAttrSchema)
	bw.writeSliceU32(t.nodeAttrVal)

	bw.writeSliceU32(t.edgeID)
	bw.writeSliceU32(t.edgeSrc)
	bw.writeSliceU32(t.edgeDst)
	bw.writeSliceU8(t.edgeFlags)
	bw.writeSliceU32(t.edgeAttrOff)
	bw.writeSliceU32(t.edgeAttrSchema)
	bw.writeSliceU32(t.edgeAttrVal)
	bw.writeSliceU32(t.outOff)
	bw.writeSliceU32(t.outEdges)
	bw.writeSliceU32(t.inOff)
	bw.writeSliceU32(t.inEdges)

	// Clusters and items.
	bw.writeSliceU32(t.clusterName)
	bw.writeSliceU32(t.clusterNodeOff)
	bw.writeSliceU32(t.clusterNodes)
	bw.writeSliceU32(t.clusterItemOff)
	bw.writeSliceU32(t.clusterItems)

	bw.writeSliceU32(t.itemName)
	bw.writeSliceU32(t.itemClusterOff)
	bw.writeSliceU32(t.itemClusters)
	bw.writeSliceU32(t.itemNodeOff)
	bw.writeSliceU32(t.itemNodes)

	if bw.err != nil {
		return cw.n, bw.err
	}
	if err := binary.Write(bwBuf, binary.LittleEndian, crc.Sum32()); err != nil {
		return cw.n, err
	}
	if err := bwBuf.Flush(); err != nil {
		return cw.n, err
	}
	return cw.n + 4, nil
}

type binReader struct {
	r   io.Reader
	err error
}

func (b *binReader) read(v any) {
	if b.err != nil {
		return
	}
	b.err = binary.Read(b.r, binary.LittleEndian, v)
}

func (b *binReader) readStr() string {
	if b.err != nil {
		return ""
	}
	var n uint32
	b.read(&n)
	if b.err != nil || n == 0 {
		return ""
	}
	if n > 64*1024*1024 {
		b.err = fmt.Errorf("graphml/index: string exceeds max length (%d)", n)
		return ""
	}
	buf := make([]byte, n)
	_, b.err = io.ReadFull(b.r, buf)
	return string(buf)
}

func (b *binReader) readSliceU32() []uint32 {
	if b.err != nil {
		return nil
	}
	var n uint32
	b.read(&n)
	if b.err != nil || n == 0 {
		return nil
	}
	s := make([]uint32, n)
	b.err = binary.Read(b.r, binary.LittleEndian, s)
	return s
}

func (b *binReader) readSliceU8() []uint8 {
	if b.err != nil {
		return nil
	}
	var n uint32
	b.read(&n)
	if b.err != nil || n == 0 {
		return nil
	}
	s := make([]uint8, n)
	_, b.err = io.ReadFull(b.r, s)
	return s
}

// Read deserializes a binary index from r and verifies its CRC-32C checksum
// and structural invariants.
func Read(r io.Reader) (*T, error) {
	buf := bufio.NewReaderSize(r, 64*1024)
	crc := crc32.New(crcTable)
	tr := io.TeeReader(buf, crc)
	t, err := readIndex(tr)
	if err != nil {
		return nil, err
	}
	var want uint32
	if err := binary.Read(buf, binary.LittleEndian, &want); err != nil {
		return nil, fmt.Errorf("graphml/index: reading checksum: %w", err)
	}
	if want != crc.Sum32() {
		return nil, ErrChecksum
	}
	if err := t.validate(); err != nil {
		return nil, err
	}
	return t, nil
}

func readIndex(r io.Reader) (*T, error) {
	br := &binReader{r: r}
	var magic [8]byte
	br.read(&magic)
	if br.err != nil {
		return nil, br.err
	}
	if magic != fileMagic {
		return nil, errors.New("graphml/index: invalid index file header or unsupported version")
	}

	t := &T{}
	if err := t.readMetaAndKeys(br); err != nil {
		return nil, err
	}
	if err := t.readStringPool(r, br); err != nil {
		return nil, err
	}
	if err := t.readSchemasAndTables(br); err != nil {
		return nil, err
	}
	return t, nil
}

func (t *T) readMetaAndKeys(br *binReader) error {
	var ed, inc uint8
	var declNodes, numKeys uint32

	t.meta.GraphID = br.readStr()
	br.read(&ed)
	t.meta.EdgeDefault = graphml.EdgeDefault(ed)
	t.meta.ClusterAttr = br.readStr()
	t.meta.ClusterSep = br.readStr()
	t.meta.MemberAttr = br.readStr()
	t.meta.MemberSep = br.readStr()
	t.meta.NameAttr = br.readStr()
	br.read(&inc)
	t.meta.IncludeAttrs = inc != 0
	br.read(&declNodes)
	t.declaredNodes = int(declNodes)

	br.read(&numKeys)
	if br.err != nil {
		return br.err
	}
	t.keys = make([]graphml.Key, numKeys)
	for i := range numKeys {
		var kf, kt, hd uint8
		t.keys[i].ID = br.readStr()
		br.read(&kf)
		t.keys[i].Name = br.readStr()
		br.read(&kt)
		br.read(&hd)
		t.keys[i].For = graphml.KeyFor(kf)
		t.keys[i].Type = graphml.AttrType(kt)
		t.keys[i].HasDefault = hd != 0
		if t.keys[i].HasDefault {
			t.keys[i].Default = br.readStr()
		}
	}
	return br.err
}

func (t *T) readStringPool(r io.Reader, br *binReader) error {
	var numStrings uint32
	var strBytes uint64
	br.read(&numStrings)
	br.read(&strBytes)
	if br.err != nil {
		return br.err
	}
	if strBytes > 0 {
		raw := make([]byte, strBytes)
		if _, err := io.ReadFull(r, raw); err != nil {
			return err
		}
		t.strData = string(raw)
	}
	lengths := br.readSliceU32()
	if br.err != nil {
		return br.err
	}
	if len(lengths) != int(numStrings) {
		return errors.New("graphml/index: invalid string table length")
	}
	t.strOff = make([]uint64, numStrings+1)
	var off uint64
	for i, l := range lengths {
		t.strOff[i] = off
		off += uint64(l)
	}
	t.strOff[numStrings] = off
	if off != strBytes {
		return errors.New("graphml/index: string table size mismatch")
	}
	return nil
}

func (t *T) readSchemasAndTables(br *binReader) error {
	var numSchemas uint32
	br.read(&numSchemas)
	if br.err != nil {
		return br.err
	}
	t.schemas = make([]schemaEntry, numSchemas)
	for i := range numSchemas {
		var st uint8
		br.read(&t.schemas[i].key)
		br.read(&t.schemas[i].name)
		br.read(&st)
		t.schemas[i].typ = graphml.AttrType(st)
	}

	t.vertID = br.readSliceU32()
	t.vertDeclared = br.readSliceU8()
	t.vertOrder = br.readSliceU32()
	t.nodeAttrOff = br.readSliceU32()
	t.nodeAttrSchema = br.readSliceU32()
	t.nodeAttrVal = br.readSliceU32()

	t.edgeID = br.readSliceU32()
	t.edgeSrc = br.readSliceU32()
	t.edgeDst = br.readSliceU32()
	t.edgeFlags = br.readSliceU8()
	t.edgeAttrOff = br.readSliceU32()
	t.edgeAttrSchema = br.readSliceU32()
	t.edgeAttrVal = br.readSliceU32()
	t.outOff = br.readSliceU32()
	t.outEdges = br.readSliceU32()
	t.inOff = br.readSliceU32()
	t.inEdges = br.readSliceU32()

	t.clusterName = br.readSliceU32()
	t.clusterNodeOff = br.readSliceU32()
	t.clusterNodes = br.readSliceU32()
	t.clusterItemOff = br.readSliceU32()
	t.clusterItems = br.readSliceU32()

	t.itemName = br.readSliceU32()
	t.itemClusterOff = br.readSliceU32()
	t.itemClusters = br.readSliceU32()
	t.itemNodeOff = br.readSliceU32()
	t.itemNodes = br.readSliceU32()
	return br.err
}

func (t *T) validate() error {
	if err := t.validateGraphTables(); err != nil {
		return err
	}
	return t.validateClusterTables()
}

func (t *T) validateGraphTables() error {
	nv := len(t.vertID)
	ne := len(t.edgeSrc)
	ns := max(len(t.strOff)-1, 0)

	if len(t.vertDeclared) != nv || len(t.vertOrder) != nv {
		return errors.New("graphml/index: corrupted vertex table")
	}
	if len(t.edgeID) != ne || len(t.edgeDst) != ne || len(t.edgeFlags) != ne {
		return errors.New("graphml/index: corrupted edge table")
	}
	if err := checkCSR("out", t.outOff, t.outEdges, nv, ne); err != nil {
		return err
	}
	if err := checkCSR("in", t.inOff, t.inEdges, nv, ne); err != nil {
		return err
	}
	if t.meta.IncludeAttrs {
		if err := validateAttrTable("node", t.nodeAttrOff, t.nodeAttrSchema, t.nodeAttrVal, nv, ns); err != nil {
			return err
		}
		if err := validateAttrTable("edge", t.edgeAttrOff, t.edgeAttrSchema, t.edgeAttrVal, ne, ns); err != nil {
			return err
		}
	}
	for i := range ne {
		if int(t.edgeSrc[i]) >= nv || int(t.edgeDst[i]) >= nv {
			return errors.New("graphml/index: edge endpoint out of range")
		}
	}
	return nil
}

func validateAttrTable(kind string, off, schema, val []uint32, rows, numStrings int) error {
	if err := checkCSR(kind+"_attrs", off, val, rows, numStrings); err != nil {
		return err
	}
	if len(schema) != len(val) {
		return fmt.Errorf("graphml/index: corrupted %s attributes", kind)
	}
	return nil
}

func (t *T) validateClusterTables() error {
	nv := len(t.vertID)
	nc := len(t.clusterName)
	ni := len(t.itemName)
	if err := checkCSR("cluster_nodes", t.clusterNodeOff, t.clusterNodes, nc, nv); err != nil {
		return err
	}
	if err := checkCSR("cluster_items", t.clusterItemOff, t.clusterItems, nc, ni); err != nil {
		return err
	}
	if err := checkCSR("item_clusters", t.itemClusterOff, t.itemClusters, ni, nc); err != nil {
		return err
	}
	return checkCSR("item_nodes", t.itemNodeOff, t.itemNodes, ni, nv)
}

func checkCSR(name string, off, vals []uint32, rows, maxVal int) error {
	if len(off) != rows+1 {
		return fmt.Errorf("graphml/index: invalid %s CSR offsets length", name)
	}
	if off[0] != 0 || int(off[rows]) != len(vals) {
		return fmt.Errorf("graphml/index: invalid %s CSR bounds", name)
	}
	for i := range rows {
		if off[i+1] < off[i] {
			return fmt.Errorf("graphml/index: non-monotonic %s CSR offsets", name)
		}
	}
	for _, v := range vals {
		if int(v) >= maxVal {
			return fmt.Errorf("graphml/index: %s CSR value out of range", name)
		}
	}
	return nil
}
