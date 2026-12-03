// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package graphml

import (
	"bufio"
	"bytes"
	"context"
	"encoding/xml"
	"errors"
	"fmt"
	"io"
	"iter"
	"strconv"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/bio/formats/internal/textstream"
)

const (
	defaultBatchSize  = 256
	defaultBufferSize = 256 * 1024
	internCapacity    = 8192
)

type options struct {
	streamutil.ReaderOptions
	internValues bool
}

func defaultOptions() options {
	o := options{
		internValues: true,
	}
	o.SetBatchSize(defaultBatchSize, defaultBatchSize)
	o.SetBufferSize(defaultBufferSize, defaultBufferSize)
	return o
}

// Option configures [NewReader], [NewScanner], [Iter], and [Parse].
type Option func(*options)

// WithBatchSize sets the scanner batch size (default 256).
func WithBatchSize(n int) Option {
	return func(o *options) { o.SetBatchSize(n, defaultBatchSize) }
}

// WithBufferSize sets the XML reader buffer size in bytes (default 256 KiB).
func WithBufferSize(n int) Option {
	return func(o *options) { o.SetBufferSize(n, defaultBufferSize) }
}

// WithStreamOptions passes additional [stream.Option] values to
// [NewScanner] and [Iter].
func WithStreamOptions(opts ...stream.Option) Option {
	return func(o *options) { o.AddStreamOptions(opts...) }
}

// WithInternValues enables or disables interning of short repeated attribute
// values such as categorical flags (default true).
func WithInternValues(v bool) Option {
	return func(o *options) { o.internValues = v }
}

type parseState uint8

const (
	stateDoc parseState = iota
	stateGraphML
	stateKey
	stateKeyDefault
	stateGraph
	stateNode
	stateEdge
	stateData
	stateIgnore
)

// Reader streams <node> and <edge> records from a GraphML XML input.
//
// After scanning has begun, [Reader.Keys], [Reader.Graphs], and
// [Reader.GraphMLAttrs] expose the schema keys and graph metadata seen so far.
type Reader struct {
	dec          *xml.Decoder
	intern       *textstream.Interner
	internValues bool

	keys         []Key
	keyByID      map[string]int
	graphs       []GraphMeta
	graphMLAttrs []Attr

	stack        []parseState
	curKey       Key
	curDataKey   string
	curDataDepth int
	curData      bytes.Buffer
	curNode      Node
	curEdge      Edge
	eof          bool
	seenGraphML  bool
}

// NewReader returns a streaming [Reader] reading GraphML from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	o := resolveOptions(opts)
	br := bufio.NewReaderSize(r, o.BufferSize)
	dec := xml.NewDecoder(br)
	dec.Strict = true
	return &Reader{
		dec:          dec,
		intern:       textstream.NewInterner(internCapacity),
		internValues: o.internValues,
		keyByID:      make(map[string]int, 16),
		stack:        make([]parseState, 1, 16), // [0] = stateDoc
	}
}

func resolveOptions(opts []Option) options {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	return o
}

// NewScanner returns a [stream.Scanner] yielding [Record] values from r.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[Record] {
	o := resolveOptions(opts)
	rd := NewReader(r, opts...)
	return stream.NewScanner(rd.PopN, o.StreamOptions()...)
}

// Iter returns a single-use iterator over [Record] values from r.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[Record, error] {
	o := resolveOptions(opts)
	rd := NewReader(r, opts...)
	return stream.Iter(ctx, rd.PopN, o.StreamOptions()...)
}

// Parse reads a complete GraphML document from r into memory.
func Parse(ctx context.Context, r io.Reader, opts ...Option) (*Graph, error) {
	rd := NewReader(r, opts...)
	sc := stream.NewScanner(rd.PopN, resolveOptions(opts).StreamOptions()...)
	defer func() { _ = sc.Close() }()

	g := &Graph{}
	for sc.Scan(ctx) {
		rec := sc.Data()
		if rec.Kind == KindNode {
			g.Nodes = append(g.Nodes, rec.Node)
		} else {
			g.Edges = append(g.Edges, rec.Edge)
		}
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}
	g.Keys = rd.Keys()
	g.Attrs = rd.GraphMLAttrs()
	graphs := rd.Graphs()
	if len(graphs) > 0 {
		g.Meta = graphs[0]
		if len(graphs) > 1 {
			g.extra = graphs[1:]
		}
	}
	return g, nil
}

// Keys returns a copy of the <key> definitions parsed so far.
func (r *Reader) Keys() []Key {
	return append([]Key(nil), r.keys...)
}

// Graphs returns a copy of the <graph> metadata elements parsed so far.
func (r *Reader) Graphs() []GraphMeta {
	return append([]GraphMeta(nil), r.graphs...)
}

// GraphMLAttrs returns a copy of the top-level <graphml><data> attributes
// parsed so far.
func (r *Reader) GraphMLAttrs() []Attr {
	return append([]Attr(nil), r.graphMLAttrs...)
}

// PopN implements [stream.PopN] by parsing up to len(items) node or edge
// records from the underlying XML stream.
func (r *Reader) PopN(ctx context.Context, items []Record) (int, bool, error) {
	if err := ctx.Err(); err != nil {
		return 0, true, err
	}
	if len(items) == 0 {
		return 0, true, streamutil.ErrEmptyItems
	}
	if r.eof {
		return 0, true, nil
	}
	n := 0
	for n < len(items) {
		if err := ctx.Err(); err != nil {
			return n, true, err
		}
		rec, ok, err := r.nextRecord()
		if err != nil {
			return n, true, err
		}
		if !ok {
			r.eof = true
			return n, true, nil
		}
		items[n] = rec
		n++
	}
	return n, false, nil
}

func (r *Reader) topState() parseState {
	return r.stack[len(r.stack)-1]
}

func (r *Reader) nextRecord() (Record, bool, error) {
	for {
		tok, err := r.dec.RawToken()
		if err != nil {
			if errors.Is(err, io.EOF) {
				if !r.seenGraphML {
					return Record{}, false, fmt.Errorf("%w: missing <graphml> element", ErrInvalidXML)
				}
				return Record{}, false, nil
			}
			return Record{}, false, fmt.Errorf("%w: %w", ErrInvalidXML, err)
		}

		switch t := tok.(type) {
		case xml.StartElement:
			if err := r.handleStart(t); err != nil {
				return Record{}, false, err
			}
		case xml.EndElement:
			rec, emit, err := r.handleEnd()
			if err != nil {
				return Record{}, false, err
			}
			if emit {
				return rec, true, nil
			}
		case xml.CharData:
			if st := r.topState(); st == stateData && r.curDataDepth == 0 || st == stateKeyDefault {
				r.curData.Write(t)
			}
		}
	}
}

func (r *Reader) handleStart(se xml.StartElement) error {
	parent := r.topState()
	local := se.Name.Local
	switch parent {
	case stateDoc:
		if local != "graphml" {
			return fmt.Errorf("%w: expected <graphml>, got <%s>", ErrUnexpectedElement, local)
		}
		r.seenGraphML = true
		r.stack = append(r.stack, stateGraphML)
	case stateGraphML:
		return r.startInGraphML(se)
	case stateKey:
		if local == "default" {
			r.curData.Reset()
			r.stack = append(r.stack, stateKeyDefault)
		} else {
			r.stack = append(r.stack, stateIgnore)
		}
	case stateGraph:
		return r.startInGraph(se)
	case stateNode, stateEdge:
		if local == "data" {
			return r.startData(se)
		}
		r.stack = append(r.stack, stateIgnore)
	case stateData:
		r.curDataDepth++
		r.stack = append(r.stack, stateData)
	default:
		r.stack = append(r.stack, stateIgnore)
	}
	return nil
}

func (r *Reader) startInGraphML(se xml.StartElement) error {
	switch se.Name.Local {
	case "key":
		k, err := parseKeyAttrs(se.Attr)
		if err != nil {
			return err
		}
		r.curKey = k
		r.stack = append(r.stack, stateKey)
	case "graph":
		meta, err := parseGraphAttrs(se.Attr)
		if err != nil {
			return err
		}
		r.graphs = append(r.graphs, meta)
		r.stack = append(r.stack, stateGraph)
	case "data":
		return r.startData(se)
	default:
		r.stack = append(r.stack, stateIgnore)
	}
	return nil
}

func (r *Reader) startInGraph(se xml.StartElement) error {
	switch se.Name.Local {
	case "node":
		id, ok := xmlAttr(se.Attr, "id")
		if !ok || id == "" {
			return fmt.Errorf("%w: <node> missing non-empty id attribute", ErrMissingAttr)
		}
		r.curNode = Node{ID: r.intern.GetString(id)}
		r.stack = append(r.stack, stateNode)
	case "edge":
		edge, err := parseEdgeAttrs(se.Attr, r.intern)
		if err != nil {
			return err
		}
		r.curEdge = edge
		r.stack = append(r.stack, stateEdge)
	case "data":
		return r.startData(se)
	default:
		r.stack = append(r.stack, stateIgnore)
	}
	return nil
}

func (r *Reader) startData(se xml.StartElement) error {
	keyID, ok := xmlAttr(se.Attr, "key")
	if !ok {
		return fmt.Errorf("%w: <data> missing key attribute", ErrMissingAttr)
	}
	r.curDataKey = r.intern.GetString(keyID)
	r.curDataDepth = 0
	r.curData.Reset()
	r.stack = append(r.stack, stateData)
	return nil
}

func (r *Reader) handleEnd() (Record, bool, error) {
	st := r.topState()
	r.stack = r.stack[:len(r.stack)-1]
	switch st {
	case stateKeyDefault:
		r.curKey.Default = r.curData.String()
		r.curKey.HasDefault = true
	case stateKey:
		r.registerKey(r.curKey)
		r.curKey = Key{}
	case stateData:
		if r.curDataDepth > 0 {
			r.curDataDepth--
			return Record{}, false, nil
		}
		r.attachData(r.topState(), r.buildAttr(r.curDataKey, r.curData.String()))
	case stateNode:
		rec := Record{
			Kind:     KindNode,
			GraphID:  r.currentGraphID(),
			Directed: r.currentEdgeDefault() == Directed,
			Node:     r.curNode,
		}
		r.curNode = Node{}
		return rec, true, nil
	case stateEdge:
		dir := r.currentEdgeDefault() == Directed
		if r.curEdge.Directed != nil {
			dir = *r.curEdge.Directed
		}
		rec := Record{
			Kind:     KindEdge,
			GraphID:  r.currentGraphID(),
			Directed: dir,
			Edge:     r.curEdge,
		}
		r.curEdge = Edge{}
		return rec, true, nil
	}
	return Record{}, false, nil
}

func (r *Reader) currentGraphID() string {
	if len(r.graphs) == 0 {
		return ""
	}
	return r.graphs[len(r.graphs)-1].ID
}

func (r *Reader) currentEdgeDefault() EdgeDefault {
	if len(r.graphs) == 0 {
		return Undirected
	}
	return r.graphs[len(r.graphs)-1].EdgeDefault
}

func (r *Reader) registerKey(k Key) {
	k.ID = r.intern.GetString(k.ID)
	k.Name = r.intern.GetString(k.Name)
	if idx, exists := r.keyByID[k.ID]; exists {
		r.keys[idx] = k
		return
	}
	r.keyByID[k.ID] = len(r.keys)
	r.keys = append(r.keys, k)
}

func (r *Reader) buildAttr(keyID, raw string) Attr {
	val := strings.TrimSpace(raw)
	if r.internValues && len(val) <= 64 {
		val = r.intern.GetString(val)
	}
	name := keyID
	typ := TypeString
	if idx, ok := r.keyByID[keyID]; ok {
		k := r.keys[idx]
		if k.Name != "" {
			name = k.Name
		}
		typ = k.Type
	}
	return Attr{
		Key:   keyID,
		Name:  name,
		Type:  typ,
		Value: val,
	}
}

func (r *Reader) attachData(parent parseState, attr Attr) {
	switch parent {
	case stateNode:
		r.curNode.Attrs = append(r.curNode.Attrs, attr)
	case stateEdge:
		r.curEdge.Attrs = append(r.curEdge.Attrs, attr)
	case stateGraph:
		if n := len(r.graphs); n > 0 {
			r.graphs[n-1].Attrs = append(r.graphs[n-1].Attrs, attr)
		}
	case stateGraphML:
		r.graphMLAttrs = append(r.graphMLAttrs, attr)
	}
}

func xmlAttr(attrs []xml.Attr, local string) (string, bool) {
	for _, a := range attrs {
		if a.Name.Local == local {
			return a.Value, true
		}
	}
	return "", false
}

func parseKeyAttrs(attrs []xml.Attr) (Key, error) {
	id, ok := xmlAttr(attrs, "id")
	if !ok || id == "" {
		return Key{}, fmt.Errorf("%w: <key> missing non-empty id attribute", ErrMissingAttr)
	}
	forStr, _ := xmlAttr(attrs, "for")
	kFor, err := ParseKeyFor(forStr)
	if err != nil {
		return Key{}, err
	}
	typeStr, _ := xmlAttr(attrs, "attr.type")
	kType, err := ParseAttrType(typeStr)
	if err != nil {
		return Key{}, err
	}
	name, ok := xmlAttr(attrs, "attr.name")
	if !ok || name == "" {
		name = id
	}
	return Key{
		ID:   id,
		For:  kFor,
		Name: name,
		Type: kType,
	}, nil
}

func parseGraphAttrs(attrs []xml.Attr) (GraphMeta, error) {
	id, _ := xmlAttr(attrs, "id")
	edStr, ok := xmlAttr(attrs, "edgedefault")
	if !ok {
		return GraphMeta{ID: id, EdgeDefault: Undirected}, nil
	}
	ed, err := ParseEdgeDefault(edStr)
	if err != nil {
		return GraphMeta{}, err
	}
	return GraphMeta{ID: id, EdgeDefault: ed}, nil
}

func parseEdgeAttrs(attrs []xml.Attr, intern *textstream.Interner) (Edge, error) {
	src, ok := xmlAttr(attrs, "source")
	if !ok || src == "" {
		return Edge{}, fmt.Errorf("%w: <edge> missing non-empty source attribute", ErrMissingAttr)
	}
	dst, ok := xmlAttr(attrs, "target")
	if !ok || dst == "" {
		return Edge{}, fmt.Errorf("%w: <edge> missing non-empty target attribute", ErrMissingAttr)
	}
	id, _ := xmlAttr(attrs, "id")
	sp, _ := xmlAttr(attrs, "sourceport")
	tp, _ := xmlAttr(attrs, "targetport")
	var dir *bool
	if ds, ok := xmlAttr(attrs, "directed"); ok {
		b, err := strconv.ParseBool(strings.TrimSpace(ds))
		if err != nil {
			return Edge{}, fmt.Errorf("%w: edge directed=%q", ErrInvalidAttr, ds)
		}
		dir = &b
	}
	return Edge{
		ID:         id,
		Source:     intern.GetString(src),
		Target:     intern.GetString(dst),
		SourcePort: sp,
		TargetPort: tp,
		Directed:   dir,
	}, nil
}
