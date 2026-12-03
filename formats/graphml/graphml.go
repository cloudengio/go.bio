// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package graphml

import (
	"bytes"
	"encoding/xml"
	"errors"
	"fmt"
	"io"
	"strconv"
	"strings"
)

// Sentinel errors returned (wrapped) by GraphML parsers and writers.
var (
	ErrInvalidXML        = errors.New("graphml: invalid XML")
	ErrUnexpectedElement = errors.New("graphml: unexpected element")
	ErrMissingAttr       = errors.New("graphml: missing required XML attribute")
	ErrInvalidAttr       = errors.New("graphml: invalid attribute value")
)

// Kind identifies whether a streamed [Record] represents a node or an edge.
type Kind uint8

const (
	// KindNode identifies a <node> record.
	KindNode Kind = iota
	// KindEdge identifies an <edge> record.
	KindEdge
)

// String returns "node" or "edge".
func (k Kind) String() string {
	switch k {
	case KindNode:
		return "node"
	case KindEdge:
		return "edge"
	default:
		return fmt.Sprintf("Kind(%d)", k)
	}
}

// EdgeDefault identifies the default edge direction of a <graph>.
type EdgeDefault uint8

const (
	// Undirected marks edges as undirected unless overridden per edge.
	Undirected EdgeDefault = iota
	// Directed marks edges as directed unless overridden per edge.
	Directed
)

// String returns "undirected" or "directed".
func (e EdgeDefault) String() string {
	if e == Directed {
		return "directed"
	}
	return "undirected"
}

// ParseEdgeDefault parses "directed" or "undirected" (case-insensitive).
func ParseEdgeDefault(s string) (EdgeDefault, error) {
	switch strings.ToLower(strings.TrimSpace(s)) {
	case "directed":
		return Directed, nil
	case "undirected":
		return Undirected, nil
	default:
		return Undirected, fmt.Errorf("%w: edgedefault=%q", ErrInvalidAttr, s)
	}
}

// KeyFor identifies which GraphML element scope a <key> applies to.
type KeyFor uint8

const (
	KeyForAll KeyFor = iota
	KeyForNode
	KeyForEdge
	KeyForGraph
	KeyForGraphML
)

// String returns the GraphML "for" attribute value ("all", "node", "edge",
// "graph", or "graphml").
func (k KeyFor) String() string {
	switch k {
	case KeyForNode:
		return "node"
	case KeyForEdge:
		return "edge"
	case KeyForGraph:
		return "graph"
	case KeyForGraphML:
		return "graphml"
	default:
		return "all"
	}
}

// ParseKeyFor parses a GraphML <key for="..."> value. Empty strings default
// to KeyForAll per the GraphML 1.0 specification.
func ParseKeyFor(s string) (KeyFor, error) {
	switch strings.ToLower(strings.TrimSpace(s)) {
	case "", "all":
		return KeyForAll, nil
	case "node":
		return KeyForNode, nil
	case "edge":
		return KeyForEdge, nil
	case "graph":
		return KeyForGraph, nil
	case "graphml":
		return KeyForGraphML, nil
	default:
		return KeyForAll, fmt.Errorf("%w: key for=%q", ErrInvalidAttr, s)
	}
}

// AttrType identifies the GraphML attribute value type declared on a <key>.
type AttrType uint8

const (
	TypeString AttrType = iota
	TypeBoolean
	TypeInt
	TypeLong
	TypeFloat
	TypeDouble
)

// String returns the GraphML attr.type string.
func (t AttrType) String() string {
	switch t {
	case TypeBoolean:
		return "boolean"
	case TypeInt:
		return "int"
	case TypeLong:
		return "long"
	case TypeFloat:
		return "float"
	case TypeDouble:
		return "double"
	default:
		return "string"
	}
}

// IsNumeric reports whether t is one of the numeric GraphML types (int, long,
// float, or double).
func (t AttrType) IsNumeric() bool {
	return t == TypeInt || t == TypeLong || t == TypeFloat || t == TypeDouble
}

// ParseAttrType parses a GraphML attr.type string. An empty string defaults to
// TypeString.
func ParseAttrType(s string) (AttrType, error) {
	switch strings.ToLower(strings.TrimSpace(s)) {
	case "", "string":
		return TypeString, nil
	case "boolean":
		return TypeBoolean, nil
	case "int":
		return TypeInt, nil
	case "long":
		return TypeLong, nil
	case "float":
		return TypeFloat, nil
	case "double":
		return TypeDouble, nil
	default:
		return TypeString, fmt.Errorf("%w: attr.type=%q", ErrInvalidAttr, s)
	}
}

// Key declares a GraphML <key> attribute definition.
type Key struct {
	ID         string   `json:"id"`
	For        KeyFor   `json:"for"`
	Name       string   `json:"name"`
	Type       AttrType `json:"type"`
	Default    string   `json:"default,omitempty"`
	HasDefault bool     `json:"has_default,omitempty"`
}

// Attr represents a single <data key="...">...</data> attribute attached to a
// GraphML element.
type Attr struct {
	Key   string   `json:"key"`
	Name  string   `json:"name"`
	Type  AttrType `json:"type"`
	Value string   `json:"value"`
}

// Int parses the attribute value as a signed 64-bit integer. If the attribute
// has an integral floating representation such as "42.0", ParseInt fails and
// callers expecting GraphML double-encoded integers can fall back to [Attr.Float].
func (a Attr) Int() (int64, error) {
	return strconv.ParseInt(strings.TrimSpace(a.Value), 10, 64)
}

// Float parses the attribute value as a 64-bit floating-point number.
func (a Attr) Float() (float64, error) {
	return strconv.ParseFloat(strings.TrimSpace(a.Value), 64)
}

// Bool parses the attribute value as a boolean ("true"/"false"/"1"/"0").
func (a Attr) Bool() (bool, error) {
	return strconv.ParseBool(strings.TrimSpace(a.Value))
}

func findAttr(attrs []Attr, nameOrKey string) (Attr, bool) {
	for _, a := range attrs {
		if a.Name == nameOrKey || a.Key == nameOrKey {
			return a, true
		}
	}
	return Attr{}, false
}

// SplitAttr splits val on sep, trimming surrounding whitespace from each
// non-empty token.
func SplitAttr(val, sep string) []string {
	if val == "" {
		return nil
	}
	if sep == "" {
		v := strings.TrimSpace(val)
		if v == "" {
			return nil
		}
		return []string{v}
	}
	parts := strings.Split(val, sep)
	out := make([]string, 0, len(parts))
	for _, p := range parts {
		p = strings.TrimSpace(p)
		if p != "" {
			out = append(out, p)
		}
	}
	return out
}

// Node represents a <node> element and its data attributes.
type Node struct {
	ID    string `json:"id"`
	Attrs []Attr `json:"attrs,omitempty"`
}

// Attr returns the first attribute matching nameOrKey by Name or Key.
func (n Node) Attr(nameOrKey string) (Attr, bool) {
	return findAttr(n.Attrs, nameOrKey)
}

// Value returns the string value of the first attribute matching nameOrKey.
func (n Node) Value(nameOrKey string) (string, bool) {
	a, ok := findAttr(n.Attrs, nameOrKey)
	return a.Value, ok
}

// Split returns the non-empty, trimmed tokens obtained by splitting the
// named attribute on sep.
func (n Node) Split(nameOrKey, sep string) []string {
	v, ok := n.Value(nameOrKey)
	if !ok {
		return nil
	}
	return SplitAttr(v, sep)
}

// Edge represents an <edge> element and its data attributes.
type Edge struct {
	ID         string `json:"id,omitempty"`
	Source     string `json:"source"`
	Target     string `json:"target"`
	SourcePort string `json:"source_port,omitempty"`
	TargetPort string `json:"target_port,omitempty"`
	Directed   *bool  `json:"directed,omitempty"`
	Attrs      []Attr `json:"attrs,omitempty"`
}

// Attr returns the first attribute matching nameOrKey by Name or Key.
func (e Edge) Attr(nameOrKey string) (Attr, bool) {
	return findAttr(e.Attrs, nameOrKey)
}

// Value returns the string value of the first attribute matching nameOrKey.
func (e Edge) Value(nameOrKey string) (string, bool) {
	a, ok := findAttr(e.Attrs, nameOrKey)
	return a.Value, ok
}

// GraphMeta records the metadata of a <graph> element.
type GraphMeta struct {
	ID          string      `json:"id,omitempty"`
	EdgeDefault EdgeDefault `json:"edgedefault"`
	Attrs       []Attr      `json:"attrs,omitempty"`
}

// Record represents a single streamed <node> or <edge> element yielded by
// [Reader] and [NewScanner].
type Record struct {
	Kind     Kind
	GraphID  string
	Directed bool
	Node     Node
	Edge     Edge
}

// ID returns the element's ID (Node.ID for nodes, Edge.ID for edges).
func (r Record) ID() string {
	if r.Kind == KindNode {
		return r.Node.ID
	}
	return r.Edge.ID
}

// Attrs returns the element's attributes slice.
func (r Record) Attrs() []Attr {
	if r.Kind == KindNode {
		return r.Node.Attrs
	}
	return r.Edge.Attrs
}

// Attr returns the first attribute matching nameOrKey by Name or Key.
func (r Record) Attr(nameOrKey string) (Attr, bool) {
	return findAttr(r.Attrs(), nameOrKey)
}

// Value returns the value of the first attribute matching nameOrKey.
func (r Record) Value(nameOrKey string) (string, bool) {
	a, ok := findAttr(r.Attrs(), nameOrKey)
	return a.Value, ok
}

// AppendXML appends the GraphML XML representation of the node or edge
// element to dst without a trailing newline.
func (r Record) AppendXML(dst []byte) []byte {
	if r.Kind == KindNode {
		return appendNodeXML(dst, r.Node)
	}
	return appendEdgeXML(dst, r.Edge)
}

// String returns the GraphML XML element for r without a trailing newline.
func (r Record) String() string {
	return string(r.AppendXML(nil))
}

func appendAttrText(dst []byte, name, val string) []byte {
	dst = append(dst, ' ')
	dst = append(dst, name...)
	dst = append(dst, '=', '"')
	dst = appendEscapedXML(dst, val)
	dst = append(dst, '"')
	return dst
}

func appendEscapedXML(dst []byte, s string) []byte {
	var buf bytes.Buffer
	_ = xml.EscapeText(&buf, []byte(s))
	return append(dst, buf.Bytes()...)
}

func appendDataAttrs(dst []byte, attrs []Attr) []byte {
	for _, a := range attrs {
		key := a.Key
		if key == "" {
			key = a.Name
		}
		dst = append(dst, "      <data"...)
		dst = appendAttrText(dst, "key", key)
		dst = append(dst, '>')
		dst = appendEscapedXML(dst, a.Value)
		dst = append(dst, "</data>\n"...)
	}
	return dst
}

func appendNodeXML(dst []byte, n Node) []byte {
	dst = append(dst, "    <node"...)
	dst = appendAttrText(dst, "id", n.ID)
	if len(n.Attrs) == 0 {
		return append(dst, "/>"...)
	}
	dst = append(dst, ">\n"...)
	dst = appendDataAttrs(dst, n.Attrs)
	return append(dst, "    </node>"...)
}

func appendEdgeXML(dst []byte, e Edge) []byte {
	dst = append(dst, "    <edge"...)
	if e.ID != "" {
		dst = appendAttrText(dst, "id", e.ID)
	}
	dst = appendAttrText(dst, "source", e.Source)
	dst = appendAttrText(dst, "target", e.Target)
	if e.SourcePort != "" {
		dst = appendAttrText(dst, "sourceport", e.SourcePort)
	}
	if e.TargetPort != "" {
		dst = appendAttrText(dst, "targetport", e.TargetPort)
	}
	if e.Directed != nil {
		dst = appendAttrText(dst, "directed", strconv.FormatBool(*e.Directed))
	}
	if len(e.Attrs) == 0 {
		return append(dst, "/>"...)
	}
	dst = append(dst, ">\n"...)
	dst = appendDataAttrs(dst, e.Attrs)
	return append(dst, "    </edge>"...)
}

// Graph holds a complete parsed GraphML document in memory.
type Graph struct {
	Keys  []Key       `json:"keys,omitempty"`
	Attrs []Attr      `json:"attrs,omitempty"`
	Meta  GraphMeta   `json:"meta"`
	Nodes []Node      `json:"nodes,omitempty"`
	Edges []Edge      `json:"edges,omitempty"`
	extra []GraphMeta // additional <graph> headers if document had >1 <graph>
}

// WriteHeader writes the XML declaration, <graphml> root, <key> declarations,
// and opening <graph> tag to w.
func WriteHeader(w io.Writer, keys []Key, meta GraphMeta) (int64, error) {
	var buf bytes.Buffer
	buf.WriteString(`<?xml version="1.0" encoding="UTF-8"?>` + "\n")
	buf.WriteString(`<graphml xmlns="http://graphml.graphdrawing.org/xmlns">` + "\n")
	for _, k := range keys {
		buf.WriteString("  <key")
		b := appendAttrText(buf.Bytes(), "id", k.ID)
		b = appendAttrText(b, "for", k.For.String())
		if k.Name != "" {
			b = appendAttrText(b, "attr.name", k.Name)
		}
		b = appendAttrText(b, "attr.type", k.Type.String())
		buf.Reset()
		buf.Write(b)
		if k.HasDefault {
			buf.WriteString(">\n    <default>")
			var esc bytes.Buffer
			_ = xml.EscapeText(&esc, []byte(k.Default))
			buf.Write(esc.Bytes())
			buf.WriteString("</default>\n  </key>\n")
		} else {
			buf.WriteString("/>\n")
		}
	}
	buf.WriteString("  <graph")
	b := buf.Bytes()
	if meta.ID != "" {
		b = appendAttrText(b, "id", meta.ID)
	}
	b = appendAttrText(b, "edgedefault", meta.EdgeDefault.String())
	b = append(b, ">\n"...)
	n, err := w.Write(b)
	return int64(n), err
}

// WriteFooter writes the closing </graph> and </graphml> tags to w.
func WriteFooter(w io.Writer) (int64, error) {
	n, err := io.WriteString(w, "  </graph>\n</graphml>\n")
	return int64(n), err
}

// WriteTo serializes g as a GraphML XML document to w.
func (g *Graph) WriteTo(w io.Writer) (int64, error) {
	var total int64
	n, err := WriteHeader(w, g.Keys, g.Meta)
	total += n
	if err != nil {
		return total, err
	}
	var buf []byte
	for _, node := range g.Nodes {
		buf = appendNodeXML(buf[:0], node)
		buf = append(buf, '\n')
		wn, err := w.Write(buf)
		total += int64(wn)
		if err != nil {
			return total, err
		}
	}
	for _, edge := range g.Edges {
		buf = appendEdgeXML(buf[:0], edge)
		buf = append(buf, '\n')
		wn, err := w.Write(buf)
		total += int64(wn)
		if err != nil {
			return total, err
		}
	}
	fn, err := WriteFooter(w)
	total += fn
	return total, err
}
