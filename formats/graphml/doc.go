// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package graphml provides streaming parsing, writing, boolean filtering, and
// aggregate statistics for GraphML files.
//
// Input streams are decoded token-by-token using [Reader] and [NewScanner] in
// O(1) memory with respect to the number of nodes and edges, making it
// suitable for multi-gigabyte GraphML graphs as well as cluster graphs. For
// small or medium graphs that fit in memory, [Parse] loads the complete graph
// into a [Graph] value.
//
// Filtering reuses [cloudeng.io/cmdutil/boolexpr] via [NewFilterParser] and
// [ParseFilter], including FASTA sequence-ID membership checks backed by
// [cloudeng.io/bio/formats/fasta/index]. Aggregate statistics via
// [ComputeStats] summarize graph topology, per-attribute distributions,
// connected components, cluster sizes, item-to-cluster multiplicity, and
// optional FASTA index cross-references.
//
// For repeated queries, cluster/item lookups, and cross-referencing against a
// FASTA index, see [cloudeng.io/bio/formats/graphml/index].
package graphml
