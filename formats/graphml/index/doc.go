// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package index builds, serializes, and queries a compact binary index
// (.gidx) for GraphML files.
//
// An index stores a deduplicated string arena, node and edge attribute schemas
// and values in Compressed Sparse Row (CSR) layout, directed/undirected CSR
// adjacency lists, and a bidirectional bipartite index mapping clusters to
// member items (e.g. contigs) and items back to all clusters they belong to.
// Files are integrity-checked with a CRC-32C (Castagnoli) checksum on load.
//
// Queries include O(log N) lookups for cluster members, item-to-cluster
// memberships, item multiplicity histograms ("how many items are in how many
// clusters"), attribute filtering via [graphml.ParseFilter], connected
// components, and cross-referencing against a FASTA sequence index
// ([cloudeng.io/bio/formats/fasta/index.T]).
package index
