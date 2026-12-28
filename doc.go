// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package bio provides libraries and command-line tools for parsing,
// indexing, filtering, and summarizing bioinformatics file formats.
//
// Format libraries live under formats/:
//   - formats/fasta and formats/fasta/index: FASTA streaming parser, statistics,
//     boolean filtering, and binary FM/k-mer/ID indexes (.fidx).
//   - formats/paf and formats/paf/ani: PAF alignment parser, statistics,
//     boolean filtering, and pairwise ANI computation (paf2ani / MUMmer delta-filter).
//   - formats/delta and formats/delta/multiset: MUMmer .delta parser, writer,
//     PAF converter, boolean filtering, statistics, pairwise ANI computation,
//     and parallel O(1)-memory multiset-hash comparison/digests.
//   - formats/ani: parser, normalizer, filter, and statistics for ANI tables
//     (fastANI, skani, BLAST, MUMmer, Mash, sourmash, paf ani TSV).
//   - formats/compare: sharded comparison for large ANI tables and raw alignment
//     streams (PAF and MUMmer .delta).
//   - formats/graphml and formats/graphml/index: streaming GraphML parser, XML
//     writer, boolean filtering, aggregate topology/cluster statistics, binary
//     indexes (.gidx), and FASTA index cross-referencing.
//
// Command-line tools live under cmd/:
//   - cmd/fasta: fasta list, filter, stats, index, lookup, operands
//   - cmd/paf: paf filter, ani, compare, stats, operands
//   - cmd/delta: delta filter, topaf, ani, compare, multiset {digest, compare}, stats, operands
//   - cmd/ani: ani filter, compare, stats, operands
//   - cmd/dedup: dedup prep-inputs, mobmess expand, mobmess lookup
//   - cmd/graphml: graphml index, filter, stats, clusters, members, items, neighbors, operands
package bio
