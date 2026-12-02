// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package index builds and queries compact, high-throughput indexes over
// FASTA sequence datasets.
//
// Three indexing modes are supported:
//   - [ModeFMIndex] (default): an exact FM-Index built with linear-time SA-IS
//     suffix array construction, bit-sliced BWT rank checkpoints accelerated by
//     hardware popcount ([math/bits.OnesCount64]), and bounded-step suffix array
//     sampling for O(|Q|) exact sequence/subsequence existence, counting, and
//     coordinate locating.
//   - [ModeKmer]: a 16-bit Binary Fuse Filter (Graf & Lemire, 2022) populated
//     with canonical rolling ntHash k-mers for ultra-compact k-mer existence
//     and containment screening (~18 bits per distinct k-mer).
//   - [ModeIDOnly]: an exact sequence-ID index accelerated by a 16-bit Binary
//     Fuse Filter for O(1) negative filtering.
//
// Package index also provides [cloudeng.io/cmdutil/boolexpr] operands so
// sequence and ID existence checks integrate directly with filtering in
// packages such as [cloudeng.io/bio/formats/paf] and
// [cloudeng.io/bio/formats/fasta].
package index
