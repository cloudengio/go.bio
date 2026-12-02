// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package ani computes pairwise Average Nucleotide Identity (ANI), unique
// query/reference coverage, local identity, and global identity from PAF
// alignment streams.
//
// For each (reference, query) sequence pair, alignments can optionally:
//   - Recompute block matches from minimap2's de:f: or dv:f: divergence tags so
//     gap-compressed divergence replaces exact residue-match ratios.
//   - Apply MUMmer's delta-filter (-q then -r) weighted longest increasing
//     subsequence (LIS) selection to obtain 1-to-1 non-contained alignment
//     chains before merging overlapping intervals for unique coverage.
//   - Filter incoming PAF records with a [cloudeng.io/bio/formats/paf] boolean
//     expression and threshold output pairs by minimum coverage and identity.
package ani
