// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package compare provides memory-bounded, hash-sharded comparison between
// two large pairwise bioinformatics datasets.
//
// It offers two levels of comparison:
//   - [ANI]: compares two pairwise ANI/coverage tables produced by
//     tools such as fastANI, skani, BLAST, MUMmer, Mash, sourmash, paf ani, or
//     delta ani, reporting pair overlap (shared, only-A, only-B, Jaccard),
//     metric difference distributions (mean, MAE, RMSE, median/p95/max abs
//     diff, Pearson r, Spearman rho), threshold disagreements, and top
//     outliers.
//   - [Alignments]: compares two raw pairwise alignment streams in PAF
//     and/or MUMmer .delta format (including cross-tool PAF vs .delta) by
//     hashing records by (reference, query) into temporary binary shards so
//     multi-gigabyte inputs are compared in bounded memory via per-pair merged
//     interval Jaccard overlap, strand agreement, coverage deltas, and raw
//     block identity differences.
package compare
