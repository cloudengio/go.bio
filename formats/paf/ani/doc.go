// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package ani computes pairwise Average Nucleotide Identity (ANI), unique
// query/reference coverage, local identity, and global identity from PAF
// alignment streams. It implements, and extends, the paf2ani tool of
// MobMess (tools/paf2ani).
//
// For each (reference, query) pair, with C the unique coverage of the
// query by the pair's alignments, as a fraction of its length, and I_local
// the pair's total matches divided by its total alignment length,
// I_global is C * I_local. Before they are aggregated, alignments can
// optionally:
//   - Have their matches estimated from minimap2's de:f: or dv:f:
//     divergence tag, as round(alen * (1 - divergence)), since minimap2's
//     residue matches understate identity for alignments without a CIGAR.
//   - Be filtered with a [cloudeng.io/bio/formats/paf] boolean expression.
//   - Be filtered by a delta filter, which keeps the alignments that form
//     the best chains along the query (-q) and then along the reference
//     (-r), discarding repeats and overlapping alignments.
//
// # Delta filter
//
// The delta filter is named after MUMmer's delta-filter -q -r, and offers
// two scorings ([WithScoring]):
//
//   - [ScoringPAF2ANI], the default, is paf2ani's: the alignments of each
//     (reference, query) pair are filtered separately, and a chain scores
//     the sum of its alignments' matches less, for each pair of
//     consecutive alignments that overlap, the overlap times the higher of
//     their identities. An alignment cannot follow one that ends at or
//     after its own end.
//   - [ScoringMUMmer] is delta-filter's: -q chains all of the alignments of
//     each query sequence, whichever reference they align to, and -r all of
//     those of each reference sequence that -q leaves, so that a pair may
//     lose all of its alignments ([Summary.PairsDropped]). A chain scores
//     the sum, over its alignments, of the alignment's length less its
//     overlap with the previous one, times its identity squared, and
//     consecutive alignments may not overlap by more than a percentage of
//     either ([WithMaxOverlap], delta-filter -o). Chains whose scores are
//     within [WithEpsilon] (delta-filter -e) of the best are all kept. The
//     arithmetic is delta-filter's, and the alignments kept are those that
//     delta-filter keeps, given the alignments of a delta file converted to
//     PAF by paftools.js delta2paf (other than where delta-filter breaks a
//     tie at random).
//
// Equally scored alternatives are common, since repeats produce alignments
// with the same spans and matches, and both tools break the resulting ties
// in ways that depend on the order of their input: paf2ani on the order in
// which its threads happen to process the alignments, and delta-filter at
// random. [WithTieBreak] selects how ties are broken:
//
//   - [TieOrdered], the default, deterministically, whatever the order of
//     the input: it prefers the higher scoring alignment and then the chain
//     whose alignments are closest together, as delta-filter does, and
//     then the alignment that sorts first by its coordinates.
//   - [TieRandom] chooses between equally good chains at random, as
//     delta-filter does, reproducibly for a given seed ([WithSeed]).
//   - [TieInput] leaves ties to the order of the input, as paf2ani does;
//     with [ScoringPAF2ANI] the results are exactly those of paf2ani run
//     with a single thread.
//
// The delta filter only selects alignments: [DeltaFilter] reports which of
// a slice of records it keeps, so the records kept are in their input
// order.
//
// # Differences from paf2ani
//
// With [ScoringPAF2ANI] and [TieInput], [Compute] returns paf2ani's results,
// except that:
//   - A malformed PAF line, tag or sequence-length line is an error, where
//     paf2ani skips it.
//   - Duplicate sequence names in the FASTA, or sequence-length, file are
//     merged, keeping the larger length; paf2ani gives each a separate
//     entry, and a self-diagonal.
//   - Without a sequence table ([WithSequences]), sequence lengths are taken
//     from the PAF records and no self-diagonals are added; paf2ani
//     requires a FASTA file.
//   - The results are sorted by reference and query ([WithSort]); paf2ani's
//     are in no particular order.
//   - Minimum coverage and identity must be in [0, 1].
//   - Matches and lengths are summed in 64 bits, where paf2ani's 32 bit
//     sums can overflow.
package ani
