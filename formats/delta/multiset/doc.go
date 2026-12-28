// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package multiset implements a parallel, streaming multiset-hash comparator
// and digest generator for large MUMmer .delta files.
//
// Exploiting the .delta framing invariant that every record after the two-line
// file header begins with '>' at a line start, large files are split into
// disjoint byte-range chunks and hashed in parallel via io.ReaderAt (pread)
// into a 256-bit additive multiset hash (BLAKE3-256 summed mod 2^64 across four
// lanes) partitioned into power-of-two sub-buckets.
//
// When two datasets differ, differing sub-buckets localize the discrepancy in
// Pass 1, optional per-query contig summaries identify missing or duplicated
// queries, and an optional bounded Pass 2 re-scan extracts only the differing
// buckets to report exact record-level diffs (ONLY_IN_LEFT, ONLY_IN_RIGHT,
// DUPLICATE_LEFT, DUPLICATE_RIGHT, and BODY_DIFF).
//
// Memory use for Pass 1 is independent of input size (per-worker read buffers
// and bucket accumulators), except that per-query summaries grow with the
// number of distinct query contigs unless capped with [WithMaxContigs]. Pass 2
// holds the full text of every record in the buckets it re-scans.
//
// Records are hashed exactly as they appear in the file, except that a final
// record lacking a trailing newline is hashed as if it had one, and '\r'
// before '\n' is removed when [WithNormalizeCRLF] is set. When comparing
// against a saved [Digest], the settings that affect hashing are taken from
// that digest.
package multiset
