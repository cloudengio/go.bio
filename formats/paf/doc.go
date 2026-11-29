// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package paf provides types and streaming parsers for the Pairwise mApping
// Format (PAF), a tab-delimited text format used to represent sequence
// alignments (e.g., from minimap2).
//
// Large PAF files are parsed using [cloudeng.io/algo/container/stream],
// overlapping buffered I/O and zero-allocation line parsing in a background
// prefetch goroutine with downstream consumption via [NewScanner] or [Iter].
package paf
