// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package delta provides types, streaming parsers, writers, boolean
// filtering, summary statistics, PAF conversion, and pairwise ANI computation
// for MUMmer .delta alignment files (produced by nucmer, promer, and
// delta-filter).
//
// Coordinates in parsed [T] records are normalized to 0-based, half-open
// intervals matching PAF conventions, while retaining [Strand], error counts,
// and indel delta steps so records can be filtered, written back as canonical
// .delta, converted to PAF via [T.ToPAF], or aggregated into pairwise ANI via
// [ComputeANI].
package delta
