// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Usage of delta
//
//	filter, convert, compare, compute ANI, and compute statistics on MUMmer .delta
//	files
//
//	  filter - filter alignment blocks in a .delta file using a boolean expression
//	   topaf - convert alignment blocks in a .delta file to PAF format
//	     ani - compute pairwise ANI and coverage from a .delta alignment file
//	 compare - compare two large alignment files (MUMmer .delta or PAF) using hash sharding
//	multiset - fast parallel multiset-hash comparison and digests for .delta files
//	   stats - compute summary statistics for a .delta file
//	operands - list available filter operands
package main
