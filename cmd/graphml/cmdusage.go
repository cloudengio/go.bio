// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Usage of graphml
//
//	parse, index, filter, query clusters, and compute statistics on GraphML files
//
//	    index - build a binary GraphML index (.gidx) for fast repeated queries
//	   filter - filter nodes and edges in a GraphML file or .gidx index using a boolean expression
//	    stats - compute aggregate graph, attribute, cluster, and item multiplicity statistics
//	 clusters - list clusters or find all clusters containing given items/contigs
//	  members - show all member items of one or more clusters (optionally annotated via a FASTA index)
//	    items - query item/contig memberships, multi-cluster counts, distributions, or FASTA index matches
//	neighbors - inspect incident edges and neighbors for node IDs
//	 operands - list available filter operands
package main
