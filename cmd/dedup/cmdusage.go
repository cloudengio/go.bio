// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Usage of dedup
//
//	map between identical contig clusters and their representatives
//
//	prep-inputs - build a flat contig-to-representative map, and filter circularity metadata, for a FASTA file with duplicate sequences removed
//	    mobmess - MobMess commands that use the map written by prep-inputs: expand MobMess outputs from representatives to all contigs, and look up contigs and their representatives
package main
