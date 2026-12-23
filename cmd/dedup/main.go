// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command dedup maps between clusters of contigs with identical sequences, as
// reported by seqkit rmdup -s -D, and their representatives, for MobMess runs.
// It replaces map_dedup_clusters.py, whose prep-inputs, expand and lookup
// subcommands are prep-inputs, mobmess expand and mobmess lookup here.
package main

import "cloudeng.io/bio/cmd/internal/cliutil"

func main() {
	cliutil.Main("dedup", createCLI)
}
