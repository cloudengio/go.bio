// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command ani provides subcommands to filter and compute statistics on ANI
// (Average Nucleotide Identity) files from tools such as fastANI, skani,
// BLAST/MUMmer, Mash, and sourmash.
package main

import "cloudeng.io/bio/cmd/internal/cliutil"

func main() {
	cliutil.Main("ani", createCLI)
}
