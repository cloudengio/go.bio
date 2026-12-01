// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command ani provides subcommands to filter and compute statistics on ANI
// (Average Nucleotide Identity) files from tools such as fastANI, skani,
// BLAST/MUMmer, Mash, and sourmash.
//
// By default 'ani filter' writes the input's leading comment and header
// lines followed by the matching records, unchanged, so that its output is
// in the same format as its input; --normalize instead writes a common
// tab-separated table. With --input-format=auto (the default), a headerless
// 5-column table whose last two columns are integers no greater than 100 is
// rejected as ambiguous, since it may be either fastANI output or a
// BLAST/MUMmer table with integer alignment fractions; specify the format
// explicitly for such input.
package main

import "cloudeng.io/bio/cmd/internal/cliutil"

func main() {
	cliutil.Main("ani", createCLI)
}
