// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command paf provides subcommands to filter and compute statistics on PAF
// (Pairwise mApping Format) alignment files.
package main

import "cloudeng.io/bio/cmd/internal/cliutil"

func main() {
	cliutil.Main("paf", createCLI)
}
