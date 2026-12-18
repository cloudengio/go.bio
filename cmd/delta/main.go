// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command delta provides subcommands to filter, convert to PAF, compute
// pairwise ANI, and summarize MUMmer .delta alignment files.
package main

import "cloudeng.io/bio/cmd/internal/cliutil"

func main() {
	cliutil.Main("delta", createCLI)
}
