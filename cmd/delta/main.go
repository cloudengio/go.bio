// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command delta provides subcommands to filter, convert to PAF, compute
// pairwise ANI, and summarize MUMmer .delta alignment files.
package main

import "cloudeng.io/bio/cmd/internal/cliutil"

func main() {
	cliutil.MainWithErrorCode("delta", createCLI, errorExitCode)
}

// errorExitCode returns the exit code for an error from the command named by
// args: 2 for multiset compare, whose contract is 0=match, 1=differ, 2=error,
// and 1 for every other command.
func errorExitCode(args []string) int {
	if len(args) >= 2 && args[0] == "multiset" && args[1] == "compare" {
		return multisetErrorExit
	}
	return 1
}
