// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Command paf provides subcommands to filter and compute statistics on PAF
// (Pairwise mApping Format) alignment files.
package main

import (
	"context"
	"errors"
	"flag"
	"fmt"
	"os"
	"os/signal"
	"strings"
	"syscall"
)

func main() {
	// NotifyContext writes nothing to stdout, which may be carrying PAF
	// output, and restores default signal handling once ctx is cancelled so
	// that a second interrupt terminates the process immediately.
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	cli := createCLI(os.Stdin, os.Stdout, os.Stderr)
	err := cli.Dispatch(ctx)
	interrupted := ctx.Err() != nil
	stop()
	if err == nil || errors.Is(err, flag.ErrHelp) {
		return
	}
	if interrupted || errors.Is(err, context.Canceled) {
		os.Exit(130)
	}
	fmt.Fprintln(os.Stderr, errorMessage(err))
	os.Exit(1)
}

// errorMessage prefixes err with the command name unless it already carries
// the "paf:" prefix used by the paf package.
func errorMessage(err error) string {
	msg := err.Error()
	if strings.HasPrefix(msg, "paf: ") {
		return msg
	}
	return "paf: " + msg
}
