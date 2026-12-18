// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
)

type compareCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *compareCommand) run(ctx context.Context, values any, args []string) error {
	return cliutil.RunAlignCompare(ctx, c.in, c.out, values.(*cliutil.AlignCompareFlags), args)
}
