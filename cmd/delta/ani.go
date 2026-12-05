// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/delta"
)

type aniFlags struct {
	cliutil.ANIFlags
}

type aniCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *aniCommand) run(ctx context.Context, values any, args []string) error {
	af := values.(*aniFlags)
	if err := af.Validate(); err != nil {
		return err
	}

	aniOpts, err := cliutil.BuildANIOptions(ctx, &af.ANIFlags)
	if err != nil {
		return err
	}
	deltaANIOpts := []delta.ANIOption{
		delta.WithANIOptions(aniOpts...),
	}
	if af.Expr != "" {
		deltaANIOpts = append(deltaANIOpts, delta.WithANIFilterExpr(af.Expr))
	}

	return cliutil.WithIO(c.in, c.out, args, af.Output, func(in io.Reader, out io.Writer) error {
		results, _, err := delta.ComputeANI(ctx, in, deltaANIOpts...)
		if err != nil {
			return err
		}
		return cliutil.WriteANIResults(out, results, af.Format.Value)
	})
}
