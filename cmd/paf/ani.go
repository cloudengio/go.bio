// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

type aniFlags struct {
	cliutil.ANIFlags
	UseDv bool `subcmd:"use-dv,true,use minimap2 de:f: or dv:f: divergence tag when present to estimate matches"`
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

	opts, err := cliutil.BuildANIOptions(ctx, &af.ANIFlags)
	if err != nil {
		return err
	}
	opts = append(opts, pafani.WithUseDivergence(af.UseDv))
	if af.Expr != "" {
		opts = append(opts, pafani.WithFilterExpr(af.Expr))
	}

	return cliutil.WithIO(c.in, c.out, args, af.Output, func(in io.Reader, out io.Writer) error {
		results, _, err := pafani.Compute(ctx, in, opts...)
		if err != nil {
			return err
		}
		return cliutil.WriteANIResults(out, results, af.Format.Value)
	})
}
