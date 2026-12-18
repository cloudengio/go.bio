// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/delta"
	"cloudeng.io/cmdutil/flags"
)

type statsFlags struct {
	Expr   string                           `subcmd:"expr,,optional boolean filter expression applied before computing statistics"`
	Format flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output string                           `subcmd:"output,,output file path (defaults to stdout)"`
}

type statsCommand struct {
	in  io.Reader
	out io.Writer
}

type statsJSON struct {
	delta.Stats
	MeanRefLength       float64 `json:"mean_ref_length"`
	MeanQueryLength     float64 `json:"mean_query_length"`
	MeanAlignmentLength float64 `json:"mean_alignment_length"`
	MeanIdentity        float64 `json:"mean_identity"`
}

func (c *statsCommand) run(ctx context.Context, values any, args []string) error {
	sf := values.(*statsFlags)
	var opts []delta.StatsOption
	if sf.Expr != "" {
		opts = append(opts, delta.WithFilterExpr(sf.Expr))
	}
	return cliutil.WithIO(c.in, c.out, args, sf.Output, func(in io.Reader, out io.Writer) error {
		s, err := delta.ComputeStats(ctx, in, opts...)
		if err != nil {
			return err
		}
		if sf.Format.Value == cliutil.OutputJSON {
			return cliutil.WriteJSON(out, statsJSON{
				Stats:               s,
				MeanRefLength:       s.MeanRefLength(),
				MeanQueryLength:     s.MeanQueryLength(),
				MeanAlignmentLength: s.MeanAlignmentLength(),
				MeanIdentity:        s.MeanIdentity(),
			})
		}
		_, err = fmt.Fprintln(out, s.String())
		return err
	})
}
