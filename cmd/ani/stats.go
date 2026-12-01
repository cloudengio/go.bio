// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/cmdutil/flags"
)

type statsFlags struct {
	Expr        string                           `subcmd:"expr,,optional boolean filter expression applied before computing statistics"`
	InputFormat flags.Enum[inputFormat]          `subcmd:"input-format,auto,'input format: auto or one of the formats accepted by the format= operand (see ani operands); auto rejects a headerless 5-column table whose last two columns are integers no greater than 100 as ambiguous between fastANI and BLAST/MUMmer'"`
	Format      flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output      string                           `subcmd:"output,,output file path (defaults to stdout)"`
}

type statsCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *statsCommand) run(ctx context.Context, values any, args []string) error {
	sf := values.(*statsFlags)
	opts := []ani.StatsOption{
		ani.WithANIOptions(ani.WithFormat(ani.Format(sf.InputFormat.Value))),
	}
	if sf.Expr != "" {
		opts = append(opts, ani.WithFilterExpr(sf.Expr))
	}
	return cliutil.WithIO(c.in, c.out, args, sf.Output, func(in io.Reader, out io.Writer) error {
		s, err := ani.ComputeStats(ctx, in, opts...)
		if err != nil {
			return err
		}
		if sf.Format.Value == cliutil.OutputJSON {
			return cliutil.WriteJSON(out, s)
		}
		_, err = fmt.Fprintln(out, s.String())
		return err
	})
}
