// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/cmdutil/flags"
)

// normalizedHeader is the header written by 'ani filter --normalize'; it is
// recognized as a BLAST-style table when read back.
const normalizedHeader = "Query\tReference\tANI\tAlign_fraction_query\tAlign_fraction_ref\n"

type inputFormat string

func (inputFormat) EnumValues() map[string]inputFormat {
	m := map[string]inputFormat{}
	for _, f := range ani.Formats() {
		m[string(f)] = inputFormat(f)
	}
	return m
}

type filterFlags struct {
	Expr        string                  `subcmd:"expr,,boolean filter expression (see 'ani operands')"`
	InputFormat flags.Enum[inputFormat] `subcmd:"input-format,auto,'input format: auto or one of the formats accepted by the format= operand (see ani operands); auto rejects a headerless 5-column table whose last two columns are integers no greater than 100 as ambiguous between fastANI and BLAST/MUMmer'"`
	Output      string                  `subcmd:"output,,output file path (defaults to stdout)"`
	Count       bool                    `subcmd:"count,false,print only the count of matching records"`
	Normalize   bool                    `subcmd:"normalize,false,'write the normalized columns Query, Reference, ANI, Align_fraction_query and Align_fraction_ref rather than the input header, comment and record lines unchanged'"`
}

type filterCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *filterCommand) run(ctx context.Context, values any, args []string) error {
	fv := values.(*filterFlags)
	expr, err := ani.ParseFilter(fv.Expr)
	if err != nil {
		return err
	}
	if expr.IsEmpty() {
		return errors.New("--expr is required")
	}
	return cliutil.WithIO(c.in, c.out, args, fv.Output, func(in io.Reader, out io.Writer) error {
		rd := ani.NewReader(in,
			ani.WithFormat(ani.Format(fv.InputFormat.Value)),
			ani.WithRawRecords(!fv.Normalize && !fv.Count))
		f := cliutil.Filter[ani.T]{
			Expr:      expr,
			CountOnly: fv.Count,
			// By default the input's header and comment lines and the
			// matching records are written unchanged, so that the output
			// is in the same format as the input.
			Header: rd.Header,
			AppendRecord: func(b []byte, rec *ani.T) []byte {
				return append(b, rec.Raw...)
			},
		}
		if fv.Normalize {
			f.Header = func() []byte { return []byte(normalizedHeader) }
			f.AppendRecord = func(b []byte, rec *ani.T) []byte {
				b, _ = rec.AppendText(b)
				return b
			}
		}
		sc := rd.Scanner()
		defer func() { _ = sc.Close() }()
		return f.Run(ctx, sc, out)
	})
}

func (c *filterCommand) listOperands(_ context.Context, _ any, _ []string) error {
	return cliutil.ListOperands(c.out, ani.NewFilterParser())
}
