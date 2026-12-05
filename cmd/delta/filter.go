// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/delta"
)

type filterFlags struct {
	Expr   string `subcmd:"expr,,boolean filter expression (see 'delta operands')"`
	Output string `subcmd:"output,,output file path (defaults to stdout)"`
	Count  bool   `subcmd:"count,false,print only the count of matching records"`
}

type filterCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *filterCommand) run(ctx context.Context, values any, args []string) error {
	fv := values.(*filterFlags)
	expr, err := delta.ParseFilter(fv.Expr)
	if err != nil {
		return err
	}
	if expr.IsEmpty() {
		return errors.New("--expr is required")
	}

	var deltaOpts []delta.Option
	if fv.Count {
		deltaOpts = append(deltaOpts, delta.WithSkipDeltas(true))
	}

	return cliutil.WithIO(c.in, c.out, args, fv.Output, func(in io.Reader, out io.Writer) error {
		dr := delta.NewReader(in, deltaOpts...)
		hdr, err := dr.ReadHeader()
		if err != nil {
			return err
		}
		sc := dr.Scanner()
		defer func() { _ = sc.Close() }()

		var w *delta.Writer
		if !fv.Count && hdr.Program != "" {
			w = delta.NewWriter(out)
			if err := w.WriteHeader(hdr); err != nil {
				return err
			}
		}

		var count int64
		var rec delta.T
		for sc.Scan(ctx) {
			rec = sc.Data()
			if !expr.Eval(&rec) {
				continue
			}
			count++
			if w != nil {
				if err := w.WriteRecord(rec); err != nil {
					return err
				}
			}
		}
		if err := sc.Err(); err != nil {
			return err
		}
		if fv.Count {
			_, err := fmt.Fprintf(out, "%d\n", count)
			return err
		}
		if w != nil {
			return w.Flush()
		}
		return nil
	})
}

func (c *filterCommand) listOperands(_ context.Context, _ any, _ []string) error {
	return cliutil.ListOperands(c.out, delta.NewFilterParser())
}
