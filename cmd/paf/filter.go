// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/paf"
)

type filterFlags struct {
	Expr     string `subcmd:"expr,,boolean filter expression (see 'paf operands')"`
	Output   string `subcmd:"output,,output file path (defaults to stdout)"`
	Count    bool   `subcmd:"count,false,print only the count of matching records"`
	SkipTags bool   `subcmd:"skip-tags,false,omit optional tags when parsing and writing"`
}

type filterCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *filterCommand) run(ctx context.Context, values any, args []string) error {
	fv := values.(*filterFlags)
	expr, err := paf.ParseFilter(fv.Expr)
	if err != nil {
		return err
	}
	if expr.IsEmpty() {
		return errors.New("--expr is required")
	}
	usesTags := paf.ExprUsesTags(expr)
	if fv.SkipTags && usesTags {
		return errors.New("--skip-tags cannot be used with tag or has-tag operands")
	}

	var pafOpts []paf.Option
	// Tags are not needed when the expression does not refer to them and
	// they are not being written out.
	if fv.SkipTags || (fv.Count && !usesTags) {
		pafOpts = append(pafOpts, paf.WithSkipTags(true))
	}

	f := cliutil.Filter[paf.T]{
		Expr:      expr,
		CountOnly: fv.Count,
		AppendRecord: func(b []byte, rec *paf.T) []byte {
			b, _ = rec.AppendText(b)
			return b
		},
	}
	return cliutil.WithIO(c.in, c.out, args, fv.Output, func(in io.Reader, out io.Writer) error {
		sc := paf.NewScanner(in, pafOpts...)
		defer func() { _ = sc.Close() }()
		return f.Run(ctx, sc, out)
	})
}

func (c *filterCommand) listOperands(_ context.Context, _ any, _ []string) error {
	return cliutil.ListOperands(c.out, paf.NewFilterParser())
}
