// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"context"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/delta"
	"cloudeng.io/cmdutil/boolexpr"
)

type toPAFFlags struct {
	Expr   string `subcmd:"expr,,optional boolean filter expression applied before conversion"`
	CIGAR  bool   `subcmd:"cigar,true,emit cg:Z: CIGAR tag matching paftools.js delta2paf"`
	Output string `subcmd:"output,,output file path (defaults to stdout)"`
}

type toPAFCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *toPAFCommand) run(ctx context.Context, values any, args []string) error {
	tf := values.(*toPAFFlags)
	var expr boolexpr.T
	if tf.Expr != "" {
		var err error
		expr, err = delta.ParseFilter(tf.Expr)
		if err != nil {
			return err
		}
	}

	var deltaOpts []delta.Option
	if !tf.CIGAR {
		deltaOpts = append(deltaOpts, delta.WithSkipDeltas(true))
	}

	return cliutil.WithIO(c.in, c.out, args, tf.Output, func(in io.Reader, out io.Writer) error {
		sc := delta.NewScanner(in, deltaOpts...)
		defer func() { _ = sc.Close() }()

		bw := bufio.NewWriterSize(out, 256*1024)
		buf := make([]byte, 0, 256)
		hasFilter := !expr.IsEmpty()
		var rec delta.T
		for sc.Scan(ctx) {
			rec = sc.Data()
			if hasFilter && !expr.Eval(&rec) {
				continue
			}
			pafRec, err := rec.ToPAF(tf.CIGAR)
			if err != nil {
				return err
			}
			buf = buf[:0]
			buf, _ = pafRec.AppendText(buf)
			buf = append(buf, '\n')
			if _, err := bw.Write(buf); err != nil {
				return err
			}
		}
		if err := sc.Err(); err != nil {
			return err
		}
		return bw.Flush()
	})
}
