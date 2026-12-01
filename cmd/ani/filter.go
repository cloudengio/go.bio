// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/cmdutil/boolexpr"
	"cloudeng.io/cmdutil/flags"
)

type inputFormat string

func (inputFormat) EnumValues() map[string]inputFormat {
	return map[string]inputFormat{
		"auto":     inputFormat(ani.FormatAuto),
		"fastani":  inputFormat(ani.FormatFastANI),
		"skani":    inputFormat(ani.FormatSkani),
		"blast":    inputFormat(ani.FormatBLAST),
		"mummer":   inputFormat(ani.FormatMUMmer),
		"mash":     inputFormat(ani.FormatMash),
		"sourmash": inputFormat(ani.FormatSourmash),
	}
}

type filterFlags struct {
	Expr   string                  `subcmd:"expr,,boolean filter expression (see 'ani operands')"`
	Format flags.Enum[inputFormat] `subcmd:"format,auto,'input format: auto, fastani, skani, blast, mummer, mash, or sourmash'"`
	Output string                  `subcmd:"output,,output file path (defaults to stdout)"`
	Count  bool                    `subcmd:"count,false,print only the count of matching records"`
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
		sc := ani.NewScanner(in, ani.WithFormat(ani.Format(fv.Format.Value)))
		defer func() { _ = sc.Close() }()
		matched, err := writeFiltered(ctx, sc, out, expr, fv.Count)
		if err := sc.Err(); err != nil {
			return err
		}
		if err != nil {
			return err
		}
		if fv.Count {
			_, err = fmt.Fprintf(out, "%d\n", matched)
		}
		return err
	})
}

func writeFiltered(ctx context.Context, sc *stream.Scanner[ani.T], out io.Writer, expr boolexpr.T, countOnly bool) (int64, error) {
	var bw *bufio.Writer
	var buf []byte
	if !countOnly {
		bw = bufio.NewWriterSize(out, 64*1024)
		buf = make([]byte, 0, 256)
	}

	var matched int64
	// rec is declared outside the loop so that passing &rec to Eval
	// allocates once rather than once per record.
	var rec ani.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if !expr.Eval(&rec) {
			continue
		}
		matched++
		if countOnly {
			continue
		}
		buf, _ = rec.AppendText(buf[:0])
		buf = append(buf, '\n')
		if _, err := bw.Write(buf); err != nil {
			return matched, err
		}
	}
	if bw != nil {
		return matched, bw.Flush()
	}
	return matched, nil
}

func (c *filterCommand) listOperands(_ context.Context, _ any, _ []string) error {
	for _, op := range ani.NewFilterParser().ListOperands() {
		if _, err := fmt.Fprintln(c.out, op.Document()); err != nil {
			return err
		}
	}
	return nil
}
