// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/cmdutil/flags"
)

type alphabetFlag fasta.Alphabet

func (alphabetFlag) EnumValues() map[string]alphabetFlag {
	return map[string]alphabetFlag{
		"any":     alphabetFlag(fasta.AlphabetAny),
		"dna":     alphabetFlag(fasta.AlphabetDNA),
		"rna":     alphabetFlag(fasta.AlphabetRNA),
		"protein": alphabetFlag(fasta.AlphabetProtein),
	}
}

type filterFlags struct {
	Expr      string                   `subcmd:"expr,,boolean filter expression (see 'fasta operands')"`
	Alphabet  flags.Enum[alphabetFlag] `subcmd:"alphabet,any,'sequence alphabet validation: any, dna, rna, or protein'"`
	Uppercase bool                     `subcmd:"uppercase,false,normalize sequence letters to uppercase"`
	Width     int                      `subcmd:"width,70,sequence wrap width in characters (0 for unwrapped)"`
	Output    string                   `subcmd:"output,,output file path (defaults to stdout)"`
	Count     bool                     `subcmd:"count,false,print only the count of matching records"`
}

type filterCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *filterCommand) run(ctx context.Context, values any, args []string) error {
	fv := values.(*filterFlags)
	if fv.Width < 0 {
		return errors.New("--width must be >= 0")
	}
	expr, err := fasta.ParseFilter(fv.Expr)
	if err != nil {
		return err
	}
	if expr.IsEmpty() {
		return errors.New("--expr is required")
	}

	opts := []fasta.Option{
		fasta.WithAlphabet(fasta.Alphabet(fv.Alphabet.Value)),
		fasta.WithUppercase(fv.Uppercase),
	}

	return cliutil.WithIO(c.in, c.out, args, fv.Output, func(in io.Reader, out io.Writer) error {
		sc := fasta.NewScanner(in, opts...)
		defer func() { _ = sc.Close() }()
		f := cliutil.Filter[fasta.T]{
			Expr:      expr,
			CountOnly: fv.Count,
			AppendRecord: func(b []byte, rec *fasta.T) []byte {
				b, _ = rec.AppendWrapped(b, fv.Width)
				return b
			},
		}
		return f.Run(ctx, sc, out)
	})
}

func (c *filterCommand) listOperands(_ context.Context, _ any, _ []string) error {
	return cliutil.ListOperands(c.out, fasta.NewFilterParser())
}
