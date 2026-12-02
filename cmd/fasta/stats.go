// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/cmdutil/flags"
)

type statsFlags struct {
	Expr     string                           `subcmd:"expr,,optional boolean filter expression applied before computing statistics"`
	Alphabet flags.Enum[alphabetFlag]         `subcmd:"alphabet,any,'sequence alphabet validation: any, dna, rna, or protein; lowercase (soft-masked) bases are always accepted and are reported as soft_masked, so there is no --uppercase option'"`
	Format   flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output   string                           `subcmd:"output,,output file path (defaults to stdout)"`
}

type statsCommand struct {
	in  io.Reader
	out io.Writer
}

type statsJSON struct {
	fasta.Stats
	MeanLength   float64 `json:"mean_length"`
	MedianLength float64 `json:"median_length"`
	N50          int64   `json:"n50"`
	L50          int64   `json:"l50"`
	N90          int64   `json:"n90"`
	L90          int64   `json:"l90"`
	GCContent    float64 `json:"gc_content"`
	NFraction    float64 `json:"n_fraction"`
}

func (c *statsCommand) run(ctx context.Context, values any, args []string) error {
	sf := values.(*statsFlags)
	opts := []fasta.StatsOption{
		fasta.WithFASTAOptions(fasta.WithAlphabet(fasta.Alphabet(sf.Alphabet.Value))),
	}
	if sf.Expr != "" {
		opts = append(opts, fasta.WithFilterExpr(sf.Expr))
	}
	return cliutil.WithIO(c.in, c.out, args, sf.Output, func(in io.Reader, out io.Writer) error {
		s, err := fasta.ComputeStats(ctx, in, opts...)
		if err != nil {
			return err
		}
		if sf.Format.Value == cliutil.OutputJSON {
			n50, l50 := s.NX(50)
			n90, l90 := s.NX(90)
			return cliutil.WriteJSON(out, statsJSON{
				Stats:        s,
				MeanLength:   s.MeanLength(),
				MedianLength: s.MedianLength(),
				N50:          n50,
				L50:          l50,
				N90:          n90,
				L90:          l90,
				GCContent:    s.GCContent(),
				NFraction:    s.NFraction(),
			})
		}
		_, err = fmt.Fprintln(out, s.String())
		return err
	})
}
