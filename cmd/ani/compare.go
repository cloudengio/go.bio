// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"cmp"
	"context"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/bio/formats/compare"
	"cloudeng.io/cmdutil/flags"
)

type compareFlags struct {
	InputFormatA flags.Enum[inputFormat]          `subcmd:"input-format-a,auto,'input format for first file: auto, fastani, skani, blast, mummer, mash, or sourmash'"`
	InputFormatB flags.Enum[inputFormat]          `subcmd:"input-format-b,auto,'input format for second file: auto, fastani, skani, blast, mummer, mash, or sourmash'"`
	Expr         string                           `subcmd:"expr,,optional boolean filter expression applied to both inputs"`
	ExprA        string                           `subcmd:"expr-a,,optional boolean filter expression for first file (overrides --expr)"`
	ExprB        string                           `subcmd:"expr-b,,optional boolean filter expression for second file (overrides --expr)"`
	ANIThresh    float64                          `subcmd:"ani-threshold,1.0,'|ANI_B - ANI_A| percentage-point threshold counted in summary'"`
	AFThresh     float64                          `subcmd:"af-threshold,5.0,'|AF_B - AF_A| percentage-point threshold counted in summary'"`
	Shards       int                              `subcmd:"shards,64,'number of hash-partitioned temporary shard buckets (1 disables disk sharding)'"`
	TempDir      string                           `subcmd:"temp-dir,,directory for temporary shard files (defaults to system temp dir)"`
	Threads      int                              `subcmd:"threads,0,number of worker goroutines (defaults to CPU count)"`
	Top          int                              `subcmd:"top,20,number of top disagreement pairs to report"`
	PairsOut     string                           `subcmd:"pairs-out,,optional TSV file path to write per-pair comparison rows"`
	Format       flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output       string                           `subcmd:"output,,output file path (defaults to stdout)"`
}

type compareCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *compareCommand) run(ctx context.Context, values any, args []string) error {
	cf := values.(*compareFlags)
	if cf.Shards < 1 {
		return fmt.Errorf("--shards must be >= 1, got %d", cf.Shards)
	}
	if cf.Threads < 0 {
		return fmt.Errorf("--threads must be >= 0, got %d", cf.Threads)
	}
	if cf.Top < 0 {
		return fmt.Errorf("--top must be >= 0, got %d", cf.Top)
	}
	exprA := cmp.Or(cf.ExprA, cf.Expr)
	exprB := cmp.Or(cf.ExprB, cf.Expr)

	return cliutil.OpenTwoInputsAndOutputs(c.in, c.out, args, cf.Output, cf.PairsOut,
		func(inA, inB io.Reader, out io.Writer, pairsBW *bufio.Writer) error {
			opts := []compare.ANIOption{
				compare.WithANIFormatA(ani.Format(cf.InputFormatA.Value)),
				compare.WithANIFormatB(ani.Format(cf.InputFormatB.Value)),
				compare.WithANIThreshold(cf.ANIThresh),
				compare.WithAFThreshold(cf.AFThresh),
				compare.WithANIShards(cf.Shards),
				compare.WithANITempDir(cf.TempDir),
				compare.WithANITopOutliers(cf.Top),
			}
			if cf.Threads > 0 {
				opts = append(opts, compare.WithANIWorkers(cf.Threads))
			}
			if exprA != "" {
				opts = append(opts, compare.WithANIFilterExprA(exprA))
			}
			if exprB != "" {
				opts = append(opts, compare.WithANIFilterExprB(exprB))
			}
			if pairsBW != nil {
				if _, err := pairsBW.WriteString("reference\tquery\tin_a\tin_b\tani_a\tani_b\tdiff_ani\taf_query_a\taf_query_b\tdiff_af_query\taf_ref_a\taf_ref_b\tdiff_af_ref\n"); err != nil {
					return err
				}
				opts = append(opts, compare.WithANIPairCallback(func(p compare.ANIPair) error {
					_, err := fmt.Fprintf(pairsBW, "%s\t%s\t%t\t%t\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n",
						p.Reference, p.Query, p.InA, p.InB, p.ANIA, p.ANIB, p.DiffANI,
						p.AFQueryA, p.AFQueryB, p.DiffAFQuery, p.AFRefA, p.AFRefB, p.DiffAFRef)
					return err
				}))
			}
			res, err := compare.ANI(ctx, inA, inB, opts...)
			if err != nil {
				return err
			}
			if cf.Format.Value == cliutil.OutputJSON {
				return cliutil.WriteJSON(out, res)
			}
			_, err = fmt.Fprintln(out, res.String())
			return err
		})
}
