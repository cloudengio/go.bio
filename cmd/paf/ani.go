// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"context"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	pafani "cloudeng.io/bio/formats/paf/ani"
	"cloudeng.io/cmdutil/flags"
)

type aniOutputFormat string

const (
	aniFormatTSV  aniOutputFormat = "tsv"
	aniFormatANI  aniOutputFormat = "ani"
	aniFormatJSON aniOutputFormat = "json"
)

func (aniOutputFormat) EnumValues() map[string]aniOutputFormat {
	return map[string]aniOutputFormat{
		string(aniFormatTSV):  aniFormatTSV,
		string(aniFormatANI):  aniFormatANI,
		string(aniFormatJSON): aniFormatJSON,
	}
}

type aniScoring string

const (
	aniScoringPAF2ANI aniScoring = "paf2ani"
	aniScoringMUMmer  aniScoring = "mummer"
)

func (aniScoring) EnumValues() map[string]aniScoring {
	return map[string]aniScoring{
		string(aniScoringPAF2ANI): aniScoringPAF2ANI,
		string(aniScoringMUMmer):  aniScoringMUMmer,
	}
}

type aniTies string

const (
	aniTiesOrdered aniTies = "ordered"
	aniTiesRandom  aniTies = "random"
	aniTiesInput   aniTies = "input"
)

func (aniTies) EnumValues() map[string]aniTies {
	return map[string]aniTies{
		string(aniTiesOrdered): aniTiesOrdered,
		string(aniTiesRandom):  aniTiesRandom,
		string(aniTiesInput):   aniTiesInput,
	}
}

type aniFlags struct {
	Fasta         string                      `subcmd:"fasta,,'optional sequence length or index file (.fidx, .fai, .len, or plain/gzipped FASTA)'"`
	Expr          string                      `subcmd:"expr,,optional boolean filter expression applied before computing ANI"`
	MinCoverage   float64                     `subcmd:"min-coverage,0.0,'minimum unique query coverage in [0, 1] to emit a pair'"`
	MinIdentity   float64                     `subcmd:"min-identity,0.0,'minimum local identity in [0, 1] to emit a pair'"`
	UseDv         bool                        `subcmd:"use-dv,true,use minimap2 de:f: or dv:f: divergence tag when present to estimate matches"`
	DeltaFilter   bool                        `subcmd:"delta-filter,true,apply MUMmer delta-filter -q -r (1-to-1 LIS block filtering) per pair"`
	Scoring       flags.Enum[aniScoring]      `subcmd:"scoring,paf2ani,'delta filter scoring: paf2ani (each pair separately, as MobMess paf2ani) or mummer (each sequence, as MUMmer delta-filter -q -r)'"`
	Ties          flags.Enum[aniTies]         `subcmd:"ties,ordered,'how the delta filter breaks ties: ordered (deterministic), random (as delta-filter; see --seed), or input (by input order, as paf2ani with one thread)'"`
	Seed          uint64                      `subcmd:"seed,1,seed for --ties=random"`
	MaxOverlap    float64                     `subcmd:"max-overlap,100,'maximum overlap of chained alignments, as a percentage of either, for --scoring=mummer (delta-filter -o)'"`
	Epsilon       float64                     `subcmd:"epsilon,-1,'score difference, as a percentage, within which chains are equivalent for --scoring=mummer (delta-filter -e); negative keeps one best chain, otherwise all equivalent chains are kept'"`
	SelfDiagonals bool                        `subcmd:"self-diagonals,true,emit missing 1.0 self-diagonals when --fasta is provided"`
	Threads       int                         `subcmd:"threads,0,number of worker goroutines (defaults to CPU count)"`
	Format        flags.Enum[aniOutputFormat] `subcmd:"format,tsv,'output format: tsv (reference, query, C, I_local, I_global), ani, or json'"`
	Output        string                      `subcmd:"output,,output file path (defaults to stdout)"`
}

type aniCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *aniCommand) run(ctx context.Context, values any, args []string) error {
	af := values.(*aniFlags)
	if af.Threads < 0 {
		return fmt.Errorf("--threads must be >= 0, got %d", af.Threads)
	}
	if af.Fasta != "" {
		if err := cliutil.CheckDistinct(af.Fasta, af.Output); err != nil {
			return err
		}
	}

	opts, err := buildANIOptions(ctx, af)
	if err != nil {
		return err
	}

	return cliutil.WithIO(c.in, c.out, args, af.Output, func(in io.Reader, out io.Writer) error {
		results, _, err := pafani.Compute(ctx, in, opts...)
		if err != nil {
			return err
		}
		return writeANIResults(out, results, af.Format.Value)
	})
}

func buildANIOptions(ctx context.Context, af *aniFlags) ([]pafani.Option, error) {
	opts := []pafani.Option{
		pafani.WithMinCoverage(af.MinCoverage),
		pafani.WithMinIdentity(af.MinIdentity),
		pafani.WithUseDivergence(af.UseDv),
		pafani.WithDeltaFilter(af.DeltaFilter),
		pafani.WithSelfDiagonals(af.SelfDiagonals),
		pafani.WithScoring(map[aniScoring]pafani.Scoring{
			aniScoringPAF2ANI: pafani.ScoringPAF2ANI,
			aniScoringMUMmer:  pafani.ScoringMUMmer,
		}[af.Scoring.Value]),
		pafani.WithTieBreak(map[aniTies]pafani.TieBreak{
			aniTiesOrdered: pafani.TieOrdered,
			aniTiesRandom:  pafani.TieRandom,
			aniTiesInput:   pafani.TieInput,
		}[af.Ties.Value]),
		pafani.WithSeed(af.Seed),
		pafani.WithMaxOverlap(af.MaxOverlap),
		pafani.WithEpsilon(af.Epsilon),
	}
	if af.Threads > 0 {
		opts = append(opts, pafani.WithWorkers(af.Threads))
	}
	if af.Expr != "" {
		opts = append(opts, pafani.WithFilterExpr(af.Expr))
	}
	if af.Fasta != "" {
		seqs, err := pafani.OpenSequences(ctx, af.Fasta)
		if err != nil {
			return nil, err
		}
		opts = append(opts, pafani.WithSequences(seqs))
	}
	return opts, nil
}

func writeANIResults(out io.Writer, results []pafani.Result, format aniOutputFormat) error {
	if format == aniFormatJSON {
		if results == nil {
			results = []pafani.Result{}
		}
		return cliutil.WriteJSON(out, results)
	}
	bw := bufio.NewWriterSize(out, 64*1024)
	if format == aniFormatTSV {
		if _, err := bw.WriteString(pafani.TSVHeader); err != nil {
			return err
		}
	}
	buf := make([]byte, 0, 128)
	for _, res := range results {
		buf = buf[:0]
		if format == aniFormatANI {
			buf, _ = res.ToANI().AppendText(buf)
		} else {
			buf = res.AppendTSV(buf)
		}
		buf = append(buf, '\n')
		if _, err := bw.Write(buf); err != nil {
			return err
		}
	}
	return bw.Flush()
}
