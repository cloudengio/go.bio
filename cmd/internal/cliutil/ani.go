// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package cliutil

import (
	"bufio"
	"context"
	"fmt"
	"io"

	pafani "cloudeng.io/bio/formats/paf/ani"
	"cloudeng.io/cmdutil/flags"
)

// ANIOutputFormat identifies the output format for pairwise ANI commands.
type ANIOutputFormat string

const (
	// ANIFormatTSV writes tab-separated reference, query, C, I_local, I_global rows.
	ANIFormatTSV ANIOutputFormat = "tsv"
	// ANIFormatANI writes 4-column query, reference, ANI percentage, covered fraction rows.
	ANIFormatANI ANIOutputFormat = "ani"
	// ANIFormatJSON writes a JSON array of [pafani.Result] values.
	ANIFormatJSON ANIOutputFormat = "json"
)

// EnumValues implements [flags.EnumValue].
func (ANIOutputFormat) EnumValues() map[string]ANIOutputFormat {
	return map[string]ANIOutputFormat{
		string(ANIFormatTSV):  ANIFormatTSV,
		string(ANIFormatANI):  ANIFormatANI,
		string(ANIFormatJSON): ANIFormatJSON,
	}
}

// ANIScoringFlag adapts [pafani.Scoring] for [flags.Enum].
type ANIScoringFlag pafani.Scoring

var aniScoringValues = map[string]ANIScoringFlag{
	pafani.ScoringPAF2ANI.String(): ANIScoringFlag(pafani.ScoringPAF2ANI),
	pafani.ScoringMUMmer.String():  ANIScoringFlag(pafani.ScoringMUMmer),
}

// EnumValues implements [flags.EnumValue].
func (ANIScoringFlag) EnumValues() map[string]ANIScoringFlag {
	return aniScoringValues
}

// ANITiesFlag adapts [pafani.TieBreak] for [flags.Enum].
type ANITiesFlag pafani.TieBreak

var aniTiesValues = map[string]ANITiesFlag{
	pafani.TieOrdered.String(): ANITiesFlag(pafani.TieOrdered),
	pafani.TieRandom.String():  ANITiesFlag(pafani.TieRandom),
	pafani.TieInput.String():   ANITiesFlag(pafani.TieInput),
}

// EnumValues implements [flags.EnumValue].
func (ANITiesFlag) EnumValues() map[string]ANITiesFlag {
	return aniTiesValues
}

// ANIFlags holds the CLI flags shared between pairwise ANI commands (`paf ani`
// and `delta ani`). Callers apply their own format-specific filter parser to
// Expr.
type ANIFlags struct {
	Fasta         string                      `subcmd:"fasta,,'optional sequence length or index file (.fidx, .fai, .len, or plain/gzipped FASTA)'"`
	Expr          string                      `subcmd:"expr,,optional boolean filter expression applied before computing ANI"`
	MinCoverage   float64                     `subcmd:"min-coverage,0.0,'minimum unique query coverage in [0, 1] to emit a pair'"`
	MinIdentity   float64                     `subcmd:"min-identity,0.0,'minimum local identity in [0, 1] to emit a pair'"`
	DeltaFilter   bool                        `subcmd:"delta-filter,true,apply MUMmer delta-filter -q -r (1-to-1 LIS block filtering) per pair"`
	Scoring       flags.Enum[ANIScoringFlag]  `subcmd:"scoring,paf2ani,'delta filter scoring: paf2ani (each pair separately, as MobMess paf2ani) or mummer (each sequence, as MUMmer delta-filter -q -r)'"`
	Ties          flags.Enum[ANITiesFlag]     `subcmd:"ties,ordered,'how the delta filter breaks ties: ordered (deterministic), random (as delta-filter; see --seed), or input (by input order, as paf2ani with one thread)'"`
	Seed          uint64                      `subcmd:"seed,1,seed for --ties=random"`
	MaxOverlap    float64                     `subcmd:"max-overlap,100,'maximum overlap of chained alignments, as a percentage of either, for --scoring=mummer (delta-filter -o)'"`
	Epsilon       float64                     `subcmd:"epsilon,-1,'score difference, as a percentage, within which chains are equivalent for --scoring=mummer (delta-filter -e); negative keeps one best chain, otherwise all equivalent chains are kept'"`
	SelfDiagonals bool                        `subcmd:"self-diagonals,true,emit missing 1.0 self-diagonals when --fasta is provided"`
	Threads       int                         `subcmd:"threads,0,number of worker goroutines (defaults to CPU count)"`
	Format        flags.Enum[ANIOutputFormat] `subcmd:"format,tsv,'output format: tsv (reference, query, C, I_local, I_global), ani, or json'"`
	Output        string                      `subcmd:"output,,output file path (defaults to stdout)"`
}

// Validate checks ANI flag bounds and ensures Output does not collide with
// Fasta.
func (af *ANIFlags) Validate() error {
	if af.Threads < 0 {
		return fmt.Errorf("--threads must be >= 0, got %d", af.Threads)
	}
	if af.Fasta != "" {
		return CheckDistinct(af.Fasta, af.Output)
	}
	return nil
}

// BuildANIOptions converts af into [pafani.Option] values (excluding filter
// expressions, which depend on the alignment format).
func BuildANIOptions(ctx context.Context, af *ANIFlags) ([]pafani.Option, error) {
	opts := []pafani.Option{
		pafani.WithMinCoverage(af.MinCoverage),
		pafani.WithMinIdentity(af.MinIdentity),
		pafani.WithDeltaFilter(af.DeltaFilter),
		pafani.WithSelfDiagonals(af.SelfDiagonals),
		pafani.WithScoring(pafani.Scoring(af.Scoring.Value)),
		pafani.WithTieBreak(pafani.TieBreak(af.Ties.Value)),
		pafani.WithSeed(af.Seed),
		pafani.WithMaxOverlap(af.MaxOverlap),
		pafani.WithEpsilon(af.Epsilon),
	}
	if af.Threads > 0 {
		opts = append(opts, pafani.WithWorkers(af.Threads))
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

// WriteANIResults formats results to out according to format.
func WriteANIResults(out io.Writer, results []pafani.Result, format ANIOutputFormat) error {
	if format == ANIFormatJSON {
		if results == nil {
			results = []pafani.Result{}
		}
		return WriteJSON(out, results)
	}
	bw := bufio.NewWriterSize(out, 64*1024)
	if format == ANIFormatTSV {
		if _, err := bw.WriteString(pafani.TSVHeader); err != nil {
			return err
		}
	}
	buf := make([]byte, 0, 128)
	for _, res := range results {
		buf = buf[:0]
		if format == ANIFormatANI {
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
