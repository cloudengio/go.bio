// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package cliutil

import (
	"bufio"
	"cmp"
	"context"
	"errors"
	"fmt"
	"io"
	"strings"

	"cloudeng.io/bio/formats/compare"
	"cloudeng.io/cmdutil/flags"
)

// OpenTwoInputsAndOutputs opens two inputs named in args (supporting '-' for
// one stdin input and transparent gzip detection), checks output path
// distinctness against both inputs and an optional pairsOut path, creates atomic
// writers when file paths are given, and commits them cleanly.
func OpenTwoInputsAndOutputs(defaultIn io.Reader, defaultOut io.Writer, args []string, outPath, pairsOut string,
	fn func(inA, inB io.Reader, out io.Writer, pairsOut *bufio.Writer) error,
) (err error) {
	inPathA, inPathB, err := validateComparePaths(args, outPath, pairsOut)
	if err != nil {
		return err
	}

	inA, closeA, err := OpenInput(defaultIn, inPathA)
	if err != nil {
		return err
	}
	defer func() { err = errors.Join(err, closeA()) }()

	inB, closeB, err := OpenInput(defaultIn, inPathB)
	if err != nil {
		return err
	}
	defer func() { err = errors.Join(err, closeB()) }()

	out, commitOut, err := openCompareOutput(defaultOut, outPath)
	if err != nil {
		return err
	}
	pairsBW, commitPairs, err := openPairsWriter(pairsOut)
	if err != nil {
		return commitOut(err)
	}

	runErr := fn(inA, inB, out, pairsBW)
	return errors.Join(commitOut(runErr), commitPairs(runErr))
}

func validateComparePaths(args []string, outPath, pairsOut string) (string, string, error) {
	if len(args) != 2 {
		return "", "", fmt.Errorf("expected 2 input files, got %d", len(args))
	}
	inPathA, inPathB := InputPath(args[0:1]), InputPath(args[1:2])
	if inPathA == "" && inPathB == "" {
		return "", "", errors.New("at most one input can read from stdin")
	}
	for _, p := range []string{inPathA, inPathB} {
		if err := CheckDistinct(p, outPath); err != nil {
			return "", "", err
		}
		if err := CheckDistinct(p, pairsOut); err != nil {
			return "", "", err
		}
	}
	if !IsStdio(outPath) && !IsStdio(pairsOut) && outPath == pairsOut {
		return "", "", fmt.Errorf("--output and --pairs-out cannot name the same file %q", outPath)
	}
	return inPathA, inPathB, nil
}

func openCompareOutput(defaultOut io.Writer, outPath string) (io.Writer, func(error) error, error) {
	if IsStdio(outPath) {
		return defaultOut, func(e error) error { return e }, nil
	}
	return CreateOutput(outPath)
}

func openPairsWriter(pairsOut string) (*bufio.Writer, func(error) error, error) {
	if IsStdio(pairsOut) {
		return nil, func(e error) error { return e }, nil
	}
	pw, commit, err := CreateOutput(pairsOut)
	if err != nil {
		return nil, nil, err
	}
	bw := bufio.NewWriterSize(pw, 64*1024)
	return bw, func(e error) error {
		if e == nil {
			e = bw.Flush()
		}
		return commit(e)
	}, nil
}

// AlignFormatFlag adapts [compare.AlignFormat] for [flags.Enum].
type AlignFormatFlag compare.AlignFormat

var alignFormatValues = map[string]AlignFormatFlag{
	string(compare.AlignFormatAuto):  AlignFormatFlag(compare.AlignFormatAuto),
	string(compare.AlignFormatPAF):   AlignFormatFlag(compare.AlignFormatPAF),
	string(compare.AlignFormatDelta): AlignFormatFlag(compare.AlignFormatDelta),
}

// EnumValues implements [flags.EnumValue].
func (AlignFormatFlag) EnumValues() map[string]AlignFormatFlag {
	return alignFormatValues
}

// AlignCompareFlags holds CLI flags for `paf compare` and `delta compare`.
type AlignCompareFlags struct {
	FormatA   flags.Enum[AlignFormatFlag] `subcmd:"format-a,auto,'format of first input: auto, paf, or delta'"`
	FormatB   flags.Enum[AlignFormatFlag] `subcmd:"format-b,auto,'format of second input: auto, paf, or delta'"`
	Expr      string                      `subcmd:"expr,,optional boolean filter expression applied to both inputs"`
	ExprA     string                      `subcmd:"expr-a,,optional boolean filter expression for first input (overrides --expr)"`
	ExprB     string                      `subcmd:"expr-b,,optional boolean filter expression for second input (overrides --expr)"`
	UseDv     bool                        `subcmd:"use-dv,true,use minimap2 de:f: or dv:f: divergence tag on PAF inputs when present"`
	CovThresh float64                     `subcmd:"cov-threshold,0.05,'absolute coverage difference threshold in [0, 1] counted in summary'"`
	IDThresh  float64                     `subcmd:"id-threshold,0.01,'absolute identity difference threshold in [0, 1] counted in summary'"`
	MinBases  int64                       `subcmd:"min-bases,0,minimum union base span for reporting top disagreement outliers"`
	Shards    int                         `subcmd:"shards,64,'number of hash-partitioned temporary shard buckets (1 disables disk sharding)'"`
	TempDir   string                      `subcmd:"temp-dir,,directory for temporary shard files (defaults to system temp dir)"`
	Threads   int                         `subcmd:"threads,0,number of worker goroutines (defaults to CPU count)"`
	Top       int                         `subcmd:"top,20,number of top disagreement pairs to report"`
	PairsOut  string                      `subcmd:"pairs-out,,optional TSV file path to write per-pair comparison metrics"`
	Format    flags.Enum[OutputFormat]    `subcmd:"format,text,output format: text or json"`
	Output    string                      `subcmd:"output,,output file path (defaults to stdout)"`
}

// Validate checks bounds on AlignCompareFlags.
func (cf *AlignCompareFlags) Validate() error {
	if cf.Shards < 1 {
		return fmt.Errorf("--shards must be >= 1, got %d", cf.Shards)
	}
	if cf.Threads < 0 {
		return fmt.Errorf("--threads must be >= 0, got %d", cf.Threads)
	}
	if cf.Top < 0 {
		return fmt.Errorf("--top must be >= 0, got %d", cf.Top)
	}
	if cf.MinBases < 0 {
		return fmt.Errorf("--min-bases must be >= 0, got %d", cf.MinBases)
	}
	return nil
}

// RunAlignCompare executes a sharded comparison of two raw alignment files
// (PAF and/or MUMmer .delta).
func RunAlignCompare(ctx context.Context, defaultIn io.Reader, defaultOut io.Writer, cf *AlignCompareFlags, args []string) error {
	if err := cf.Validate(); err != nil {
		return err
	}
	exprA := cmp.Or(cf.ExprA, cf.Expr)
	exprB := cmp.Or(cf.ExprB, cf.Expr)

	return OpenTwoInputsAndOutputs(defaultIn, defaultOut, args, cf.Output, cf.PairsOut,
		func(inA, inB io.Reader, out io.Writer, pairsBW *bufio.Writer) error {
			opts := []compare.AlignOption{
				compare.WithAlignFormatA(compare.AlignFormat(cf.FormatA.Value)),
				compare.WithAlignFormatB(compare.AlignFormat(cf.FormatB.Value)),
				compare.WithAlignUseDivergence(cf.UseDv),
				compare.WithCoverageThreshold(cf.CovThresh),
				compare.WithIdentityThreshold(cf.IDThresh),
				compare.WithMinOutlierBases(cf.MinBases),
				compare.WithAlignShards(cf.Shards),
				compare.WithAlignTempDir(cf.TempDir),
				compare.WithAlignTopOutliers(cf.Top),
			}
			if cf.Threads > 0 {
				opts = append(opts, compare.WithAlignWorkers(cf.Threads))
			}
			if exprA != "" {
				opts = append(opts, compare.WithAlignFilterExprA(exprA))
			}
			if exprB != "" {
				opts = append(opts, compare.WithAlignFilterExprB(exprB))
			}
			if pairsBW != nil {
				if _, err := pairsBW.WriteString("reference\tquery\tref_len\tquery_len\tin_a\tin_b\tblocks_a\tblocks_b\tref_shared\tref_union\tref_jaccard\tquery_shared\tquery_union\tquery_jaccard\tref_cov_a\tref_cov_b\tquery_cov_a\tquery_cov_b\tidentity_a\tidentity_b\tstrand_a\tstrand_b\n"); err != nil {
					return err
				}
				opts = append(opts, compare.WithAlignPairCallback(func(p compare.AlignPair) error {
					_, err := fmt.Fprintf(pairsBW, "%s\t%s\t%d\t%d\t%t\t%t\t%d\t%d\t%d\t%d\t%.6f\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%s\t%s\n",
						p.Reference, p.Query, p.RefLength, p.QueryLength, p.InA, p.InB,
						p.BlocksA, p.BlocksB, p.RefSharedBases, p.RefUnionBases, p.RefJaccard,
						p.QuerySharedBases, p.QueryUnionBases, p.QueryJaccard,
						p.RefCovA, p.RefCovB, p.QueryCovA, p.QueryCovB,
						p.IdentityA, p.IdentityB, nonEmptyDash(p.StrandA), nonEmptyDash(p.StrandB))
					return err
				}))
			}
			res, err := compare.Alignments(ctx, inA, inB, opts...)
			if err != nil {
				return err
			}
			if cf.Format.Value == OutputJSON {
				return WriteJSON(out, res)
			}
			_, err = fmt.Fprintln(out, res.String())
			return err
		})
}

func nonEmptyDash(s string) string {
	if strings.TrimSpace(s) == "" {
		return "-"
	}
	return s
}
