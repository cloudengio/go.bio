// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"fmt"
	"io"
	"path/filepath"
	"strings"
	"sync"
	"time"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/delta/multiset"
	"cloudeng.io/cmdutil/flags"
)

type multisetDigestFlags struct {
	Threads             int    `subcmd:"threads,0,'number of parallel reader/hasher workers (defaults to min(CPU count, 16))'"`
	ChunkMB             int    `subcmd:"chunk-mb,64,byte-range chunk size in MiB for splitting large files"`
	Buckets             int    `subcmd:"buckets,4096,power-of-two sub-bucket count for Pass 1 localization"`
	CanonicalAlignments bool   `subcmd:"canonical-alignments,false,make hash invariant to alignment block order within each >ref qry record"`
	NormalizeCRLF       bool   `subcmd:"normalize-crlf,false,strip CR before LF before hashing"`
	PerQuery            bool   `subcmd:"per-query,false,track per-query-contig summary in Pass 1"`
	MaxContigs          int    `subcmd:"max-contigs,0,'maximum query contigs tracked per worker with --per-query (0 for unlimited)'"`
	Progress            bool   `subcmd:"progress,false,print periodic throughput and progress updates to stderr"`
	Output              string `subcmd:"output,,output digest JSON file path (defaults to stdout)"`
}

type multisetCompareFlags struct {
	Left                flags.Repeating                  `subcmd:"left,,left .delta file path or glob (repeatable)"`
	Right               flags.Repeating                  `subcmd:"right,,right .delta file path or glob (repeatable)"`
	LeftDigest          string                           `subcmd:"left-digest,,saved .digest.json file for left side (replaces --left)"`
	RightDigest         string                           `subcmd:"right-digest,,saved .digest.json file for right side (replaces --right)"`
	Threads             int                              `subcmd:"threads,0,'number of parallel reader/hasher workers (defaults to min(CPU count, 16))'"`
	ChunkMB             int                              `subcmd:"chunk-mb,64,byte-range chunk size in MiB for splitting large files"`
	Buckets             int                              `subcmd:"buckets,4096,power-of-two sub-bucket count for Pass 1 localization"`
	CanonicalAlignments bool                             `subcmd:"canonical-alignments,false,make hash invariant to alignment block order within each >ref qry record"`
	NormalizeCRLF       bool                             `subcmd:"normalize-crlf,false,strip CR before LF before hashing"`
	PerQuery            bool                             `subcmd:"per-query,false,track per-query-contig summary in Pass 1"`
	MaxContigs          int                              `subcmd:"max-contigs,0,'maximum query contigs tracked per worker with --per-query (0 for unlimited)'"`
	DiffBuckets         int                              `subcmd:"diff-buckets,0,on mismatch run Pass 2 on up to K differing buckets for exact record diffs"`
	MaxDiffs            int                              `subcmd:"max-diffs,50,maximum individual record diffs reported in Pass 2"`
	Progress            bool                             `subcmd:"progress,false,print periodic throughput and progress updates to stderr"`
	Format              flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output              string                           `subcmd:"output,,output report file path (defaults to stdout)"`
}

type multisetCommand struct {
	out    io.Writer
	errOut io.Writer
	exit   func(int)
}

func (c *multisetCommand) runDigest(ctx context.Context, values any, args []string) error {
	df := values.(*multisetDigestFlags)
	paths, err := expandInputArgs(args)
	if err != nil {
		return err
	}
	if len(paths) == 0 {
		return errors.New("at least one .delta input file is required")
	}
	for _, p := range paths {
		if err := cliutil.CheckDistinct(p, df.Output); err != nil {
			return err
		}
	}
	opts, err := buildMultisetOptions(
		df.Threads, df.ChunkMB, df.Buckets,
		df.CanonicalAlignments, df.NormalizeCRLF,
		df.PerQuery, df.MaxContigs, 0, 0, df.Progress, c.errOut,
	)
	if err != nil {
		return err
	}

	d, err := multiset.ComputeDigest(ctx, paths, opts...)
	if err != nil {
		return err
	}
	return writeMultisetOutput(c.out, df.Output, func(w io.Writer) error {
		return multiset.WriteDigest(w, d)
	})
}

func (c *multisetCommand) runCompare(ctx context.Context, values any, _ []string) error {
	cf := values.(*multisetCompareFlags)
	res, err := c.executeCompare(ctx, cf)
	if err != nil {
		if c.exit != nil {
			_, _ = fmt.Fprintln(c.errOut, cliutil.ErrorMessage("delta", err))
			c.exit(2)
			return nil
		}
		return err
	}
	writeErr := writeMultisetOutput(c.out, cf.Output, func(w io.Writer) error {
		if cf.Format.Value == cliutil.OutputJSON {
			return cliutil.WriteJSON(w, res)
		}
		_, err := fmt.Fprintln(w, res.String())
		return err
	})
	if writeErr != nil {
		if c.exit != nil {
			_, _ = fmt.Fprintln(c.errOut, cliutil.ErrorMessage("delta", writeErr))
			c.exit(2)
			return nil
		}
		return writeErr
	}
	if !res.Match && c.exit != nil {
		c.exit(1)
	}
	return nil
}

func (c *multisetCommand) executeCompare(ctx context.Context, cf *multisetCompareFlags) (*multiset.CompareResult, error) {
	leftSrc, err := resolveCompareSide("left", cf.Left.Values, cf.LeftDigest, cf.Output)
	if err != nil {
		return nil, err
	}
	rightSrc, err := resolveCompareSide("right", cf.Right.Values, cf.RightDigest, cf.Output)
	if err != nil {
		return nil, err
	}
	opts, err := buildMultisetOptions(
		cf.Threads, cf.ChunkMB, cf.Buckets,
		cf.CanonicalAlignments, cf.NormalizeCRLF,
		cf.PerQuery, cf.MaxContigs, cf.DiffBuckets, cf.MaxDiffs, cf.Progress, c.errOut,
	)
	if err != nil {
		return nil, err
	}
	return multiset.Compare(ctx, leftSrc, rightSrc, opts...)
}

func resolveCompareSide(side string, rawPaths []string, digestPath, outPath string) (multiset.Source, error) {
	if digestPath != "" && len(rawPaths) > 0 {
		return multiset.Source{}, fmt.Errorf("cannot specify both --%s and --%s-digest", side, side)
	}
	if digestPath != "" {
		if err := cliutil.CheckDistinct(digestPath, outPath); err != nil {
			return multiset.Source{}, err
		}
		d, err := multiset.OpenDigest(digestPath)
		if err != nil {
			return multiset.Source{}, err
		}
		return multiset.DigestSource(d), nil
	}
	paths, err := expandInputArgs(rawPaths)
	if err != nil {
		return multiset.Source{}, err
	}
	if len(paths) == 0 {
		return multiset.Source{}, fmt.Errorf("must specify either --%s or --%s-digest", side, side)
	}
	for _, p := range paths {
		if err := cliutil.CheckDistinct(p, outPath); err != nil {
			return multiset.Source{}, err
		}
	}
	return multiset.FileSource(paths...), nil
}

func expandInputArgs(raw []string) ([]string, error) {
	var paths []string
	for _, item := range raw {
		for tok := range strings.SplitSeq(item, ",") {
			tok = strings.TrimSpace(tok)
			if tok == "" {
				continue
			}
			if strings.ContainsAny(tok, "*?[") {
				matches, err := filepath.Glob(tok)
				if err != nil {
					return nil, err
				}
				if len(matches) == 0 {
					return nil, fmt.Errorf("pattern %q matched no files", tok)
				}
				paths = append(paths, matches...)
				continue
			}
			paths = append(paths, tok)
		}
	}
	return paths, nil
}

func buildMultisetOptions(
	threads, chunkMB, buckets int,
	canonical, normalizeCRLF, perQuery bool,
	maxContigs, diffBuckets, maxDiffs int,
	progress bool,
	errOut io.Writer,
) ([]multiset.Option, error) {
	if threads < 0 {
		return nil, fmt.Errorf("--threads must be >= 0, got %d", threads)
	}
	if chunkMB <= 0 {
		return nil, fmt.Errorf("--chunk-mb must be >= 1, got %d", chunkMB)
	}
	if maxContigs < 0 {
		return nil, fmt.Errorf("--max-contigs must be >= 0, got %d", maxContigs)
	}
	if diffBuckets < 0 {
		return nil, fmt.Errorf("--diff-buckets must be >= 0, got %d", diffBuckets)
	}
	if maxDiffs < 0 {
		return nil, fmt.Errorf("--max-diffs must be >= 0, got %d", maxDiffs)
	}
	opts := []multiset.Option{
		multiset.WithChunkSize(int64(chunkMB) << 20),
		multiset.WithBuckets(buckets),
		multiset.WithCanonicalAlignments(canonical),
		multiset.WithNormalizeCRLF(normalizeCRLF),
		multiset.WithPerQuery(perQuery),
		multiset.WithMaxContigs(maxContigs),
		multiset.WithDiffBuckets(diffBuckets),
		multiset.WithMaxDiffs(maxDiffs),
	}
	if threads > 0 {
		opts = append(opts, multiset.WithThreads(threads))
	}
	if progress && errOut != nil {
		opts = append(opts, multiset.WithProgress(newProgressPrinter(errOut)))
	}
	return opts, nil
}

func newProgressPrinter(w io.Writer) func(multiset.Progress) {
	var mu sync.Mutex
	start := time.Now()
	last := start
	lastSide := ""
	return func(p multiset.Progress) {
		mu.Lock()
		defer mu.Unlock()
		now := time.Now()
		if p.Side != lastSide {
			lastSide = p.Side
			start = now
			last = now
		}
		if now.Sub(last) < 10*time.Second && p.BytesRead < p.TotalBytes {
			return
		}
		last = now
		elapsed := max(now.Sub(start).Seconds(), 1e-6)
		gbps := float64(p.BytesRead) / (1 << 30) / elapsed
		pct := 0.0
		if p.TotalBytes > 0 {
			pct = 100.0 * float64(p.BytesRead) / float64(p.TotalBytes)
		}
		_, _ = fmt.Fprintf(w, "[multiset:%s] %.1f%% (%.2f / %.2f GiB, %.2f GiB/s)\n",
			p.Side, pct, float64(p.BytesRead)/(1<<30), float64(p.TotalBytes)/(1<<30), gbps)
	}
}

func writeMultisetOutput(defaultOut io.Writer, outPath string, fn func(io.Writer) error) error {
	if cliutil.IsStdio(outPath) {
		return fn(defaultOut)
	}
	out, commit, err := cliutil.CreateOutput(outPath)
	if err != nil {
		return err
	}
	return commit(fn(out))
}
