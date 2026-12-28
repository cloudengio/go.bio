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

// MultisetHashFlags (exported so that the flags package can register it as an
// embedded struct) are the flags shared by multiset digest and compare that
// control how records are read and hashed.
type MultisetHashFlags struct {
	Threads             int  `subcmd:"threads,0,'number of parallel reader/hasher workers (defaults to min(CPU count, 16))'"`
	ChunkMB             int  `subcmd:"chunk-mb,64,byte-range chunk size in MiB for splitting large files"`
	Buckets             int  `subcmd:"buckets,4096,power-of-two sub-bucket count for Pass 1 localization (taken from a saved digest when comparing against one)"`
	CanonicalAlignments bool `subcmd:"canonical-alignments,false,make hash invariant to alignment block order within each >ref qry record (taken from a saved digest when comparing against one)"`
	NormalizeCRLF       bool `subcmd:"normalize-crlf,false,strip CR before LF before hashing (taken from a saved digest when comparing against one)"`
	PerQuery            bool `subcmd:"per-query,false,track per-query-contig summary in Pass 1; memory grows with the number of query contigs"`
	MaxContigs          int  `subcmd:"max-contigs,0,'cap on query contigs tracked with --per-query; beyond it a deterministic hash-selected subset is kept (0 for unlimited)'"`
	Progress            bool `subcmd:"progress,false,print periodic throughput and progress updates to stderr"`
}

type multisetDigestFlags struct {
	MultisetHashFlags
	Output string `subcmd:"output,,output digest JSON file path (defaults to stdout)"`
}

type multisetCompareFlags struct {
	MultisetHashFlags
	Left           flags.Repeating                  `subcmd:"left,,left .delta file path or glob (repeatable)"`
	Right          flags.Repeating                  `subcmd:"right,,right .delta file path or glob (repeatable)"`
	LeftDigest     string                           `subcmd:"left-digest,,saved .digest.json file for left side (replaces --left)"`
	RightDigest    string                           `subcmd:"right-digest,,saved .digest.json file for right side (replaces --right)"`
	DiffBuckets    int                              `subcmd:"diff-buckets,0,'on mismatch re-read up to K differing buckets for exact record diffs (Pass 2; requires --left and --right files, not digests)'"`
	MaxDiffs       int                              `subcmd:"max-diffs,50,'maximum individual record diffs reported in Pass 2 (0 for unlimited)'"`
	IncludeDigests bool                             `subcmd:"include-digests,false,include both complete digests in --format=json output"`
	Format         flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output         string                           `subcmd:"output,,output report file path (defaults to stdout)"`
}

// multisetErrorExit is the exit code for any error from multiset compare;
// 1 is reserved for "datasets differ".
const multisetErrorExit = 2

// errMultisetDiffer is returned by multiset compare, after the report has
// been written, when the datasets differ.
var errMultisetDiffer = &cliutil.ExitError{Code: 1}

type multisetCommand struct {
	out    io.Writer
	errOut io.Writer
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
	opts, err := df.options(c.errOut)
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

// runCompare returns nil when the datasets match, errMultisetDiffer when they
// differ, and any other error otherwise; the delta command's main maps these
// to exit codes 0, 1 and 2.
func (c *multisetCommand) runCompare(ctx context.Context, values any, _ []string) error {
	cf := values.(*multisetCompareFlags)
	res, err := c.executeCompare(ctx, cf)
	if err != nil {
		return err
	}
	if !cf.IncludeDigests {
		res.LeftDigest, res.RightDigest = nil, nil
	}
	err = writeMultisetOutput(c.out, cf.Output, func(w io.Writer) error {
		if cf.Format.Value == cliutil.OutputJSON {
			return cliutil.WriteJSON(w, res)
		}
		_, err := fmt.Fprintln(w, res.String())
		return err
	})
	if err != nil {
		return err
	}
	if !res.Match {
		return errMultisetDiffer
	}
	return nil
}

func (c *multisetCommand) executeCompare(ctx context.Context, cf *multisetCompareFlags) (*multiset.CompareResult, error) {
	if cf.DiffBuckets < 0 {
		return nil, fmt.Errorf("--diff-buckets must be >= 0, got %d", cf.DiffBuckets)
	}
	if cf.MaxDiffs < 0 {
		return nil, fmt.Errorf("--max-diffs must be >= 0, got %d", cf.MaxDiffs)
	}
	if cf.DiffBuckets > 0 && (cf.LeftDigest != "" || cf.RightDigest != "") {
		return nil, errors.New("--diff-buckets requires --left and --right .delta files; it cannot be used with --left-digest or --right-digest")
	}
	leftSrc, err := resolveCompareSide("left", cf.Left.Values, cf.LeftDigest, cf.Output)
	if err != nil {
		return nil, err
	}
	rightSrc, err := resolveCompareSide("right", cf.Right.Values, cf.RightDigest, cf.Output)
	if err != nil {
		return nil, err
	}
	opts, err := cf.options(c.errOut)
	if err != nil {
		return nil, err
	}
	opts = append(opts,
		multiset.WithDiffBuckets(cf.DiffBuckets),
		multiset.WithMaxDiffs(cf.MaxDiffs),
	)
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

// expandInputArgs expands any glob patterns in raw; other arguments are used
// as given.
func expandInputArgs(raw []string) ([]string, error) {
	var paths []string
	for _, item := range raw {
		if !strings.ContainsAny(item, "*?[") {
			paths = append(paths, item)
			continue
		}
		matches, err := filepath.Glob(item)
		if err != nil {
			return nil, err
		}
		if len(matches) == 0 {
			return nil, fmt.Errorf("pattern %q matched no files", item)
		}
		paths = append(paths, matches...)
	}
	return paths, nil
}

// options validates hf and returns the corresponding multiset options.
func (hf *MultisetHashFlags) options(errOut io.Writer) ([]multiset.Option, error) {
	if hf.Threads < 0 {
		return nil, fmt.Errorf("--threads must be >= 0, got %d", hf.Threads)
	}
	if hf.ChunkMB <= 0 {
		return nil, fmt.Errorf("--chunk-mb must be >= 1, got %d", hf.ChunkMB)
	}
	if hf.MaxContigs < 0 {
		return nil, fmt.Errorf("--max-contigs must be >= 0, got %d", hf.MaxContigs)
	}
	opts := []multiset.Option{
		multiset.WithChunkSize(int64(hf.ChunkMB) << 20),
		multiset.WithBuckets(hf.Buckets),
		multiset.WithCanonicalAlignments(hf.CanonicalAlignments),
		multiset.WithNormalizeCRLF(hf.NormalizeCRLF),
		multiset.WithPerQuery(hf.PerQuery),
		multiset.WithMaxContigs(hf.MaxContigs),
	}
	if hf.Threads > 0 {
		opts = append(opts, multiset.WithThreads(hf.Threads))
	}
	if hf.Progress && errOut != nil {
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
