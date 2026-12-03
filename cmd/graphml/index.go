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
	"os"

	"cloudeng.io/bio/cmd/internal/cliutil"
	fastaindex "cloudeng.io/bio/formats/fasta/index"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
)

type outputFormat string

const (
	formatText outputFormat = "text"
	formatTSV  outputFormat = "tsv"
	formatJSON outputFormat = "json"
)

var outputFormatValues = map[string]outputFormat{
	string(formatText): formatText,
	string(formatTSV):  formatTSV,
	string(formatJSON): formatJSON,
}

func (outputFormat) EnumValues() map[string]outputFormat {
	return outputFormatValues
}

// ClusterFlags configures how clusters and member items are indexed or queried.
type ClusterFlags struct {
	ClusterAttr   string `subcmd:"cluster-attr,,'node attribute identifying clusters (auto-detects \"cluster\")'"`
	ClusterSep    string `subcmd:"cluster-sep,,'delimiter splitting multi-valued cluster attributes'"`
	MemberAttr    string `subcmd:"member-attr,,'delimited node attribute listing cluster members (auto-detects \"contigs\")'"`
	MemberSep     string `subcmd:"member-sep,|,'delimiter splitting --member-attr'"`
	NameAttr      string `subcmd:"name-attr,,'node attribute used as item name when --member-attr is absent (defaults to \"name\" or node ID)'"`
	NoAutoCluster bool   `subcmd:"no-auto-cluster,false,'disable automatic detection of cluster/contigs attributes'"`
}

func (cf ClusterFlags) indexOptions(noAttrs bool) []graphmlidx.Option {
	return []graphmlidx.Option{
		graphmlidx.WithClusterAttr(cf.ClusterAttr),
		graphmlidx.WithClusterSeparator(cf.ClusterSep),
		graphmlidx.WithMemberAttr(cf.MemberAttr),
		graphmlidx.WithMemberSeparator(cf.MemberSep),
		graphmlidx.WithNameAttr(cf.NameAttr),
		graphmlidx.WithAutoDetectCluster(!cf.NoAutoCluster),
		graphmlidx.WithIncludeAttrs(!noAttrs),
	}
}

func isBinaryIndexFile(path string) (bool, error) {
	if path == "" || path == "-" {
		return false, nil
	}
	f, err := os.Open(path) // #nosec G304 -- CLI input path
	if err != nil {
		return false, err
	}
	defer func() { _ = f.Close() }()
	var magic [4]byte
	n, err := io.ReadFull(f, magic[:])
	if err != nil && !errors.Is(err, io.EOF) && !errors.Is(err, io.ErrUnexpectedEOF) {
		return false, err
	}
	return n == 4 && string(magic[:]) == "GIDX", nil
}

func openGraphIndex(ctx context.Context, defaultIn io.Reader, path string, cf ClusterFlags, noAttrs bool) (*graphmlidx.T, error) {
	isIdx, err := isBinaryIndexFile(path)
	if err != nil {
		return nil, err
	}
	if isIdx {
		return graphmlidx.Open(path)
	}
	if path == "-" {
		path = ""
	}
	in, closeIn, err := cliutil.OpenInput(defaultIn, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()
	return graphmlidx.Build(ctx, in, cf.indexOptions(noAttrs)...)
}

func openOptionalFASTAIndex(path string) (*fastaindex.T, error) {
	if path == "" {
		return nil, nil
	}
	return fastaindex.Open(path)
}

func openCommandOutput(defaultOut io.Writer, outPath string) (io.Writer, func(error) error, error) {
	if cliutil.IsStdio(outPath) {
		bw := bufio.NewWriterSize(defaultOut, 64*1024)
		return bw, func(fnErr error) error {
			if fnErr != nil {
				return fnErr
			}
			return bw.Flush()
		}, nil
	}
	f, commit, err := cliutil.CreateOutput(outPath)
	if err != nil {
		return nil, nil, err
	}
	bw := bufio.NewWriterSize(f, 64*1024)
	return bw, func(fnErr error) error {
		if fnErr == nil {
			fnErr = bw.Flush()
		}
		return commit(fnErr)
	}, nil
}

type indexFlags struct {
	ClusterFlags
	NoAttrs bool   `subcmd:"no-attrs,false,omit general node/edge attributes from the index (keeps topology and clusters only)"`
	Output  string `subcmd:"output,,output index file path (defaults to <file>.gidx)"`
}

type indexCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *indexCommand) run(ctx context.Context, values any, args []string) error {
	iv := values.(*indexFlags)
	inPath := cliutil.InputPath(args)
	outPath := iv.Output
	if outPath == "" {
		if inPath == "" {
			return errors.New("--output is required when indexing stdin")
		}
		outPath = inPath + ".gidx"
	}

	var idx *graphmlidx.T
	if err := cliutil.WithIO(c.in, c.out, args, outPath, func(in io.Reader, out io.Writer) error {
		var err error
		idx, err = graphmlidx.Build(ctx, in, iv.indexOptions(iv.NoAttrs)...)
		if err != nil {
			return err
		}
		_, err = idx.WriteTo(out)
		return err
	}); err != nil {
		return err
	}
	if !cliutil.IsStdio(outPath) {
		_, err := fmt.Fprintf(c.out, "indexed %d nodes, %d edges, %d clusters, %d items -> %s\n",
			idx.NumNodes(), idx.NumEdges(), idx.NumClusters(), idx.NumItems(), outPath)
		return err
	}
	return nil
}
