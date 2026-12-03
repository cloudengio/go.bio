// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"errors"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	fastaindex "cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/graphml"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
	"cloudeng.io/cmdutil/flags"
)

type statsFlags struct {
	ClusterFlags
	Expr       string                           `subcmd:"expr,,optional boolean filter expression applied before computing statistics"`
	FASTAIndex string                           `subcmd:"fasta-index,,optional FASTA index (.fidx) to cross-reference item names and sequence bases"`
	Format     flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output     string                           `subcmd:"output,,output file path (defaults to stdout)"`
}

type statsCommand struct {
	in  io.Reader
	out io.Writer
}

type statsClusterJSON struct {
	*graphml.ClusterStats
	MeanClusterSize     float64 `json:"mean_cluster_size"`
	MeanClustersPerItem float64 `json:"mean_clusters_per_item"`
}

type statsJSON struct {
	graphml.Stats
	MeanDegree float64           `json:"mean_degree"`
	Clusters   *statsClusterJSON `json:"clusters,omitempty"`
}

func (c *statsCommand) run(ctx context.Context, values any, args []string) error {
	sf := values.(*statsFlags)
	inPath := cliutil.InputPath(args)
	if err := cliutil.CheckDistinct(inPath, sf.Output); err != nil {
		return err
	}
	fidx, err := openOptionalFASTAIndex(sf.FASTAIndex)
	if err != nil {
		return err
	}
	isIdx, err := isBinaryIndexFile(inPath)
	if err != nil {
		return err
	}

	var st graphml.Stats
	if isIdx {
		if sf.Expr != "" {
			return errors.New("--expr is not supported with prebuilt .gidx stats; pipe 'graphml filter' output instead")
		}
		idx, err := graphmlidx.Open(inPath)
		if err != nil {
			return err
		}
		st = idx.StatsWithFASTA(fidx)
	} else {
		st, err = c.computeStreamStats(ctx, args, sf, fidx)
		if err != nil {
			return err
		}
	}

	out, commit, err := openCommandOutput(c.out, sf.Output)
	if err != nil {
		return err
	}
	return commit(writeStats(out, st, sf.Format.Value))
}

func (c *statsCommand) computeStreamStats(ctx context.Context, args []string, sf *statsFlags, fidx *fastaindex.T) (graphml.Stats, error) {
	inPath := cliutil.InputPath(args)
	in, closeIn, err := cliutil.OpenInput(c.in, inPath)
	if err != nil {
		return graphml.Stats{}, err
	}
	defer func() { _ = closeIn() }()

	opts := []graphml.StatsOption{
		graphml.WithClusterAttr(sf.ClusterAttr),
		graphml.WithClusterSeparator(sf.ClusterSep),
		graphml.WithMemberAttr(sf.MemberAttr),
		graphml.WithMemberSeparator(sf.MemberSep),
		graphml.WithNameAttr(sf.NameAttr),
		graphml.WithAutoDetectCluster(!sf.NoAutoCluster),
		graphml.WithFASTAIndex(fidx),
	}
	if sf.Expr != "" {
		opts = append(opts, graphml.WithFilterExpr(sf.Expr))
	}
	return graphml.ComputeStats(ctx, in, opts...)
}

func writeStats(out io.Writer, st graphml.Stats, format cliutil.OutputFormat) error {
	if format == cliutil.OutputJSON {
		payload := statsJSON{
			Stats:      st,
			MeanDegree: st.MeanDegree(),
		}
		if st.Clusters != nil {
			payload.Clusters = &statsClusterJSON{
				ClusterStats:        st.Clusters,
				MeanClusterSize:     st.Clusters.MeanClusterSize(),
				MeanClustersPerItem: st.Clusters.MeanClustersPerItem(),
			}
		}
		return cliutil.WriteJSON(out, payload)
	}
	_, err := fmt.Fprintln(out, st.String())
	return err
}
