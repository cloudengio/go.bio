// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: graphml
summary: parse, index, filter, query clusters, and compute statistics on GraphML files
commands:
  - name: index
    summary: build a binary GraphML index (.gidx) for fast repeated queries
    arguments:
      - "[file] - GraphML file to index (supports .gz; defaults to stdin)"
  - name: filter
    summary: filter nodes and edges in a GraphML file or .gidx index using a boolean expression
    arguments:
      - "[file] - GraphML file or .gidx index to filter (supports .gz; defaults to stdin)"
  - name: stats
    summary: compute aggregate graph, attribute, cluster, and item multiplicity statistics
    arguments:
      - "[file] - GraphML file or .gidx index (supports .gz; defaults to stdin)"
  - name: clusters
    summary: list clusters or find all clusters containing given items/contigs
    arguments:
      - "<file> - GraphML file or .gidx index (supports .gz)"
  - name: members
    summary: show all member items of one or more clusters (optionally annotated via a FASTA index)
    arguments:
      - "<file> - GraphML file or .gidx index (supports .gz)"
      - "[cluster]... - cluster IDs or names to inspect"
  - name: items
    summary: query item/contig memberships, multi-cluster counts, distributions, or FASTA index matches
    arguments:
      - "<file> - GraphML file or .gidx index (supports .gz)"
      - "[item]... - optional item/contig names to look up"
  - name: neighbors
    summary: inspect incident edges and neighbors for node IDs
    arguments:
      - "<file> - GraphML file or .gidx index (supports .gz)"
      - "[node]... - node IDs to inspect"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	icmd := &indexCommand{in: in, out: out}
	cli.Set("index").MustRunner(icmd.run, &indexFlags{})

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	ccmd := &clustersCommand{in: in, out: out}
	cli.Set("clusters").MustRunner(ccmd.run, &clustersFlags{})

	mcmd := &membersCommand{in: in, out: out}
	cli.Set("members").MustRunner(mcmd.run, &membersFlags{})

	itcmd := &itemsCommand{in: in, out: out}
	cli.Set("items").MustRunner(itcmd.run, &itemsFlags{})

	ncmd := &neighborsCommand{in: in, out: out}
	cli.Set("neighbors").MustRunner(ncmd.run, &neighborsFlags{})

	return cli
}
