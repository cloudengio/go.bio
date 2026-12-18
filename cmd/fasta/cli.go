// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: fasta
summary: filter, list, index, lookup, and compute statistics on FASTA sequence files
commands:
  - name: list
    summary: list sequence IDs and selected fields from a FASTA file or .fidx index
    arguments:
      - "[file] - FASTA or .fidx file to read (FASTA supports gzip; defaults to stdin)"
  - name: filter
    summary: filter records in a FASTA file using a boolean expression
    arguments:
      - "[file] - FASTA file to read (supports gzip; defaults to stdin)"
  - name: stats
    summary: compute summary and contiguity statistics for a FASTA file
    arguments:
      - "[file] - FASTA file to read (supports gzip; defaults to stdin)"
  - name: index
    summary: build a sequence and ID index from a FASTA file
    arguments:
      - "[file] - FASTA file to index (supports gzip; defaults to stdin)"
  - name: lookup
    summary: check whether query sequences or IDs exist in a FASTA index
    arguments:
      - "<index> - FASTA index file created by 'fasta index'"
      - "[query-file]... - optional query file(s) (FASTA or one query per line; supports gzip)"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	listCmd := &listCommand{in: in, out: out}
	cli.Set("list").MustRunner(listCmd.run, &listFlags{})

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	icmd := &indexCommand{in: in, out: out}
	cli.Set("index").MustRunner(icmd.run, &indexFlags{})

	lcmd := &lookupCommand{in: in, out: out}
	cli.Set("lookup").MustRunner(lcmd.run, &lookupFlags{})

	return cli
}
