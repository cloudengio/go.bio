// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: fasta
summary: filter and compute statistics on FASTA sequence files
commands:
  - name: filter
    summary: filter records in a FASTA file using a boolean expression
    arguments:
      - "[file] - FASTA file to read (supports gzip; defaults to stdin)"
  - name: stats
    summary: compute summary and contiguity statistics for a FASTA file
    arguments:
      - "[file] - FASTA file to read (supports gzip; defaults to stdin)"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	return cli
}
