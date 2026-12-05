// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: delta
summary: filter, convert, compute ANI, and compute statistics on MUMmer .delta files
commands:
  - name: filter
    summary: filter alignment blocks in a .delta file using a boolean expression
    arguments:
      - "[file] - .delta file to read (supports .gz; defaults to stdin)"
  - name: topaf
    summary: convert alignment blocks in a .delta file to PAF format
    arguments:
      - "[file] - .delta file to read (supports .gz; defaults to stdin)"
  - name: ani
    summary: compute pairwise ANI and coverage from a .delta alignment file
    arguments:
      - "[file] - .delta file to read (supports .gz; defaults to stdin)"
  - name: stats
    summary: compute summary statistics for a .delta file
    arguments:
      - "[file] - .delta file to read (supports .gz; defaults to stdin)"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	tcmd := &toPAFCommand{in: in, out: out}
	cli.Set("topaf").MustRunner(tcmd.run, &toPAFFlags{})

	acmd := &aniCommand{in: in, out: out}
	cli.Set("ani").MustRunner(acmd.run, &aniFlags{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	return cli
}
