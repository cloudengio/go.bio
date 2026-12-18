// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: ani
summary: filter, compare, and compute statistics on ANI alignment files
commands:
  - name: filter
    summary: filter records in an ANI file using a boolean expression
    arguments:
      - "[file] - ANI file to read (supports .gz; defaults to stdin)"
  - name: compare
    summary: compare two ANI tables and summarize pair overlap and metric agreement
    arguments:
      - "<file-a> - first ANI file (supports .gz or '-')"
      - "<file-b> - second ANI file (supports .gz or '-')"
  - name: stats
    summary: compute summary statistics for an ANI file
    arguments:
      - "[file] - ANI file to read (supports .gz; defaults to stdin)"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	ccmd := &compareCommand{in: in, out: out}
	cli.Set("compare").MustRunner(ccmd.run, &compareFlags{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	return cli
}
