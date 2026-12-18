// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: paf
summary: filter, compare, compute ANI, and compute statistics on PAF alignment files
commands:
  - name: filter
    summary: filter records in a PAF file using a boolean expression
    arguments:
      - "[file] - PAF file to read (supports .gz; defaults to stdin)"
  - name: ani
    summary: compute pairwise ANI and coverage from a PAF alignment file
    arguments:
      - "[file] - PAF file to read (supports .gz; defaults to stdin)"
  - name: compare
    summary: compare two large alignment files (PAF or MUMmer .delta) using hash sharding
    arguments:
      - "<file-a> - first alignment file (PAF or .delta; supports .gz or '-')"
      - "<file-b> - second alignment file (PAF or .delta; supports .gz or '-')"
  - name: stats
    summary: compute summary statistics for a PAF file
    arguments:
      - "[file] - PAF file to read (supports .gz; defaults to stdin)"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	acmd := &aniCommand{in: in, out: out}
	cli.Set("ani").MustRunner(acmd.run, &aniFlags{})

	ccmd := &compareCommand{in: in, out: out}
	cli.Set("compare").MustRunner(ccmd.run, &cliutil.AlignCompareFlags{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	return cli
}
