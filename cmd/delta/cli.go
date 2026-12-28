// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"
	"os"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: delta
summary: filter, convert, compare, compute ANI, and compute statistics on MUMmer .delta files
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
  - name: compare
    summary: compare two large alignment files (MUMmer .delta or PAF) using hash sharding
    arguments:
      - "<file-a> - first alignment file (.delta or PAF; supports .gz or '-')"
      - "<file-b> - second alignment file (.delta or PAF; supports .gz or '-')"
  - name: multiset
    summary: fast O(1)-memory parallel multiset-hash comparison and digests for .delta files
    commands:
      - name: digest
        summary: compute and save a reusable multiset digest (.digest.json) for .delta file(s)
        arguments:
          - "<file>... - .delta file(s) or globs to digest"
      - name: compare
        summary: compare two .delta datasets or saved digests (exit 0=match, 1=differ, 2=error)
  - name: stats
    summary: compute summary statistics for a .delta file
    arguments:
      - "[file] - .delta file to read (supports .gz; defaults to stdin)"
  - name: operands
    summary: list available filter operands
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	return createCLIWithExit(in, out, errOut, os.Exit)
}

func createCLIWithExit(in io.Reader, out, errOut io.Writer, exitFn func(int)) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	fcmd := &filterCommand{in: in, out: out}
	cli.Set("filter").MustRunner(fcmd.run, &filterFlags{})
	cli.Set("operands").MustRunner(fcmd.listOperands, &struct{}{})

	tcmd := &toPAFCommand{in: in, out: out}
	cli.Set("topaf").MustRunner(tcmd.run, &toPAFFlags{})

	acmd := &aniCommand{in: in, out: out}
	cli.Set("ani").MustRunner(acmd.run, &aniFlags{})

	ccmd := &compareCommand{in: in, out: out}
	cli.Set("compare").MustRunner(ccmd.run, &cliutil.AlignCompareFlags{})

	mcmd := &multisetCommand{out: out, errOut: errOut, exit: exitFn}
	cli.Set("multiset", "digest").MustRunner(mcmd.runDigest, &multisetDigestFlags{})
	cli.Set("multiset", "compare").MustRunner(mcmd.runCompare, &multisetCompareFlags{})

	scmd := &statsCommand{in: in, out: out}
	cli.Set("stats").MustRunner(scmd.run, &statsFlags{})

	return cli
}
