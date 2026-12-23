// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"io"

	"cloudeng.io/cmdutil/subcmd"
)

const cmdSpecYAML = `name: dedup
summary: map between identical contig clusters and their representatives
commands:
  - name: prep-inputs
    summary: build a flat contig-to-representative map, and filter circularity metadata, for a FASTA file with duplicate sequences removed
  - name: mobmess
    summary: 'MobMess commands that use the map written by prep-inputs: expand MobMess outputs from representatives to all contigs, and look up contigs and their representatives'
    commands:
      - name: expand
        summary: expand MobMess representative outputs (_contigs.txt, _clusters.txt, _systems.txt) to all original contigs
      - name: lookup
        summary: map contig IDs to or from their representatives
        arguments:
          - "[contig]... - optional contig IDs to look up (can also use --contigs, --file, or stdin)"
`

func createCLI(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML {
	cli := subcmd.MustFromYAML(cmdSpecYAML)
	cli.SetOutput(errOut)

	prep := &prepCommand{in: in, out: out}
	cli.Set("prep-inputs").MustRunner(prep.run, &prepFlags{})

	exp := &expandCommand{in: in, out: out}
	cli.Set("mobmess", "expand").MustRunner(exp.run, &expandFlags{})

	look := &lookupCommand{in: in, out: out}
	cli.Set("mobmess", "lookup").MustRunner(look.run, &lookupFlags{})

	return cli
}
