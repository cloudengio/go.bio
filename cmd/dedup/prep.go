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
	"path/filepath"

	"cloudeng.io/bio/cmd/internal/cliutil"
)

type prepFlags struct {
	Duplicates  string `subcmd:"duplicates,,seqkit rmdup -s -D output file (required; supports .gz)"`
	DedupFASTA  string `subcmd:"dedup-fasta,,deduplicated FASTA or .fidx file (required; supports .gz)"`
	OutMap      string `subcmd:"out-map,,output TSV map path (contig -> representative; required)"`
	Circular    string `subcmd:"circular,,optional original circularity TSV file (supports .gz; requires --out-circular)"`
	OutCircular string `subcmd:"out-circular,,'optional filtered circularity TSV path for the representatives (requires --circular; must differ from --out-map)'"`
}

type prepCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *prepCommand) run(ctx context.Context, values any, _ []string) error {
	pf := values.(*prepFlags)
	if err := pf.validate(); err != nil {
		return err
	}

	m, err := loadDuplicates(pf.Duplicates)
	if err != nil {
		return err
	}
	repIDs, err := readSequenceIDs(ctx, pf.DedupFASTA)
	if err != nil {
		return err
	}

	nTotal, err := writeRepMapFile(pf.OutMap, repIDs, m)
	if err != nil {
		return err
	}

	wroteCirc := false
	if pf.OutCircular != "" {
		if err := writeDedupCircular(pf.Circular, pf.OutCircular, repIDs, m); err != nil {
			return err
		}
		wroteCirc = true
	}

	if _, err := fmt.Fprintf(c.out, "[dedup] Wrote mapping for %d contigs -> %d representatives to %s\n",
		nTotal, len(repIDs), pf.OutMap); err != nil {
		return err
	}
	if wroteCirc {
		_, err = fmt.Fprintf(c.out, "[dedup] Wrote deduplicated circularity file to %s\n", pf.OutCircular)
	}
	return err
}

// validate checks that the required flags are given, that the circularity
// flags are given together, and that no output would overwrite an input or
// the other output.
func (pf *prepFlags) validate() error {
	if pf.Duplicates == "" || pf.DedupFASTA == "" || pf.OutMap == "" {
		return errors.New("--duplicates, --dedup-fasta, and --out-map are required")
	}
	if (pf.Circular == "") != (pf.OutCircular == "") {
		return errors.New("--circular and --out-circular must be given together")
	}
	if pf.OutCircular != "" && sameOutput(pf.OutMap, pf.OutCircular) {
		return errors.New("--out-map and --out-circular must be different files")
	}
	for _, inPath := range []string{pf.Duplicates, pf.DedupFASTA, pf.Circular} {
		if err := cliutil.CheckDistinct(inPath, pf.OutMap); err != nil {
			return err
		}
		if err := cliutil.CheckDistinct(inPath, pf.OutCircular); err != nil {
			return err
		}
	}
	return nil
}

// sameOutput reports whether the output paths a and b name the same file:
// the same path, or, if both exist, the same file reached by different paths
// (for example through a symbolic link). Outputs are written to temporary
// files that are renamed into place, so writing both would leave only the
// second.
func sameOutput(a, b string) bool {
	if filepath.Clean(a) == filepath.Clean(b) {
		return true
	}
	ai, errA := os.Stat(a)
	bi, errB := os.Stat(b)
	return errA == nil && errB == nil && os.SameFile(ai, bi)
}

func writeRepMapFile(outPath string, repIDs []string, m *repMapping) (int, error) {
	out, commit, err := cliutil.CreateOutput(outPath)
	if err != nil {
		return 0, err
	}
	nTotal, writeErr := writeRepMapRows(out, repIDs, m)
	return nTotal, commit(writeErr)
}

func writeRepMapRows(out io.Writer, repIDs []string, m *repMapping) (int, error) {
	bw := bufio.NewWriterSize(out, 64*1024)
	if _, err := bw.WriteString("contig\trepresentative\tgroup_size\n"); err != nil {
		return 0, err
	}
	nTotal := 0
	for _, rep := range repIDs {
		members := m.membersFor(rep)
		gsize := len(members)
		nTotal += gsize
		for _, mem := range members {
			if _, err := fmt.Fprintf(bw, "%s\t%s\t%d\n", mem, rep, gsize); err != nil {
				return 0, err
			}
		}
	}
	return nTotal, bw.Flush()
}

func writeDedupCircular(circIn, circOut string, repIDs []string, m *repMapping) error {
	circ, err := loadCircular(circIn)
	if err != nil {
		return err
	}
	out, commit, err := cliutil.CreateOutput(circOut)
	if err != nil {
		return err
	}
	bw := bufio.NewWriterSize(out, 64*1024)
	var writeErr error
	for _, rep := range repIDs {
		val := resolveRepCircularity(m.membersFor(rep), circ)
		if _, writeErr = fmt.Fprintf(bw, "%s\t%s\n", rep, val); writeErr != nil {
			break
		}
	}
	if writeErr == nil {
		writeErr = bw.Flush()
	}
	return commit(writeErr)
}

func resolveRepCircularity(members []string, circ map[string]string) string {
	first := ""
	for _, mem := range members {
		v, ok := circ[mem]
		if !ok {
			continue
		}
		if v == "1" {
			return "1"
		}
		if first == "" {
			first = v
		}
	}
	if first != "" {
		return first
	}
	return "0"
}
