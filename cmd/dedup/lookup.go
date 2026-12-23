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
	"strconv"
	"strings"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/cmdutil/flags"
)

type lookupDirection string

const (
	dirToRep   lookupDirection = "to-rep"
	dirFromRep lookupDirection = "from-rep"
)

var directionValues = map[string]lookupDirection{
	string(dirToRep):   dirToRep,
	string(dirFromRep): dirFromRep,
}

func (lookupDirection) EnumValues() map[string]lookupDirection {
	return directionValues
}

type lookupFlags struct {
	Duplicates   string                      `subcmd:"duplicates,,'seqkit rmdup -s -D output file (instead of --rep-map; supports .gz)'"`
	RepMap       string                      `subcmd:"rep-map,,'flat rep_map.tsv file written by prep-inputs (instead of --duplicates; supports .gz)'"`
	Direction    flags.Enum[lookupDirection] `subcmd:"direction,to-rep,'lookup direction: to-rep (contig -> representative) or from-rep (contig/rep -> all identical copies)'"`
	Contigs      flags.Repeating             `subcmd:"contigs,,one or more contig IDs (repeatable or comma-separated)"`
	File         string                      `subcmd:"file,,file with one contig ID per line (supports .gz)"`
	ContigsTable string                      `subcmd:"contigs-table,,'optional MobMess _contigs.txt whose cluster, cluster_type and systems columns are added to the output, even if it has no rows (supports .gz)'"`
	Output       string                      `subcmd:"output,,output file path (defaults to stdout)"`
}

type lookupCommand struct {
	in  io.Reader
	out io.Writer
}

type contigMeta struct {
	cluster     string
	clusterType string
	systems     string
}

func (c *lookupCommand) run(_ context.Context, values any, args []string) error {
	lf := values.(*lookupFlags)
	m, err := loadMapping(lf.Duplicates, lf.RepMap)
	if err != nil {
		return err
	}
	var info map[string]contigMeta
	if lf.ContigsTable != "" {
		info, err = loadContigsInfo(lf.ContigsTable)
		if err != nil {
			return err
		}
	}
	queries, err := c.collectQueries(lf, args)
	if err != nil {
		return err
	}
	if len(queries) == 0 {
		return errors.New("provide contig IDs via positional args, --contigs, --file, or stdin")
	}

	out := c.out
	commit := func(e error) error { return e }
	if !cliutil.IsStdio(lf.Output) {
		for _, p := range []string{lf.Duplicates, lf.RepMap, lf.File, lf.ContigsTable} {
			if err := cliutil.CheckDistinct(p, lf.Output); err != nil {
				return err
			}
		}
		out, commit, err = cliutil.CreateOutput(lf.Output)
		if err != nil {
			return err
		}
	}
	return commit(writeLookupResults(out, queries, m, info, lf.Direction.Value))
}

func (c *lookupCommand) collectQueries(lf *lookupFlags, args []string) ([]string, error) {
	var queries []string
	for _, raw := range lf.Contigs.Values {
		for tok := range strings.SplitSeq(raw, ",") {
			if s := strings.TrimSpace(tok); s != "" {
				queries = append(queries, s)
			}
		}
	}
	for _, arg := range args {
		for tok := range strings.SplitSeq(arg, ",") {
			if s := strings.TrimSpace(tok); s != "" {
				queries = append(queries, s)
			}
		}
	}
	if lf.File != "" {
		fileQueries, err := readIDLines(nil, lf.File)
		if err != nil {
			return nil, err
		}
		queries = append(queries, fileQueries...)
	}
	if len(queries) == 0 && c.in != nil && !isTerminal(c.in) {
		stdinQueries, err := readIDLines(c.in, "")
		if err != nil {
			return nil, err
		}
		queries = append(queries, stdinQueries...)
	}
	return queries, nil
}

// isTerminal reports whether r is a terminal, from which lookup does not
// read contig IDs: run interactively without any, it reports the missing
// IDs rather than waiting for input.
func isTerminal(r io.Reader) bool {
	f, ok := r.(*os.File)
	if !ok {
		return false
	}
	fi, err := f.Stat()
	return err == nil && fi.Mode()&os.ModeCharDevice != 0
}

func readIDLines(defaultIn io.Reader, path string) ([]string, error) {
	r, closeIn, err := cliutil.OpenInput(defaultIn, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()

	var ids []string
	if err := eachLine(r, func(_ int, line string) error {
		if s := strings.TrimSpace(line); s != "" {
			ids = append(ids, s)
		}
		return nil
	}); err != nil {
		return nil, err
	}
	return ids, nil
}

func loadContigsInfo(path string) (map[string]contigMeta, error) {
	r, closeIn, err := cliutil.OpenInput(nil, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()

	info := make(map[string]contigMeta)
	if err := eachLine(r, func(lineNum int, line string) error {
		if lineNum > 1 && line != "" {
			cols := splitPadTab(line, 6)
			info[cols[0]] = contigMeta{
				cluster:     cols[1],
				clusterType: cols[2],
				systems:     cols[5],
			}
		}
		return nil
	}); err != nil {
		return nil, err
	}
	return info, nil
}

func writeLookupResults(out io.Writer, queries []string, m *repMapping, info map[string]contigMeta, dir lookupDirection) error {
	bw := bufio.NewWriterSize(out, 64*1024)
	hasMeta := info != nil
	var hdr string
	if dir == dirToRep {
		hdr = "query_contig\trepresentative_contig\tgroup_size"
	} else {
		hdr = "query_contig\trepresentative_contig\tidentical_contig\tgroup_size"
	}
	if hasMeta {
		hdr += "\tcluster\tcluster_type\tsystems"
	}
	if _, err := bw.WriteString(hdr + "\n"); err != nil {
		return err
	}
	for _, q := range queries {
		if err := writeLookupQuery(bw, q, m, info, dir); err != nil {
			return err
		}
	}
	return bw.Flush()
}

func writeLookupQuery(bw *bufio.Writer, q string, m *repMapping, info map[string]contigMeta, dir lookupDirection) error {
	rep := m.repFor(q)
	members := m.membersFor(rep)
	gsize := strconv.Itoa(len(members))
	if dir == dirToRep {
		row := q + "\t" + rep + "\t" + gsize + formatMetaSuffix(info, rep, q)
		_, err := fmt.Fprintln(bw, row)
		return err
	}
	for _, mem := range members {
		row := q + "\t" + rep + "\t" + mem + "\t" + gsize + formatMetaSuffix(info, mem, rep)
		if _, err := fmt.Fprintln(bw, row); err != nil {
			return err
		}
	}
	return nil
}

func formatMetaSuffix(info map[string]contigMeta, primary, fallback string) string {
	if info == nil {
		return ""
	}
	meta, ok := info[primary]
	if !ok {
		meta = info[fallback]
	}
	return "\t" + meta.cluster + "\t" + meta.clusterType + "\t" + meta.systems
}
