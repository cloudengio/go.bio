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
)

type expandFlags struct {
	Duplicates string `subcmd:"duplicates,,'seqkit rmdup -s -D output file (instead of --rep-map; supports .gz)'"`
	RepMap     string `subcmd:"rep-map,,'flat rep_map.tsv file written by prep-inputs (instead of --duplicates; supports .gz)'"`
	RepPrefix  string `subcmd:"rep-prefix,,input MobMess prefix from dedup run (required)"`
	OutPrefix  string `subcmd:"out-prefix,,output MobMess prefix for expanded run (required)"`
	Circular   string `subcmd:"circular,,optional original circularity TSV to preserve per-contig circularity (supports .gz)"`
}

type expandCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *expandCommand) run(_ context.Context, values any, _ []string) error {
	ef := values.(*expandFlags)
	if ef.RepPrefix == "" || ef.OutPrefix == "" {
		return errors.New("--rep-prefix and --out-prefix are required")
	}
	m, err := loadMapping(ef.Duplicates, ef.RepMap)
	if err != nil {
		return err
	}
	var circ map[string]string
	if ef.Circular != "" {
		circ, err = loadCircular(ef.Circular)
		if err != nil {
			return err
		}
	}

	repContigsPath := ef.RepPrefix + "_contigs.txt"
	repSystemsPath := ef.RepPrefix + "_systems.txt"
	outContigsPath := ef.OutPrefix + "_contigs.txt"
	outClustersPath := ef.OutPrefix + "_clusters.txt"
	outSystemsPath := ef.OutPrefix + "_systems.txt"

	for _, pair := range [][2]string{
		{repContigsPath, outContigsPath},
		{repContigsPath, outClustersPath},
		{repSystemsPath, outSystemsPath},
	} {
		if err := cliutil.CheckDistinct(pair[0], pair[1]); err != nil {
			return err
		}
	}

	repCount, expCount, err := expandContigs(repContigsPath, outContigsPath, outClustersPath, m, circ)
	if err != nil {
		return err
	}
	if _, err := fmt.Fprintf(c.out, "[dedup] Expanded %d representative rows -> %d contig rows:\n  - %s\n  - %s\n",
		repCount, expCount, outContigsPath, outClustersPath); err != nil {
		return err
	}

	if _, statErr := os.Stat(repSystemsPath); statErr == nil {
		sysRows, err := expandSystems(repSystemsPath, outSystemsPath, m)
		if err != nil {
			return err
		}
		_, err = fmt.Fprintf(c.out, "  - %s (%d plasmid systems updated)\n", outSystemsPath, sysRows)
		return err
	} else if !errors.Is(statErr, os.ErrNotExist) {
		return statErr
	}
	return nil
}

func expandContigs(inPath, outContigsPath, outClustersPath string, m *repMapping, circ map[string]string) (repCount, expCount int, err error) {
	inR, closeIn, err := cliutil.OpenInput(nil, inPath)
	if err != nil {
		return 0, 0, fmt.Errorf("missing or unreadable representative contigs file %q: %w", inPath, err)
	}
	defer func() { err = errors.Join(err, closeIn()) }()

	outC, commitC, err := cliutil.CreateOutput(outContigsPath)
	if err != nil {
		return 0, 0, err
	}
	outCl, commitCl, err := cliutil.CreateOutput(outClustersPath)
	if err != nil {
		_ = commitC(err)
		return 0, 0, err
	}

	repCount, expCount, runErr := streamExpandContigs(inR, outC, outCl, m, circ)
	return repCount, expCount, errors.Join(commitC(runErr), commitCl(runErr))
}

func streamExpandContigs(inR io.Reader, outC, outCl io.Writer, m *repMapping, circ map[string]string) (repCount, expCount int, err error) {
	bwC := bufio.NewWriterSize(outC, 64*1024)
	bwCl := bufio.NewWriterSize(outCl, 64*1024)

	err = eachLine(inR, func(lineNum int, line string) error {
		if lineNum == 1 {
			return writeBoth(bwC, bwCl, line+"\n")
		}
		if line == "" {
			return nil
		}
		cols := splitPadTab(line, 6)
		repContig, cluster, clusterType, repCirc, repCentral, systems := cols[0], cols[1], cols[2], cols[3], cols[4], cols[5]
		repCount++
		for _, mem := range m.membersFor(repContig) {
			mCirc := repCirc
			if v, ok := circ[mem]; ok {
				mCirc = v
			}
			row := mem + "\t" + cluster + "\t" + clusterType + "\t" + mCirc + "\t" + repCentral + "\t" + systems + "\n"
			if err := writeBoth(bwC, bwCl, row); err != nil {
				return err
			}
			expCount++
		}
		return nil
	})
	if err != nil {
		return 0, 0, err
	}
	return repCount, expCount, errors.Join(bwC.Flush(), bwCl.Flush())
}

func writeBoth(a, b *bufio.Writer, s string) error {
	if _, err := a.WriteString(s); err != nil {
		return err
	}
	_, err := b.WriteString(s)
	return err
}

func expandSystems(inPath, outPath string, m *repMapping) (rows int, err error) {
	inR, closeIn, err := cliutil.OpenInput(nil, inPath)
	if err != nil {
		return 0, err
	}
	defer func() { err = errors.Join(err, closeIn()) }()

	out, commit, err := cliutil.CreateOutput(outPath)
	if err != nil {
		return 0, err
	}

	bw := bufio.NewWriterSize(out, 64*1024)
	sysRows, runErr := streamExpandSystems(inR, bw, m)
	if runErr == nil {
		runErr = bw.Flush()
	}
	return sysRows, commit(runErr)
}

func streamExpandSystems(inR io.Reader, bw *bufio.Writer, m *repMapping) (int, error) {
	sysRows := 0
	err := eachLine(inR, func(lineNum int, line string) error {
		if lineNum == 1 {
			_, err := bw.WriteString(line + "\n")
			return err
		}
		if line == "" {
			return nil
		}
		cols := splitPadTab(line, 8)
		nBB, expBB := expandPipePlasmids(cols[3], m)
		nComp, expComp := expandPipePlasmids(cols[7], m)
		row := strings.Join([]string{
			cols[0],
			cols[1],
			strconv.Itoa(nBB),
			expBB,
			cols[4],
			cols[5],
			strconv.Itoa(nComp),
			expComp,
		}, "\t") + "\n"
		if _, err := bw.WriteString(row); err != nil {
			return err
		}
		sysRows++
		return nil
	})
	return sysRows, err
}

func splitPadTab(line string, n int) []string {
	parts := strings.Split(line, "\t")
	for len(parts) < n {
		parts = append(parts, "")
	}
	return parts
}
