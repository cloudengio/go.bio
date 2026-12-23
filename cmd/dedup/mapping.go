// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"cmp"
	"context"
	"errors"
	"io"
	"slices"
	"strings"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/fasta/index"
)

func eachLine(r io.Reader, fn func(lineNum int, line string) error) error {
	br := bufio.NewReaderSize(r, 256*1024)
	lineNum := 0
	for {
		line, err := br.ReadString('\n')
		if err != nil && !errors.Is(err, io.EOF) {
			return err
		}
		if len(line) > 0 || !errors.Is(err, io.EOF) {
			lineNum++
			trimmed := strings.TrimRight(line, "\r\n")
			if cbErr := fn(lineNum, trimmed); cbErr != nil {
				return cbErr
			}
		}
		if errors.Is(err, io.EOF) {
			return nil
		}
	}
}

type repMapping struct {
	repToMembers map[string][]string
	contigToRep  map[string]string
}

func (m *repMapping) membersFor(rep string) []string {
	if members, ok := m.repToMembers[rep]; ok && len(members) > 0 {
		return members
	}
	return []string{rep}
}

func (m *repMapping) repFor(contig string) string {
	if rep, ok := m.contigToRep[contig]; ok {
		return rep
	}
	return contig
}

func loadMapping(duplicates, repMap string) (*repMapping, error) {
	if duplicates != "" && repMap != "" {
		return nil, errors.New("specify only one of --duplicates or --rep-map")
	}
	if duplicates != "" {
		return loadDuplicates(duplicates)
	}
	if repMap != "" {
		return loadRepMap(repMap)
	}
	return nil, errors.New("must specify either --duplicates or --rep-map")
}

// loadDuplicates parses `seqkit rmdup -s -D` output:
//
//	<count>\t<rep_id>, <dup_1>, <dup_2>, ...
func loadDuplicates(path string) (*repMapping, error) {
	r, closeIn, err := cliutil.OpenInput(nil, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()

	m := &repMapping{
		repToMembers: make(map[string][]string),
		contigToRep:  make(map[string]string),
	}
	if err := eachLine(r, func(_ int, line string) error {
		if line != "" {
			parseDuplicateLine(line, m)
		}
		return nil
	}); err != nil {
		return nil, err
	}
	return m, nil
}

func parseDuplicateLine(line string, m *repMapping) {
	_, rest, ok := strings.Cut(line, "\t")
	if !ok {
		return
	}
	rawMembers := strings.Split(rest, ",")
	members := make([]string, 0, len(rawMembers))
	for _, tok := range rawMembers {
		if s := strings.TrimSpace(tok); s != "" {
			members = append(members, s)
		}
	}
	if len(members) == 0 {
		return
	}
	rep := members[0]
	m.repToMembers[rep] = members
	for _, mem := range members {
		m.contigToRep[mem] = rep
	}
}

// loadRepMap loads a flat <prefix>_rep_map.tsv (contig, representative, group_size).
func loadRepMap(path string) (*repMapping, error) {
	r, closeIn, err := cliutil.OpenInput(nil, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()

	m := &repMapping{
		repToMembers: make(map[string][]string),
		contigToRep:  make(map[string]string),
	}
	if err := eachLine(r, func(lineNum int, line string) error {
		if lineNum > 1 && line != "" {
			if contig, rep, ok := strings.Cut(line, "\t"); ok {
				if tab := strings.IndexByte(rep, '\t'); tab >= 0 {
					rep = rep[:tab]
				}
				m.contigToRep[contig] = rep
				m.repToMembers[rep] = append(m.repToMembers[rep], contig)
			}
		}
		return nil
	}); err != nil {
		return nil, err
	}
	return m, nil
}

// loadCircular loads a 2-column tab-separated circularity file (contig -> '0'/'1').
func loadCircular(path string) (map[string]string, error) {
	r, closeIn, err := cliutil.OpenInput(nil, path)
	if err != nil {
		return nil, err
	}
	defer func() { _ = closeIn() }()

	circ := make(map[string]string)
	if err := eachLine(r, func(_ int, line string) error {
		if line != "" {
			if contig, rest, ok := strings.Cut(line, "\t"); ok {
				if tab := strings.IndexByte(rest, '\t'); tab >= 0 {
					rest = rest[:tab]
				}
				circ[contig] = rest
			}
		}
		return nil
	}); err != nil {
		return nil, err
	}
	return circ, nil
}

// readSequenceIDs reads sequence IDs in order from a FASTA (plain or gzip) or
// a .fidx index file.
func readSequenceIDs(ctx context.Context, path string) (ids []string, err error) {
	r, closeIn, err := cliutil.OpenInput(nil, path)
	if err != nil {
		return nil, err
	}
	defer func() { err = cmp.Or(err, closeIn()) }()

	br := bufio.NewReaderSize(r, fasta.DefaultBufferSize)
	isIndex, err := index.IsIndex(br)
	if err != nil {
		return nil, err
	}
	if isIndex {
		idx, err := index.Read(br)
		if err != nil {
			return nil, err
		}
		ids = make([]string, 0, idx.NumSeqs())
		for e := range idx.Entries() {
			ids = append(ids, e.ID)
		}
		return ids, nil
	}

	sc := fasta.NewScanner(br)
	defer func() { _ = sc.Close() }()
	for sc.Scan(ctx) {
		ids = append(ids, sc.Data().ID)
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}
	return ids, nil
}

func expandPipePlasmids(pipeStr string, m *repMapping) (int, string) {
	if pipeStr == "" {
		return 0, ""
	}
	seen := make(map[string]struct{})
	var expanded []string
	for token := range strings.SplitSeq(pipeStr, "|") {
		token = strings.TrimSpace(token)
		if token == "" {
			continue
		}
		for _, member := range m.membersFor(token) {
			if _, ok := seen[member]; !ok {
				seen[member] = struct{}{}
				expanded = append(expanded, member)
			}
		}
	}
	slices.Sort(expanded)
	return len(expanded), strings.Join(expanded, "|")
}
