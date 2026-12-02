// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"bufio"
	"compress/gzip"
	"context"
	"errors"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/internal/fastaparse"
)

// SeqTable maps sequence names to dense integer IDs and records sequence
// lengths.
type SeqTable struct {
	explicit bool
	nameToID map[string]uint32
	names    []string
	lengths  []int64
}

func newSeqTable(explicit bool, capHint int) *SeqTable {
	return &SeqTable{
		explicit: explicit,
		nameToID: make(map[string]uint32, capHint),
		names:    make([]string, 0, capHint),
		lengths:  make([]int64, 0, capHint),
	}
}

func (st *SeqTable) add(name string, length int64) uint32 {
	if id, ok := st.nameToID[name]; ok {
		if length > st.lengths[id] {
			st.lengths[id] = length
		}
		return id
	}
	id := uint32(len(st.names))
	st.nameToID[name] = id
	st.names = append(st.names, name)
	st.lengths = append(st.lengths, length)
	return id
}

func (st *SeqTable) lookup(name string) (uint32, bool) {
	id, ok := st.nameToID[name]
	return id, ok
}

// Len returns the number of sequences in the table.
func (st *SeqTable) Len() int {
	if st == nil {
		return 0
	}
	return len(st.names)
}

// SequencesFromIndex constructs a [SeqTable] from a pre-built FASTA index.
func SequencesFromIndex(idx *index.T) (*SeqTable, error) {
	if idx == nil {
		return nil, errors.New("paf/ani: nil FASTA index")
	}
	st := newSeqTable(true, idx.NumSeqs())
	for e := range idx.Entries() {
		st.add(e.ID, int64(e.Length))
	}
	return st, nil
}

// ReadFAI reads sequence names and lengths from a .fai or two-column .len
// tab-delimited stream.
func ReadFAI(r io.Reader) (*SeqTable, error) {
	br := bufio.NewReaderSize(r, 256*1024)
	st := newSeqTable(true, 0)
	lineNum := 0
	for {
		line, err := br.ReadString('\n')
		if err != nil && !errors.Is(err, io.EOF) {
			return nil, err
		}
		lineNum++
		trimmed := strings.TrimSpace(line)
		if trimmed != "" {
			if parseErr := addFAILine(st, trimmed); parseErr != nil {
				return nil, fmt.Errorf("fai line %d: %w", lineNum, parseErr)
			}
		}
		if errors.Is(err, io.EOF) {
			break
		}
	}
	if st.Len() == 0 {
		return nil, errors.New("paf/ani: empty sequence index")
	}
	return st, nil
}

func addFAILine(st *SeqTable, line string) error {
	tab1 := strings.IndexByte(line, '\t')
	if tab1 <= 0 {
		return fmt.Errorf("missing tab separator in %q", line)
	}
	name := line[:tab1]
	rem := line[tab1+1:]
	if tab2 := strings.IndexByte(rem, '\t'); tab2 >= 0 {
		rem = rem[:tab2]
	}
	n, err := strconv.ParseInt(strings.TrimSpace(rem), 10, 64)
	if err != nil || n < 0 {
		return fmt.Errorf("invalid sequence length %q", rem)
	}
	st.add(name, n)
	return nil
}

// ReadFASTALengths streams a plain-text FASTA reader and records the ID and
// length of every sequence without retaining sequence bytes.
func ReadFASTALengths(ctx context.Context, r io.Reader) (*SeqTable, error) {
	st := newSeqTable(true, 0)
	err := fastaparse.Stream(ctx, r, fastaparse.AlphabetAny, false, 256*1024, func(id, _ string, seq []byte) error {
		st.add(id, int64(len(seq)))
		return nil
	})
	if err != nil {
		return nil, err
	}
	if st.Len() == 0 {
		return nil, errors.New("paf/ani: empty FASTA input")
	}
	return st, nil
}

// OpenSequences loads sequence names and lengths from path, automatically
// detecting FASTA index (.fidx), gzipped or plain FASTA, and .fai/.len files.
func OpenSequences(ctx context.Context, path string) (st *SeqTable, err error) {
	f, err := os.Open(path) // #nosec G304 -- user-supplied sequence/index path
	if err != nil {
		return nil, err
	}
	defer func() { err = errors.Join(err, f.Close()) }()

	br := bufio.NewReaderSize(f, 256*1024)
	magic, peekErr := br.Peek(4)
	if peekErr != nil && !errors.Is(peekErr, io.EOF) {
		return nil, peekErr
	}
	if len(magic) >= 4 && string(magic[:4]) == "FIDX" {
		idx, err := index.Read(br)
		if err != nil {
			return nil, err
		}
		return SequencesFromIndex(idx)
	}
	if len(magic) >= 2 && magic[0] == 0x1f && magic[1] == 0x8b {
		gz, err := gzip.NewReader(br)
		if err != nil {
			return nil, fmt.Errorf("%s: %w", path, err)
		}
		defer func() { err = errors.Join(err, gz.Close()) }()
		br = bufio.NewReaderSize(gz, 256*1024)
	}
	return readTextSequences(ctx, br)
}

func readTextSequences(ctx context.Context, br *bufio.Reader) (*SeqTable, error) {
	for {
		b, err := br.Peek(1)
		if err != nil {
			if errors.Is(err, io.EOF) {
				return nil, errors.New("paf/ani: empty sequence file")
			}
			return nil, err
		}
		switch b[0] {
		case ' ', '\t', '\r', '\n':
			_, _ = br.ReadByte()
		case '>', ';', '#':
			return ReadFASTALengths(ctx, br)
		default:
			return ReadFAI(br)
		}
	}
}
