// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package fastaparse provides shared FASTA alphabet validation, header/sequence
// line parsing, and streaming record parsing for formats/fasta and
// formats/fasta/index.
package fastaparse

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/internal/textstream"
)

var (
	// ErrEmptyHeader indicates a '>' header line with no sequence identifier.
	ErrEmptyHeader = errors.New("empty sequence identifier")
	// ErrUnexpectedSequence indicates sequence data before any '>' header line.
	ErrUnexpectedSequence = errors.New("sequence data before header")
	// ErrInvalidSymbol indicates a sequence byte disallowed by the configured Alphabet.
	ErrInvalidSymbol = errors.New("invalid sequence symbol")
	// ErrMultipleRecords indicates more than one record in the input to ParseRecord.
	ErrMultipleRecords = errors.New("multiple records")
	// ErrUnknownAlphabet indicates an unrecognised alphabet name.
	ErrUnknownAlphabet = errors.New("unknown alphabet")
)

// Alphabet selects sequence character validation performed while parsing.
type Alphabet uint8

const (
	// AlphabetAny accepts any printable non-whitespace ASCII byte (0x21..0x7e).
	AlphabetAny Alphabet = iota
	// AlphabetDNA accepts IUPAC DNA symbols (ACGTNRYSWKMBDHV) and gap characters (-, .).
	AlphabetDNA
	// AlphabetRNA accepts IUPAC RNA symbols (ACGUNRYSWKMBDHV) and gap characters (-, .).
	AlphabetRNA
	// AlphabetProtein accepts IUPAC amino acid symbols (ACDEFGHIKLMNPQRSTVWYBZXUO), stop (*), and gap characters (-, .).
	AlphabetProtein
)

var alphabetNames = [...]string{
	AlphabetAny:     "any",
	AlphabetDNA:     "dna",
	AlphabetRNA:     "rna",
	AlphabetProtein: "protein",
}

// Alphabets returns all supported alphabets in a fixed order.
func Alphabets() []Alphabet {
	return []Alphabet{AlphabetAny, AlphabetDNA, AlphabetRNA, AlphabetProtein}
}

// String returns the alphabet's name as accepted by ParseAlphabet.
func (a Alphabet) String() string {
	if int(a) < len(alphabetNames) {
		return alphabetNames[a]
	}
	return fmt.Sprintf("Alphabet(%d)", a)
}

// ParseAlphabet parses an alphabet name ("any", "dna", "rna" or "protein",
// case-insensitive). The empty string is treated as AlphabetAny.
func ParseAlphabet(s string) (Alphabet, error) {
	name := strings.ToLower(strings.TrimSpace(s))
	if name == "" {
		return AlphabetAny, nil
	}
	for _, a := range Alphabets() {
		if a.String() == name {
			return a, nil
		}
	}
	return 0, fmt.Errorf("%w: %q", ErrUnknownAlphabet, s)
}

var (
	dnaTable     [256]bool
	rnaTable     [256]bool
	proteinTable [256]bool
)

func init() {
	initTable(&dnaTable, "ACGTNRYSWKMBDHV-.")
	initTable(&rnaTable, "ACGUNRYSWKMBDHV-.")
	initTable(&proteinTable, "ACDEFGHIKLMNPQRSTVWYBZXUO*-.")
}

func initTable(tbl *[256]bool, chars string) {
	for i := range len(chars) {
		c := chars[i]
		tbl[c] = true
		if c >= 'A' && c <= 'Z' {
			tbl[c+'a'-'A'] = true
		}
	}
}

// ValidSymbol reports whether b is allowed under alpha.
func ValidSymbol(alpha Alphabet, b byte) bool {
	switch alpha {
	case AlphabetAny:
		return b >= 0x21 && b <= 0x7e
	case AlphabetDNA:
		return dnaTable[b]
	case AlphabetRNA:
		return rnaTable[b]
	case AlphabetProtein:
		return proteinTable[b]
	default:
		return false
	}
}

// ParseHeaderLine extracts the sequence ID and optional description from a '>'
// FASTA header line.
func ParseHeaderLine(line []byte) (id, desc string, err error) {
	body := strings.TrimLeft(string(line[1:]), " \t")
	if body == "" {
		return "", "", ErrEmptyHeader
	}
	if i := strings.IndexAny(body, " \t"); i >= 0 {
		return body[:i], strings.TrimSpace(body[i+1:]), nil
	}
	return body, "", nil
}

// AppendSeqLine appends non-whitespace sequence bytes from src to dst,
// validating against alpha and optionally normalizing lowercase ASCII to
// uppercase.
func AppendSeqLine(dst, src []byte, alpha Alphabet, uppercase bool) ([]byte, error) {
	for _, b := range src {
		if b == ' ' || b == '\t' {
			continue
		}
		if !ValidSymbol(alpha, b) {
			return dst, fmt.Errorf("%w: %s", ErrInvalidSymbol, strconv.QuoteRune(rune(b)))
		}
		if uppercase && b >= 'a' && b <= 'z' {
			b -= 'a' - 'A'
		}
		dst = append(dst, b)
	}
	return dst, nil
}

// Stream reads FASTA records sequentially from r, calling emit for each record.
// The seq slice passed to emit is reused between calls; emit must copy it if
// retained beyond the callback.
func Stream(ctx context.Context, r io.Reader, alpha Alphabet, uppercase bool, bufSize int, emit func(id, desc string, seq []byte) error) error {
	if bufSize < 1 {
		bufSize = 256 * 1024
	}
	br := bufio.NewReaderSize(r, bufSize)
	st := streamState{alpha: alpha, uppercase: uppercase, emit: emit}

	for {
		if err := ctx.Err(); err != nil {
			return err
		}
		line, eof, err := textstream.ReadLine(br, &st.lineBuf, &st.lineNum)
		if err != nil {
			return err
		}
		if err := st.handleLine(line); err != nil {
			return err
		}
		if eof {
			if st.hasCur {
				return emit(st.curID, st.curDesc, st.curSeq)
			}
			return nil
		}
	}
}

type streamState struct {
	alpha     Alphabet
	uppercase bool
	emit      func(id, desc string, seq []byte) error
	lineBuf   []byte
	lineNum   int
	curID     string
	curDesc   string
	curSeq    []byte
	hasCur    bool
}

func (s *streamState) handleLine(line []byte) error {
	if len(line) == 0 || line[0] == ';' || line[0] == '#' {
		return nil
	}
	switch {
	case line[0] == '>':
		id, desc, err := ParseHeaderLine(line)
		if err != nil {
			return fmt.Errorf("line %d: %w", s.lineNum, err)
		}
		if s.hasCur {
			if err := s.emit(s.curID, s.curDesc, s.curSeq); err != nil {
				return err
			}
			s.curSeq = s.curSeq[:0]
		}
		s.curID, s.curDesc, s.hasCur = id, desc, true
	case !s.hasCur:
		return fmt.Errorf("line %d: %w", s.lineNum, ErrUnexpectedSequence)
	default:
		var err error
		s.curSeq, err = AppendSeqLine(s.curSeq, line, s.alpha, s.uppercase)
		if err != nil {
			return fmt.Errorf("line %d: %w", s.lineNum, err)
		}
	}
	return nil
}
