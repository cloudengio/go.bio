// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

import (
	"bytes"
	"errors"
	"fmt"
	"strconv"
	"strings"
)

// DefaultLineWidth is the default sequence wrap width used when formatting
// FASTA records.
const DefaultLineWidth = 70

var (
	// ErrEmptyHeader indicates a '>' header line with no sequence identifier.
	ErrEmptyHeader = errors.New("empty sequence identifier")
	// ErrUnexpectedSequence indicates sequence data before any '>' header line.
	ErrUnexpectedSequence = errors.New("sequence data before header")
	// ErrInvalidSymbol indicates a sequence byte disallowed by the configured Alphabet.
	ErrInvalidSymbol = errors.New("invalid sequence symbol")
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

func validSymbol(alpha Alphabet, b byte) bool {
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

// T represents a single sequence record in a FASTA file.
type T struct {
	ID          string
	Description string
	Seq         []byte
}

// Len returns the sequence length in bytes.
func (t T) Len() int64 {
	return int64(len(t.Seq))
}

// Counts holds per-symbol summary counts for a FASTA sequence.
type Counts struct {
	A     int64 `json:"a"`
	C     int64 `json:"c"`
	G     int64 `json:"g"`
	T     int64 `json:"t"` // includes T and U
	N     int64 `json:"n"`
	Gap   int64 `json:"gap"` // '-' and '.'
	Other int64 `json:"other"`
	Lower int64 `json:"lower"`
}

// BaseCounts counts nucleotide, ambiguous, gap, and lowercase (soft-masked)
// bases in t.Seq.
func (t T) BaseCounts() Counts {
	var c Counts
	for _, b := range t.Seq {
		if b >= 'a' && b <= 'z' {
			c.Lower++
			b -= 'a' - 'A'
		}
		switch b {
		case 'A':
			c.A++
		case 'C':
			c.C++
		case 'G':
			c.G++
		case 'T', 'U':
			c.T++
		case 'N':
			c.N++
		case '-', '.':
			c.Gap++
		default:
			c.Other++
		}
	}
	return c
}

// GCContent returns the fraction of non-gap bases that are G or C, in [0, 1].
// Returns 0 if there are no non-gap bases.
func (t T) GCContent() float64 {
	c := t.BaseCounts()
	nonGap := int64(len(t.Seq)) - c.Gap
	if nonGap <= 0 {
		return 0
	}
	return float64(c.G+c.C) / float64(nonGap)
}

// NCount returns the count of ambiguous 'N'/'n' bases in t.Seq.
func (t T) NCount() int64 {
	var n int64
	for _, b := range t.Seq {
		if b == 'N' || b == 'n' {
			n++
		}
	}
	return n
}

// NFraction returns the fraction of non-gap bases that are 'N'/'n', in [0, 1].
func (t T) NFraction() float64 {
	c := t.BaseCounts()
	nonGap := int64(len(t.Seq)) - c.Gap
	if nonGap <= 0 {
		return 0
	}
	return float64(c.N) / float64(nonGap)
}

// GapCount returns the count of '-' and '.' gap characters in t.Seq.
func (t T) GapCount() int64 {
	var n int64
	for _, b := range t.Seq {
		if b == '-' || b == '.' {
			n++
		}
	}
	return n
}

// String formats the record in FASTA format wrapped at [DefaultLineWidth]
// columns without a trailing newline.
func (t T) String() string {
	b, _ := t.AppendWrapped(make([]byte, 0, len(t.ID)+len(t.Description)+len(t.Seq)+16), DefaultLineWidth)
	return string(b)
}

// AppendText appends the FASTA representation wrapped at [DefaultLineWidth]
// columns without a trailing newline, implementing encoding.TextAppender.
func (t T) AppendText(b []byte) ([]byte, error) {
	return t.AppendWrapped(b, DefaultLineWidth)
}

// AppendWrapped appends the FASTA representation of t to b, wrapping sequence
// lines at width columns (or on a single line if width <= 0), without a
// trailing newline.
func (t T) AppendWrapped(b []byte, width int) ([]byte, error) {
	b = append(b, '>')
	b = append(b, t.ID...)
	if t.Description != "" {
		b = append(b, ' ')
		b = append(b, t.Description...)
	}
	if len(t.Seq) == 0 {
		return b, nil
	}
	b = append(b, '\n')
	if width <= 0 || len(t.Seq) <= width {
		return append(b, t.Seq...), nil
	}
	for i := 0; i < len(t.Seq); i += width {
		if i > 0 {
			b = append(b, '\n')
		}
		end := min(i+width, len(t.Seq))
		b = append(b, t.Seq[i:end]...)
	}
	return b, nil
}

func parseHeaderLine(line []byte) (id, desc string, err error) {
	body := strings.TrimLeft(string(line[1:]), " \t")
	if body == "" {
		return "", "", ErrEmptyHeader
	}
	if i := strings.IndexAny(body, " \t"); i >= 0 {
		return body[:i], strings.TrimSpace(body[i+1:]), nil
	}
	return body, "", nil
}

func appendSeqLine(dst, src []byte, alpha Alphabet, uppercase bool) ([]byte, error) {
	for _, b := range src {
		if b == ' ' || b == '\t' {
			continue
		}
		if !validSymbol(alpha, b) {
			return dst, fmt.Errorf("%w: %s", ErrInvalidSymbol, strconv.QuoteRune(rune(b)))
		}
		if uppercase && b >= 'a' && b <= 'z' {
			b -= 'a' - 'A'
		}
		dst = append(dst, b)
	}
	return dst, nil
}

// ParseRecord parses a single FASTA record from data.
func ParseRecord(data []byte) (T, error) {
	var rec T
	var hasHeader bool
	rest := data
	for len(rest) > 0 {
		var line []byte
		if i := bytes.IndexByte(rest, '\n'); i >= 0 {
			line = rest[:i]
			rest = rest[i+1:]
		} else {
			line = rest
			rest = nil
		}
		if len(line) > 0 && line[len(line)-1] == '\r' {
			line = line[:len(line)-1]
		}
		if len(line) == 0 {
			continue
		}
		if line[0] == '>' {
			if hasHeader {
				return T{}, errors.New("fasta: multiple records in ParseRecord input")
			}
			var err error
			rec.ID, rec.Description, err = parseHeaderLine(line)
			if err != nil {
				return T{}, err
			}
			hasHeader = true
			continue
		}
		if !hasHeader {
			if line[0] == ';' || line[0] == '#' {
				continue
			}
			return T{}, ErrUnexpectedSequence
		}
		var err error
		rec.Seq, err = appendSeqLine(rec.Seq, line, AlphabetAny, false)
		if err != nil {
			return T{}, err
		}
	}
	if !hasHeader {
		return T{}, ErrEmptyHeader
	}
	return rec, nil
}
