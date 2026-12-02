// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

import (
	"bytes"
	"context"
	"errors"
	"fmt"
	"math"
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
	// ErrMultipleRecords indicates more than one record in the input to
	// ParseRecord.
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
	initBaseClasses()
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

// Add adds the counts in o to c.
func (c *Counts) Add(o Counts) {
	c.A += o.A
	c.C += o.C
	c.G += o.G
	c.T += o.T
	c.N += o.N
	c.Gap += o.Gap
	c.Other += o.Other
	c.Lower += o.Lower
}

// GCContent returns the fraction of unambiguous nucleotides (A, C, G and
// T/U) that are G or C, in [0, 1], or 0 if there are none. N, other IUPAC
// ambiguity codes and gaps are excluded, as is conventional (e.g. seqkit,
// QUAST), so that N-rich assemblies are not reported as GC-poor.
func (c Counts) GCContent() float64 {
	acgt := c.A + c.C + c.G + c.T
	if acgt <= 0 {
		return 0
	}
	return float64(c.G+c.C) / float64(acgt)
}

// NonGap returns the number of symbols that are not gaps.
func (c Counts) NonGap() int64 {
	return c.A + c.C + c.G + c.T + c.N + c.Other
}

// NFraction returns the fraction of non-gap symbols that are N, in [0, 1],
// or 0 if there are none.
func (c Counts) NFraction() float64 {
	nonGap := c.NonGap()
	if nonGap <= 0 {
		return 0
	}
	return float64(c.N) / float64(nonGap)
}

const (
	classA = iota
	classC
	classG
	classT
	classN
	classGap
	classOther
	numClasses
	classLower = 0x80
)

var baseClass [256]uint8

func initBaseClasses() {
	for i := range baseClass {
		baseClass[i] = classOther
	}
	for b, cl := range map[byte]uint8{
		'A': classA, 'C': classC, 'G': classG, 'T': classT, 'U': classT, 'N': classN,
	} {
		baseClass[b] = cl
	}
	for b := byte('a'); b <= 'z'; b++ {
		baseClass[b] = baseClass[b-'a'+'A'] | classLower
	}
	baseClass['-'] = classGap
	baseClass['.'] = classGap
}

// BaseCounts counts nucleotide, ambiguous, gap, and lowercase (soft-masked)
// bases in t.Seq in a single pass.
func (t T) BaseCounts() Counts {
	var n [numClasses]int64
	var lower int64
	for _, b := range t.Seq {
		cl := baseClass[b]
		n[cl&^classLower]++
		lower += int64(cl >> 7)
	}
	return Counts{
		A: n[classA], C: n[classC], G: n[classG], T: n[classT], N: n[classN],
		Gap: n[classGap], Other: n[classOther], Lower: lower,
	}
}

// GCContent returns the GC fraction of t.Seq; see [Counts.GCContent].
func (t T) GCContent() float64 {
	return t.BaseCounts().GCContent()
}

// NCount returns the count of ambiguous 'N'/'n' bases in t.Seq.
func (t T) NCount() int64 {
	return int64(bytes.Count(t.Seq, []byte{'N'}) + bytes.Count(t.Seq, []byte{'n'}))
}

// NFraction returns the fraction of non-gap bases that are 'N'/'n', in [0, 1].
func (t T) NFraction() float64 {
	nonGap := t.Len() - t.GapCount()
	if nonGap <= 0 {
		return 0
	}
	return float64(t.NCount()) / float64(nonGap)
}

// GapCount returns the count of '-' and '.' gap characters in t.Seq.
func (t T) GapCount() int64 {
	return int64(bytes.Count(t.Seq, []byte{'-'}) + bytes.Count(t.Seq, []byte{'.'}))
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

// ParseRecord parses a single FASTA record from data, using the same rules
// as [Reader] with its default options. It returns ErrMultipleRecords if
// data holds more than one record.
func ParseRecord(data []byte) (T, error) {
	r := newReader(bytes.NewReader(data), defaultOptions())
	r.batchBytes = math.MaxInt // so that PopN does not stop after a large first record
	var items [2]T
	n, _, err := r.PopN(context.Background(), items[:])
	switch {
	case err != nil:
		return T{}, err
	case n == 0:
		return T{}, ErrEmptyHeader
	case n > 1:
		return T{}, ErrMultipleRecords
	}
	return items[0], nil
}
