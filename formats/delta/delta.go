// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package delta

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"io"
	"math"
	"slices"
	"strconv"

	"cloudeng.io/bio/formats/internal/textstream"
	"cloudeng.io/bio/formats/paf"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

// Sentinel errors returned (wrapped) by the delta parser and converter. Use
// errors.Is to test for them.
var (
	ErrInvalidHeader     = errors.New("invalid delta file header")
	ErrInvalidGroup      = errors.New("invalid sequence pair header")
	ErrTooFewFields      = errors.New("fewer than 7 alignment header fields")
	ErrEmptyField        = errors.New("empty field")
	ErrInvalidInt        = errors.New("invalid integer")
	ErrIntOverflow       = errors.New("integer overflow")
	ErrInvalidCoords     = errors.New("invalid coordinates: require 1 <= start,end <= length")
	ErrUnexpectedLine    = errors.New("unexpected line outside alignment group or block")
	ErrUnterminatedBlock = errors.New("unterminated alignment block before EOF")
	ErrInconsistentDelta = errors.New("inconsistent delta steps relative to alignment lengths")
	ErrUnsupportedPROMER = errors.New("PAF CIGAR generation is not supported for PROMER delta files")
)

// Program identifies the MUMmer alignment tool recorded in a .delta header.
type Program string

const (
	// ProgramNUCMER identifies nucleotide alignments written by nucmer.
	ProgramNUCMER Program = "NUCMER"
	// ProgramPROMER identifies 6-frame translated alignments written by promer.
	ProgramPROMER Program = "PROMER"
)

// Header holds the two-line prologue at the top of a MUMmer .delta file.
type Header struct {
	RefFile   string
	QueryFile string
	Program   Program
}

// String formats the header as the two-line .delta prologue without a trailing
// newline.
func (h Header) String() string {
	b, _ := h.AppendText(make([]byte, 0, len(h.RefFile)+len(h.QueryFile)+16))
	return string(b)
}

// AppendText appends the two-line .delta header to b without a trailing newline.
func (h Header) AppendText(b []byte) ([]byte, error) {
	prog := h.Program
	if prog == "" {
		prog = ProgramNUCMER
	}
	b = append(b, h.RefFile...)
	b = append(b, ' ')
	b = append(b, h.QueryFile...)
	b = append(b, '\n')
	b = append(b, prog...)
	return b, nil
}

// T represents a single alignment block from a MUMmer .delta file.
//
// RefStart..RefEnd and QueryStart..QueryEnd are normalized to 0-based,
// half-open intervals matching PAF conventions, with Strand indicating relative
// orientation ('+' or '-'). RefReversed records that the reference
// coordinates were descending in the .delta file, as promer writes them for
// alignments in a reverse reading frame of the reference (nucmer always writes
// them ascending); the query coordinates were descending if Strand differs
// from that. [Writer] uses both to write the coordinates back as they were
// read.
type T struct {
	RefName     string
	RefLength   int64
	RefStart    int64
	RefEnd      int64
	QueryName   string
	QueryLength int64
	QueryStart  int64
	QueryEnd    int64
	Strand      byte // '+' or '-'
	RefReversed bool
	Errors      int64
	SimErrors   int64
	StopCodons  int64
	Deltas      []int64
	Program     Program

	// qInsertions and rDeletions cache count(d < 0) and count(d > 0)
	// computed while parsing so that AlignmentBlockLength remains exact even
	// when WithSkipDeltas omits Deltas.
	qInsertions    int64
	rDeletions     int64
	hasIndelCounts bool
}

func (t T) indelCounts() (qIns, rDel int64) {
	if t.hasIndelCounts {
		return t.qInsertions, t.rDeletions
	}
	for _, d := range t.Deltas {
		if d < 0 {
			qIns++
		} else if d > 0 {
			rDel++
		}
	}
	return qIns, rDel
}

// AlignmentBlockLength returns the total number of alignment columns (matches,
// mismatches, and indels) spanned by the block.
func (t T) AlignmentBlockLength() int64 {
	rSpan := t.RefEnd - t.RefStart
	qIns, rDel := t.indelCounts()
	if t.Program == ProgramPROMER {
		return rSpan + 3*qIns
	}
	qSpan := t.QueryEnd - t.QueryStart
	return max(rSpan+qIns, qSpan+rDel)
}

// ResidueMatches returns the estimated number of identical residues/bases
// aligned in the block (AlignmentBlockLength - Errors, clamped at 0). For
// PROMER records, amino-acid Errors are scaled by 3 to nucleotide units.
func (t T) ResidueMatches() int64 {
	blen := t.AlignmentBlockLength()
	errs := t.Errors
	if t.Program == ProgramPROMER {
		errs *= 3
	}
	if errs >= blen {
		return 0
	}
	return blen - errs
}

// Identity returns ResidueMatches() / AlignmentBlockLength(), or 0 if the
// block length is zero.
func (t T) Identity() float64 {
	blen := t.AlignmentBlockLength()
	if blen <= 0 {
		return 0
	}
	return float64(t.ResidueMatches()) / float64(blen)
}

// QueryCoverage returns the fraction of QueryLength covered by this block.
func (t T) QueryCoverage() float64 {
	if t.QueryLength <= 0 {
		return 0
	}
	return float64(t.QueryEnd-t.QueryStart) / float64(t.QueryLength)
}

// RefCoverage returns the fraction of RefLength covered by this block.
func (t T) RefCoverage() float64 {
	if t.RefLength <= 0 {
		return 0
	}
	return float64(t.RefEnd-t.RefStart) / float64(t.RefLength)
}

// ANIBlock returns the alignment interval formatted for [pafani.Collector].
func (t T) ANIBlock() pafani.Block {
	return pafani.Block{
		QStart:  t.QueryStart,
		QEnd:    t.QueryEnd,
		RStart:  t.RefStart,
		REnd:    t.RefEnd,
		Matches: t.ResidueMatches(),
		Alen:    t.AlignmentBlockLength(),
	}
}

// AppendCIGAR appends the PAF/SAM CIGAR string (using M, I, D operators matching
// paftools.js delta2paf) for this block to b and returns the total alignment
// block length.
func (t T) AppendCIGAR(b []byte) ([]byte, int64, error) {
	if t.Program == ProgramPROMER {
		return b, 0, ErrUnsupportedPROMER
	}
	ops, blen, err := buildCIGAROps(t.RefEnd-t.RefStart, t.QueryEnd-t.QueryStart, t.Deltas)
	if err != nil {
		return b, 0, err
	}
	for _, op := range ops {
		b = strconv.AppendUint(b, op>>4, 10)
		b = append(b, cigarLetters[op&0xf])
	}
	return b, blen, nil
}

var cigarLetters = [3]byte{'M', 'I', 'D'}

func buildCIGAROps(rSpan, qSpan int64, deltas []int64) ([]uint64, int64, error) {
	ops := make([]uint64, 0, 2*len(deltas)+1)
	var x, y int64
	for _, d := range deltas {
		if d > 0 {
			l := d - 1
			x += l + 1
			y += l
			ops = appendMatchAndIndel(ops, l, 2) // D
		} else if d < 0 {
			l := -d - 1
			x += l
			y += l + 1
			ops = appendMatchAndIndel(ops, l, 1) // I
		}
	}
	remR := rSpan - x
	remQ := qSpan - y
	if remR != remQ || remR < 0 {
		return nil, 0, fmt.Errorf("%w: ref remaining %d != query remaining %d", ErrInconsistentDelta, remR, remQ)
	}
	ops = append(ops, uint64(remR)<<4) // trailing M
	var blen int64
	for _, op := range ops {
		blen += int64(op >> 4)
	}
	return ops, blen, nil
}

func appendMatchAndIndel(ops []uint64, matchLen int64, opCode uint64) []uint64 {
	if matchLen > 0 {
		ops = append(ops, uint64(matchLen)<<4)
	}
	if n := len(ops); n > 0 && ops[n-1]&0xf == opCode {
		ops[n-1] += 1 << 4
		return ops
	}
	return append(ops, (1<<4)|opCode)
}

// ToPAF converts the delta alignment block into a PAF record matching the
// conventions of minimap2's paftools.js delta2paf (0-based coordinates,
// MappingQuality 0, NM:i: tag, and optional cg:Z: CIGAR tag).
func (t T) ToPAF(includeCIGAR bool) (paf.T, error) {
	blen := t.AlignmentBlockLength()
	tags := make([]paf.Tag, 0, 2)
	tags = append(tags, paf.Tag{
		Key:   "NM",
		Type:  'i',
		Value: strconv.FormatInt(t.Errors, 10),
	})
	if includeCIGAR {
		cigar, cgLen, err := t.AppendCIGAR(make([]byte, 0, len(t.Deltas)*8+16))
		if err != nil {
			return paf.T{}, err
		}
		blen = cgLen
		tags = append(tags, paf.Tag{
			Key:   "cg",
			Type:  'Z',
			Value: string(cigar),
		})
	}
	matches := max(blen-t.Errors, 0)
	if t.Program == ProgramPROMER {
		matches = max(blen-3*t.Errors, 0)
	}
	return paf.T{
		QueryName:            t.QueryName,
		QueryLength:          t.QueryLength,
		QueryStart:           t.QueryStart,
		QueryEnd:             t.QueryEnd,
		Strand:               t.Strand,
		TargetName:           t.RefName,
		TargetLength:         t.RefLength,
		TargetStart:          t.RefStart,
		TargetEnd:            t.RefEnd,
		ResidueMatches:       matches,
		AlignmentBlockLength: blen,
		MappingQuality:       0,
		Tags:                 tags,
	}, nil
}

// Writer formats [T] records back into canonical MUMmer .delta format,
// grouping consecutive alignments that share the same reference and query pair
// under a single '>' header line.
type Writer struct {
	bw          *bufio.Writer
	buf         []byte
	wroteHeader bool
	hasGroup    bool
	curRef      string
	curQuery    string
	curRefLen   int64
	curQueryLen int64
}

// NewWriter returns a Writer writing .delta output to w.
func NewWriter(w io.Writer) *Writer {
	return &Writer{
		bw:  bufio.NewWriterSize(w, DefaultBufferSize),
		buf: make([]byte, 0, 256),
	}
}

// WriteHeader writes the two-line .delta file prologue. It must be called
// before WriteRecord, or WriteRecord will emit a default NUCMER header.
func (w *Writer) WriteHeader(hdr Header) error {
	if w.wroteHeader {
		return nil
	}
	w.wroteHeader = true
	w.buf = w.buf[:0]
	w.buf, _ = hdr.AppendText(w.buf)
	w.buf = append(w.buf, '\n')
	_, err := w.bw.Write(w.buf)
	return err
}

// WriteRecord writes rec in .delta format, emitting a new '>' pair header
// whenever the reference or query sequence changes.
func (w *Writer) WriteRecord(rec T) error {
	if !w.wroteHeader {
		if err := w.WriteHeader(Header{Program: rec.Program}); err != nil {
			return err
		}
	}
	w.buf = w.buf[:0]
	if !w.hasGroup ||
		w.curRef != rec.RefName ||
		w.curQuery != rec.QueryName ||
		w.curRefLen != rec.RefLength ||
		w.curQueryLen != rec.QueryLength {
		w.hasGroup = true
		w.curRef = rec.RefName
		w.curQuery = rec.QueryName
		w.curRefLen = rec.RefLength
		w.curQueryLen = rec.QueryLength
		w.buf = append(w.buf, '>')
		w.buf = append(w.buf, rec.RefName...)
		w.buf = append(w.buf, ' ')
		w.buf = append(w.buf, rec.QueryName...)
		w.buf = append(w.buf, ' ')
		w.buf = strconv.AppendInt(w.buf, rec.RefLength, 10)
		w.buf = append(w.buf, ' ')
		w.buf = strconv.AppendInt(w.buf, rec.QueryLength, 10)
		w.buf = append(w.buf, '\n')
	}

	r0, r1 := rec.RefStart+1, rec.RefEnd
	q0, q1 := rec.QueryStart+1, rec.QueryEnd
	if rec.RefReversed {
		r0, r1 = r1, r0
	}
	if (rec.Strand == '-') != rec.RefReversed {
		q0, q1 = q1, q0
	}
	w.buf = strconv.AppendInt(w.buf, r0, 10)
	w.buf = append(w.buf, ' ')
	w.buf = strconv.AppendInt(w.buf, r1, 10)
	w.buf = append(w.buf, ' ')
	w.buf = strconv.AppendInt(w.buf, q0, 10)
	w.buf = append(w.buf, ' ')
	w.buf = strconv.AppendInt(w.buf, q1, 10)
	w.buf = append(w.buf, ' ')
	w.buf = strconv.AppendInt(w.buf, rec.Errors, 10)
	w.buf = append(w.buf, ' ')
	w.buf = strconv.AppendInt(w.buf, rec.SimErrors, 10)
	w.buf = append(w.buf, ' ')
	w.buf = strconv.AppendInt(w.buf, rec.StopCodons, 10)
	w.buf = append(w.buf, '\n')

	for _, d := range rec.Deltas {
		w.buf = strconv.AppendInt(w.buf, d, 10)
		w.buf = append(w.buf, '\n')
	}
	w.buf = append(w.buf, '0', '\n')
	_, err := w.bw.Write(w.buf)
	return err
}

// Flush flushes any buffered .delta data to the underlying writer.
func (w *Writer) Flush() error {
	return w.bw.Flush()
}

type groupHeader struct {
	refName   string
	queryName string
	refLen    int64
	queryLen  int64
}

func splitSpaceFields(line []byte, dst [][]byte) [][]byte {
	dst = dst[:0]
	i := 0
	for i < len(line) {
		for i < len(line) && (line[i] == ' ' || line[i] == '\t') {
			i++
		}
		if i >= len(line) {
			break
		}
		start := i
		for i < len(line) && line[i] != ' ' && line[i] != '\t' {
			i++
		}
		dst = append(dst, line[start:i])
	}
	return dst
}

func parseHeaderFiles(line []byte, scratch [][]byte) (string, string, [][]byte, error) {
	if len(line) == 0 || line[0] == '>' {
		return "", "", scratch, fmt.Errorf("%w: expected reference and query paths on line 1", ErrInvalidHeader)
	}
	fields := splitSpaceFields(line, scratch)
	if len(fields) != 2 {
		return "", "", fields, fmt.Errorf("%w: expected 2 file paths on line 1, got %d", ErrInvalidHeader, len(fields))
	}
	return string(fields[0]), string(fields[1]), fields, nil
}

func parseProgramLine(line []byte) (Program, error) {
	trimmed := bytes.TrimSpace(line)
	switch Program(trimmed) {
	case ProgramNUCMER:
		return ProgramNUCMER, nil
	case ProgramPROMER:
		return ProgramPROMER, nil
	default:
		return "", fmt.Errorf("%w: expected NUCMER or PROMER on line 2, got %q", ErrInvalidHeader, trimmed)
	}
}

func parseGroupHeader(line []byte, scratch [][]byte, intern *textstream.Interner) (groupHeader, [][]byte, error) {
	fields := splitSpaceFields(line[1:], scratch)
	if len(fields) != 4 {
		return groupHeader{}, fields, fmt.Errorf("%w: expected 4 fields after '>', got %d", ErrInvalidGroup, len(fields))
	}
	rLen, err := parseNonNegInt64(fields[2])
	if err != nil {
		return groupHeader{}, fields, fmt.Errorf("%w: ref length: %w", ErrInvalidGroup, err)
	}
	qLen, err := parseNonNegInt64(fields[3])
	if err != nil {
		return groupHeader{}, fields, fmt.Errorf("%w: query length: %w", ErrInvalidGroup, err)
	}
	if rLen <= 0 || qLen <= 0 {
		return groupHeader{}, fields, fmt.Errorf("%w: sequence lengths must be positive", ErrInvalidCoords)
	}
	var rName, qName string
	if intern != nil {
		rName = intern.Get(fields[0])
		qName = intern.Get(fields[1])
	} else {
		rName = string(fields[0])
		qName = string(fields[1])
	}
	return groupHeader{
		refName:   rName,
		queryName: qName,
		refLen:    rLen,
		queryLen:  qLen,
	}, fields, nil
}

func parseBlockHeader(line []byte, g groupHeader, prog Program, scratch [][]byte) (T, [][]byte, error) {
	fields := splitSpaceFields(line, scratch)
	if len(fields) < 7 {
		return T{}, fields, fmt.Errorf("%w: got %d", ErrTooFewFields, len(fields))
	}
	if len(fields) > 7 {
		return T{}, fields, fmt.Errorf("%w: expected 7 fields, got %d", ErrUnexpectedLine, len(fields))
	}
	var vals [7]int64
	for i := range 7 {
		v, err := parseNonNegInt64(fields[i])
		if err != nil {
			return T{}, fields, fmt.Errorf("field %d: %w", i+1, err)
		}
		vals[i] = v
	}
	rStart, rEnd, err := normalize1BasedPair(vals[0], vals[1], g.refLen)
	if err != nil {
		return T{}, fields, fmt.Errorf("reference: %w", err)
	}
	qStart, qEnd, err := normalize1BasedPair(vals[2], vals[3], g.queryLen)
	if err != nil {
		return T{}, fields, fmt.Errorf("query: %w", err)
	}
	strand := byte('+')
	if (vals[0] > vals[1]) != (vals[2] > vals[3]) {
		strand = '-'
	}
	return T{
		RefName:        g.refName,
		RefLength:      g.refLen,
		RefStart:       rStart,
		RefEnd:         rEnd,
		QueryName:      g.queryName,
		QueryLength:    g.queryLen,
		QueryStart:     qStart,
		QueryEnd:       qEnd,
		Strand:         strand,
		RefReversed:    vals[0] > vals[1],
		Errors:         vals[4],
		SimErrors:      vals[5],
		StopCodons:     vals[6],
		Program:        prog,
		hasIndelCounts: true,
	}, fields, nil
}

func normalize1BasedPair(a, b, maxLen int64) (start0, end0 int64, err error) {
	lo, hi := a, b
	if lo > hi {
		lo, hi = hi, lo
	}
	if lo < 1 || hi > maxLen {
		return 0, 0, fmt.Errorf("%w: [%d, %d] exceeds sequence length %d", ErrInvalidCoords, lo, hi, maxLen)
	}
	return lo - 1, hi, nil
}

func parseNonNegInt64(b []byte) (int64, error) {
	if len(b) == 0 {
		return 0, ErrEmptyField
	}
	var n int64
	for _, c := range b {
		if c < '0' || c > '9' {
			return 0, fmt.Errorf("%w: %q", ErrInvalidInt, b)
		}
		d := int64(c - '0')
		if n > (math.MaxInt64-d)/10 {
			return 0, fmt.Errorf("%w: %q", ErrIntOverflow, b)
		}
		n = n*10 + d
	}
	return n, nil
}

func parseSignedInt64(b []byte) (int64, error) {
	b = bytes.TrimSpace(b)
	if len(b) == 0 {
		return 0, ErrEmptyField
	}
	neg := false
	switch b[0] {
	case '-':
		neg = true
		b = b[1:]
	case '+':
		b = b[1:]
	}
	if len(b) == 0 {
		return 0, fmt.Errorf("%w: %q", ErrInvalidInt, b)
	}
	var n uint64
	limit := uint64(math.MaxInt64)
	if neg {
		limit = math.MaxInt64 + 1
	}
	for _, c := range b {
		if c < '0' || c > '9' {
			return 0, fmt.Errorf("%w: %q", ErrInvalidInt, b)
		}
		d := uint64(c - '0')
		if n > (limit-d)/10 {
			return 0, fmt.Errorf("%w: overflow", ErrIntOverflow)
		}
		n = n*10 + d
	}
	if neg {
		if n == math.MaxInt64+1 {
			return math.MinInt64, nil
		}
		return -int64(n), nil
	}
	return int64(n), nil
}

func finalizeBlockDeltas(rec *T, x, y int64, strict bool) error {
	if strict && rec.Program != ProgramPROMER {
		remR := (rec.RefEnd - rec.RefStart) - x
		remQ := (rec.QueryEnd - rec.QueryStart) - y
		if remR != remQ || remR < 0 {
			return fmt.Errorf("%w: ref remaining %d != query remaining %d", ErrInconsistentDelta, remR, remQ)
		}
	}
	if rec.Deltas != nil {
		rec.Deltas = slices.Clone(rec.Deltas)
	}
	return nil
}
