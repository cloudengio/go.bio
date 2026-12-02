// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf

import (
	"bytes"
	"errors"
	"fmt"
	"math"
	"strconv"

	"cloudeng.io/bio/formats/internal/textstream"
)

// Sentinel errors returned (wrapped) by the PAF parsers. Use errors.Is to
// test for them.
var (
	ErrTooFewFields   = errors.New("fewer than 12 mandatory fields")
	ErrEmptyField     = errors.New("empty mandatory field")
	ErrInvalidStrand  = errors.New("invalid strand: expected '+' or '-'")
	ErrInvalidInt     = errors.New("invalid non-negative integer")
	ErrIntOverflow    = errors.New("integer overflow")
	ErrInvalidMapQ    = errors.New("mapping quality out of range [0, 255]")
	ErrInvalidCoords  = errors.New("invalid coordinates: require start <= end <= length")
	ErrInvalidTag     = errors.New("invalid optional tag format")
	ErrInvalidTagType = errors.New("invalid optional tag type")
	ErrUnexpectedType = errors.New("unexpected tag type")
)

// T represents a single record in a PAF (Pairwise mApping Format) file.
type T struct {
	QueryName            string
	QueryLength          int64
	QueryStart           int64
	QueryEnd             int64
	Strand               byte // '+' or '-'
	TargetName           string
	TargetLength         int64
	TargetStart          int64
	TargetEnd            int64
	ResidueMatches       int64
	AlignmentBlockLength int64
	MappingQuality       uint8
	Tags                 []Tag
}

// Tag represents an optional SAM-style typed tag (TAG:TYPE:VALUE) on a PAF
// record.
type Tag struct {
	Key   string
	Type  byte
	Value string
}

// String returns the tag formatted as TAG:TYPE:VALUE.
func (t Tag) String() string {
	return t.Key + ":" + string(t.Type) + ":" + t.Value
}

// Int parses the tag value as a signed 64-bit integer. It returns an error
// if the tag type is not 'i'.
func (t Tag) Int() (int64, error) {
	if t.Type != 'i' {
		return 0, fmt.Errorf("%w: got %q, want 'i'", ErrUnexpectedType, t.Type)
	}
	return strconv.ParseInt(t.Value, 10, 64)
}

// Float parses the tag value as a 64-bit floating-point number. It returns an
// error if the tag type is not 'f'.
func (t Tag) Float() (float64, error) {
	if t.Type != 'f' {
		return 0, fmt.Errorf("%w: got %q, want 'f'", ErrUnexpectedType, t.Type)
	}
	return strconv.ParseFloat(t.Value, 64)
}

// Char returns the tag value as a single printable byte. It returns an error
// if the tag type is not 'A' or the value is not a single byte.
func (t Tag) Char() (byte, error) {
	if t.Type != 'A' {
		return 0, fmt.Errorf("%w: got %q, want 'A'", ErrUnexpectedType, t.Type)
	}
	if len(t.Value) != 1 {
		return 0, fmt.Errorf("%w: expected single character for 'A' tag", ErrInvalidTag)
	}
	return t.Value[0], nil
}

// Tag returns the first optional tag with the given key, if present.
func (t T) Tag(key string) (Tag, bool) {
	for _, tag := range t.Tags {
		if tag.Key == key {
			return tag, true
		}
	}
	return Tag{}, false
}

// Identity returns the alignment identity, ResidueMatches /
// AlignmentBlockLength, or 0 if AlignmentBlockLength is 0.
func (t T) Identity() float64 {
	if t.AlignmentBlockLength <= 0 {
		return 0
	}
	return float64(t.ResidueMatches) / float64(t.AlignmentBlockLength)
}

// QueryCoverage returns the fraction of the query covered by the alignment,
// (QueryEnd - QueryStart) / QueryLength, or 0 if QueryLength is 0.
func (t T) QueryCoverage() float64 {
	if t.QueryLength <= 0 {
		return 0
	}
	return float64(t.QueryEnd-t.QueryStart) / float64(t.QueryLength)
}

// String formats the record as a tab-delimited PAF line without a trailing
// newline.
func (t T) String() string {
	b, _ := t.AppendText(make([]byte, 0, 128))
	return string(b)
}

// AppendText appends the tab-delimited PAF representation of the record to b
// without a trailing newline, implementing encoding.TextAppender.
func (t T) AppendText(b []byte) ([]byte, error) {
	b = append(b, t.QueryName...)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.QueryLength, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.QueryStart, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.QueryEnd, 10)
	b = append(b, '\t', t.Strand, '\t')
	b = append(b, t.TargetName...)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.TargetLength, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.TargetStart, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.TargetEnd, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.ResidueMatches, 10)
	b = append(b, '\t')
	b = strconv.AppendInt(b, t.AlignmentBlockLength, 10)
	b = append(b, '\t')
	b = strconv.AppendUint(b, uint64(t.MappingQuality), 10)
	for _, tag := range t.Tags {
		b = append(b, '\t')
		b = append(b, tag.Key...)
		b = append(b, ':', tag.Type, ':')
		b = append(b, tag.Value...)
	}
	return b, nil
}

// ParseLine parses a single PAF line (with or without a trailing \n or \r\n).
func ParseLine(line []byte) (T, error) {
	line = textstream.TrimLineEnding(line)
	return parseLine(line, nil, false, false, nil)
}

// Parse parses a single PAF line string (with or without a trailing \n or \r\n).
func Parse(line string) (T, error) {
	return ParseLine([]byte(line))
}

func nextField(b []byte) (field, rest []byte, hasMore bool) {
	return bytes.Cut(b, []byte{'\t'})
}

func parseNonNegInt64(b []byte) (int64, error) {
	if len(b) == 0 {
		return 0, ErrInvalidInt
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

func nextNameField(b []byte, label string, in *textstream.Interner) (string, []byte, error) {
	f, rest, more := nextField(b)
	if !more {
		return "", nil, ErrTooFewFields
	}
	if len(f) == 0 {
		return "", nil, fmt.Errorf("%w: %s", ErrEmptyField, label)
	}
	return in.Get(f), rest, nil
}

func nextStrandField(b []byte) (byte, []byte, error) {
	f, rest, more := nextField(b)
	if !more {
		return 0, nil, ErrTooFewFields
	}
	if len(f) != 1 || (f[0] != '+' && f[0] != '-') {
		return 0, nil, fmt.Errorf("%w: %q", ErrInvalidStrand, f)
	}
	return f[0], rest, nil
}

func parseLine(line []byte, in *textstream.Interner, skipTags, filterTags bool, tagKeys [][2]byte) (T, error) {
	var rec T
	var err error
	rest := line

	if rec.QueryName, rest, err = nextNameField(rest, "query name", in); err != nil {
		return T{}, err
	}
	if rec.QueryLength, rec.QueryStart, rec.QueryEnd, rest, err = nextCoordFields(rest, "query"); err != nil {
		return T{}, err
	}
	if rec.Strand, rest, err = nextStrandField(rest); err != nil {
		return T{}, err
	}
	if rec.TargetName, rest, err = nextNameField(rest, "target name", in); err != nil {
		return T{}, err
	}
	if rec.TargetLength, rec.TargetStart, rec.TargetEnd, rest, err = nextCoordFields(rest, "target"); err != nil {
		return T{}, err
	}
	if rec.ResidueMatches, rest, err = nextIntField(rest); err != nil {
		return T{}, err
	}
	if rec.AlignmentBlockLength, rest, err = nextIntField(rest); err != nil {
		return T{}, err
	}

	f, rest, more := nextField(rest)
	mapQ, err := parseNonNegInt64(f)
	if err != nil {
		return T{}, err
	}
	if mapQ > 255 {
		return T{}, fmt.Errorf("%w: %d", ErrInvalidMapQ, mapQ)
	}
	rec.MappingQuality = uint8(mapQ)

	if more && !skipTags {
		rec.Tags, err = parseTags(rest, in, filterTags, tagKeys)
		if err != nil {
			return T{}, err
		}
	}
	return rec, nil
}

// nextCoordFields parses a length, start, end triple and verifies that
// start <= end <= length.
func nextCoordFields(b []byte, label string) (length, start, end int64, rest []byte, err error) {
	if length, b, err = nextIntField(b); err != nil {
		return 0, 0, 0, nil, err
	}
	if start, b, err = nextIntField(b); err != nil {
		return 0, 0, 0, nil, err
	}
	if end, b, err = nextIntField(b); err != nil {
		return 0, 0, 0, nil, err
	}
	if start > end || end > length {
		return 0, 0, 0, nil, fmt.Errorf("%w: %s length=%d start=%d end=%d", ErrInvalidCoords, label, length, start, end)
	}
	return length, start, end, b, nil
}

func nextIntField(b []byte) (int64, []byte, error) {
	f, rest, more := nextField(b)
	if !more {
		return 0, nil, ErrTooFewFields
	}
	v, err := parseNonNegInt64(f)
	if err != nil {
		return 0, nil, err
	}
	return v, rest, nil
}

// parseTags parses the optional tags. Empty fields, such as those produced
// by a trailing tab, are ignored.
func parseTags(rest []byte, in *textstream.Interner, filterTags bool, tagKeys [][2]byte) ([]Tag, error) {
	var tags []Tag
	for {
		f, next, more := nextField(rest)
		if len(f) > 0 {
			tag, keep, err := parseTagFiltered(f, in, filterTags, tagKeys)
			if err != nil {
				return nil, err
			}
			if keep {
				if tags == nil {
					tags = make([]Tag, 0, initTagCap(rest, filterTags, tagKeys))
				}
				tags = append(tags, tag)
			}
		}
		if !more {
			return tags, nil
		}
		rest = next
	}
}

func initTagCap(rest []byte, filterTags bool, tagKeys [][2]byte) int {
	if filterTags {
		return max(len(tagKeys), 1)
	}
	return bytes.Count(rest, []byte{'\t'}) + 1
}

func matchTagKey(f []byte, tagKeys [][2]byte) bool {
	for _, k := range tagKeys {
		if f[0] == k[0] && f[1] == k[1] {
			return true
		}
	}
	return false
}

func isAlpha(c byte) bool { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') }

func isAlnum(c byte) bool { return isAlpha(c) || (c >= '0' && c <= '9') }

func parseTagFiltered(f []byte, in *textstream.Interner, filterTags bool, tagKeys [][2]byte) (Tag, bool, error) {
	if len(f) < 5 || f[2] != ':' || f[4] != ':' || !isAlpha(f[0]) || !isAlnum(f[1]) {
		return Tag{}, false, fmt.Errorf("%w: %q", ErrInvalidTag, f)
	}
	if err := validateTagValue(f); err != nil {
		return Tag{}, false, err
	}
	if filterTags && !matchTagKey(f, tagKeys) {
		return Tag{}, false, nil
	}
	return Tag{
		Key:   in.Get(f[:2]),
		Type:  f[3],
		Value: string(f[5:]),
	}, true, nil
}

func validateTagValue(f []byte) error {
	switch f[3] {
	case 'A':
		if len(f) != 6 {
			return fmt.Errorf("%w: expected single character for 'A' tag: %q", ErrInvalidTag, f)
		}
	case 'i', 'f', 'Z', 'H', 'B':
	default:
		return fmt.Errorf("%w: %q", ErrInvalidTagType, f[3])
	}
	return nil
}
