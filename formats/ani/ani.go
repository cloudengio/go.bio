// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"fmt"
	"strconv"
	"strings"
)

// Format identifies the ANI tool/file format.
type Format string

const (
	// FormatAuto automatically detects the ANI format from the input.
	FormatAuto Format = "auto"
	// FormatFastANI is the 5-column tab-delimited output of fastANI.
	FormatFastANI Format = "fastani"
	// FormatSkani is the headered tab-delimited output of skani.
	FormatSkani Format = "skani"
	// FormatBLAST is a headered or positional tab-delimited BLAST-based ANI table.
	FormatBLAST Format = "blast"
	// FormatMUMmer is a headered or positional tab-delimited MUMmer-based ANI table.
	FormatMUMmer Format = "mummer"
	// FormatMash is the 5-column tab-delimited output of mash dist.
	FormatMash Format = "mash"
	// FormatSourmash is the CSV output of sourmash search/gather.
	FormatSourmash Format = "sourmash"
)

// ParseFormat parses a format name string.
func ParseFormat(s string) (Format, error) {
	switch Format(strings.ToLower(strings.TrimSpace(s))) {
	case "", FormatAuto:
		return FormatAuto, nil
	case FormatFastANI:
		return FormatFastANI, nil
	case FormatSkani:
		return FormatSkani, nil
	case FormatBLAST:
		return FormatBLAST, nil
	case FormatMUMmer:
		return FormatMUMmer, nil
	case FormatMash:
		return FormatMash, nil
	case FormatSourmash:
		return FormatSourmash, nil
	default:
		return "", fmt.Errorf("ani: unknown format %q", s)
	}
}

// T represents a single pairwise ANI comparison record.
type T struct {
	Format             Format
	Query              string
	Reference          string
	ANI                float64 // Normalized percentage in [0, 100]
	AlignFractionQuery float64 // Percentage in [0, 100] if available
	AlignFractionRef   float64 // Percentage in [0, 100] if available
	AlignedFragments   int64   // FastANI aligned fragments
	TotalFragments     int64   // FastANI total query fragments
	Distance           float64 // Mash distance (or 1 - ANI/100)
	PValue             float64 // Mash p-value
	MatchingHashes     int64   // Mash matching hashes
	TotalHashes        int64   // Mash total hashes
	QueryName          string  // Optional display/sequence name (e.g. skani Query_name)
	RefName            string  // Optional display/sequence name (e.g. skani Ref_name)
}

// String formats the record as a tab-delimited summary line (Query, Reference,
// ANI, AlignFractionQuery, AlignFractionRef) without a trailing newline.
func (t T) String() string {
	b, _ := t.AppendText(make([]byte, 0, 128))
	return string(b)
}

// AppendText appends a tab-delimited representation of the record to b,
// implementing encoding.TextAppender.
func (t T) AppendText(b []byte) ([]byte, error) {
	b = append(b, t.Query...)
	b = append(b, '\t')
	b = append(b, t.Reference...)
	b = append(b, '\t')
	b = strconv.AppendFloat(b, t.ANI, 'f', 4, 64)
	if t.AlignFractionQuery > 0 || t.AlignFractionRef > 0 {
		b = append(b, '\t')
		b = strconv.AppendFloat(b, t.AlignFractionQuery, 'f', 2, 64)
		b = append(b, '\t')
		b = strconv.AppendFloat(b, t.AlignFractionRef, 'f', 2, 64)
	}
	return b, nil
}
