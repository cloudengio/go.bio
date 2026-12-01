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
	// FormatAuto detects the ANI format from the first non-comment line of
	// the input. Headered formats (skani, sourmash and BLAST/MUMmer tables
	// with a header) are detected reliably. Headerless 5-column tables are
	// ambiguous: a line whose 4th and 5th columns are integers that are both
	// at most 100 may be either fastANI fragment counts or BLAST/MUMmer
	// alignment fractions, and is rejected with ErrAmbiguousFormat; use an
	// explicit format for such input.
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

var formats = []Format{
	FormatAuto,
	FormatFastANI,
	FormatSkani,
	FormatBLAST,
	FormatMUMmer,
	FormatMash,
	FormatSourmash,
}

// Formats returns all supported formats, including FormatAuto, in a fixed
// order.
func Formats() []Format {
	return append([]Format(nil), formats...)
}

// ParseFormat parses a format name string. The empty string is treated as
// FormatAuto.
func ParseFormat(s string) (Format, error) {
	f := Format(strings.ToLower(strings.TrimSpace(s)))
	if f == "" {
		return FormatAuto, nil
	}
	for _, known := range formats {
		if f == known {
			return f, nil
		}
	}
	return "", fmt.Errorf("%w: %q", ErrUnknownFormat, s)
}

// Metrics is a set of flags recording which metrics a record actually
// carries. Formats such as Mash and sourmash do not report alignment
// fractions, and headered tables may contain NA values; such metrics are
// left at zero in T and are not set in T.Metrics.
type Metrics uint8

const (
	// MetricANI is set when T.ANI was reported (or, for Mash, derived from
	// the distance).
	MetricANI Metrics = 1 << iota
	// MetricAlignFractionQuery is set when T.AlignFractionQuery was reported.
	MetricAlignFractionQuery
	// MetricAlignFractionRef is set when T.AlignFractionRef was reported.
	MetricAlignFractionRef
	// MetricDistance is set when T.Distance was reported or derived from ANI.
	MetricDistance
	// MetricFragments is set when T.AlignedFragments and T.TotalFragments
	// were reported.
	MetricFragments
	// MetricPValue is set when T.PValue was reported.
	MetricPValue
	// MetricHashes is set when T.MatchingHashes and T.TotalHashes were
	// reported.
	MetricHashes
)

// Has reports whether all of the metrics in m are set.
func (m Metrics) Has(metrics Metrics) bool {
	return m&metrics == metrics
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
	Metrics            Metrics // The metrics present in this record
	// Raw is the unparsed input record without its line ending. It is set
	// only when the record was read with WithRawRecords(true).
	Raw string
}

// String formats the record as a tab-delimited summary line; see AppendText.
func (t T) String() string {
	b, _ := t.AppendText(make([]byte, 0, 128))
	return string(b)
}

// AppendText appends a normalized, tab-delimited summary of the record to b
// without a trailing newline, implementing encoding.TextAppender. The
// columns are always Query, Reference, ANI, AlignFractionQuery and
// AlignFractionRef, with missing metrics written as NA. This is not the
// record's original format; use Raw with WithRawRecords to reproduce the
// input.
func (t T) AppendText(b []byte) ([]byte, error) {
	b = append(b, t.Query...)
	b = append(b, '\t')
	b = append(b, t.Reference...)
	b = append(b, '\t')
	b = appendMetric(b, t.Metrics.Has(MetricANI), t.ANI, 4)
	b = append(b, '\t')
	b = appendMetric(b, t.Metrics.Has(MetricAlignFractionQuery), t.AlignFractionQuery, 2)
	b = append(b, '\t')
	b = appendMetric(b, t.Metrics.Has(MetricAlignFractionRef), t.AlignFractionRef, 2)
	return b, nil
}

func appendMetric(b []byte, ok bool, v float64, prec int) []byte {
	if !ok {
		return append(b, "NA"...)
	}
	return strconv.AppendFloat(b, v, 'f', prec, 64)
}
