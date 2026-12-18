// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package delta

import (
	"context"
	"fmt"
	"io"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/cmdutil/boolexpr"
)

// Stats holds summary statistics aggregated over a dataset of MUMmer .delta
// alignment blocks. All fields are accumulated in O(1) memory.
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`

	Forward int64 `json:"forward"`
	Reverse int64 `json:"reverse"`

	NucmerRecords int64 `json:"nucmer_records"`
	PromerRecords int64 `json:"promer_records"`

	MinRefLength              int64 `json:"min_ref_length"`
	MaxRefLength              int64 `json:"max_ref_length"`
	TotalRefLength            int64 `json:"total_ref_length"`
	MinQueryLength            int64 `json:"min_query_length"`
	MaxQueryLength            int64 `json:"max_query_length"`
	TotalQueryLength          int64 `json:"total_query_length"`
	TotalAlignedRefBases      int64 `json:"total_aligned_ref_bases"`
	TotalAlignedQueryBases    int64 `json:"total_aligned_query_bases"`
	TotalResidueMatches       int64 `json:"total_residue_matches"`
	TotalAlignmentBlockLength int64 `json:"total_alignment_block_length"`
	TotalErrors               int64 `json:"total_errors"`
	TotalSimErrors            int64 `json:"total_sim_errors"`
	TotalStopCodons           int64 `json:"total_stop_codons"`
	MinAlignmentLength        int64 `json:"min_alignment_length"`
	MaxAlignmentLength        int64 `json:"max_alignment_length"`
	ZeroLengthAlignments      int64 `json:"zero_length_alignments"`

	MinIdentity float64 `json:"min_identity"`
	MaxIdentity float64 `json:"max_identity"`
}

// Add incorporates rec into the statistics.
func (s *Stats) Add(rec T) {
	first := s.Records == 0
	s.Records++

	switch rec.Strand {
	case '+':
		s.Forward++
	case '-':
		s.Reverse++
	}
	switch rec.Program {
	case ProgramPROMER:
		s.PromerRecords++
	default:
		s.NucmerRecords++
	}

	s.TotalRefLength += rec.RefLength
	s.TotalQueryLength += rec.QueryLength
	s.TotalAlignedRefBases += rec.RefEnd - rec.RefStart
	s.TotalAlignedQueryBases += rec.QueryEnd - rec.QueryStart
	s.TotalErrors += rec.Errors
	s.TotalSimErrors += rec.SimErrors
	s.TotalStopCodons += rec.StopCodons

	blen := rec.AlignmentBlockLength()
	matches := rec.ResidueMatches()
	s.TotalResidueMatches += matches
	s.TotalAlignmentBlockLength += blen

	if first {
		s.MinRefLength = rec.RefLength
		s.MaxRefLength = rec.RefLength
		s.MinQueryLength = rec.QueryLength
		s.MaxQueryLength = rec.QueryLength
		s.MinAlignmentLength = blen
		s.MaxAlignmentLength = blen
	} else {
		s.MinRefLength = min(s.MinRefLength, rec.RefLength)
		s.MaxRefLength = max(s.MaxRefLength, rec.RefLength)
		s.MinQueryLength = min(s.MinQueryLength, rec.QueryLength)
		s.MaxQueryLength = max(s.MaxQueryLength, rec.QueryLength)
		s.MinAlignmentLength = min(s.MinAlignmentLength, blen)
		s.MaxAlignmentLength = max(s.MaxAlignmentLength, blen)
	}

	if blen == 0 {
		s.ZeroLengthAlignments++
		return
	}
	id := float64(matches) / float64(blen)
	nonZero := s.Records - s.ZeroLengthAlignments
	if nonZero == 1 {
		s.MinIdentity = id
		s.MaxIdentity = id
		return
	}
	s.MinIdentity = min(s.MinIdentity, id)
	s.MaxIdentity = max(s.MaxIdentity, id)
}

// MeanRefLength returns the mean RefLength across included records, or 0.
func (s *Stats) MeanRefLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalRefLength) / float64(s.Records)
}

// MeanQueryLength returns the mean QueryLength across included records, or 0.
func (s *Stats) MeanQueryLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalQueryLength) / float64(s.Records)
}

// MeanAlignmentLength returns the mean alignment block length, or 0.
func (s *Stats) MeanAlignmentLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalAlignmentBlockLength) / float64(s.Records)
}

// MeanIdentity returns the aggregate alignment identity, or 0 if
// TotalAlignmentBlockLength is 0.
func (s *Stats) MeanIdentity() float64 {
	if s.TotalAlignmentBlockLength == 0 {
		return 0
	}
	return float64(s.TotalResidueMatches) / float64(s.TotalAlignmentBlockLength)
}

// String returns a human-readable summary of the statistics.
func (s *Stats) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "records: %d", s.Records)
	if s.FilteredOut > 0 {
		fmt.Fprintf(&sb, " (filtered out: %d)", s.FilteredOut)
	}
	fmt.Fprintf(&sb, "\nstrand: +%d / -%d", s.Forward, s.Reverse)
	if s.NucmerRecords > 0 || s.PromerRecords > 0 {
		fmt.Fprintf(&sb, "\nprogram: nucmer=%d promer=%d", s.NucmerRecords, s.PromerRecords)
	}
	fmt.Fprintf(&sb, "\nref_len: min=%d max=%d mean=%.1f", s.MinRefLength, s.MaxRefLength, s.MeanRefLength())
	fmt.Fprintf(&sb, "\nquery_len: min=%d max=%d mean=%.1f", s.MinQueryLength, s.MaxQueryLength, s.MeanQueryLength())
	fmt.Fprintf(&sb, "\nalign_len: min=%d max=%d mean=%.1f total=%d", s.MinAlignmentLength, s.MaxAlignmentLength, s.MeanAlignmentLength(), s.TotalAlignmentBlockLength)
	fmt.Fprintf(&sb, "\nidentity: min=%.4f max=%.4f mean=%.4f", s.MinIdentity, s.MaxIdentity, s.MeanIdentity())
	fmt.Fprintf(&sb, "\nerrors: total=%d sim_errors=%d stop_codons=%d", s.TotalErrors, s.TotalSimErrors, s.TotalStopCodons)
	return sb.String()
}

// StatsOption configures [ComputeStats] and [ScanStats].
type StatsOption func(*streamutil.StatsOptions[Option])

// WithFilter applies expr to each record before including it in statistics.
func WithFilter(expr boolexpr.T) StatsOption {
	return func(o *streamutil.StatsOptions[Option]) { o.SetFilter(expr) }
}

// WithFilterExpr parses expr using [ParseFilter] and applies it before
// computing statistics.
func WithFilterExpr(expr string) StatsOption {
	return func(o *streamutil.StatsOptions[Option]) { o.SetFilterExpr(expr) }
}

// WithDeltaOptions passes additional [Option] values to [NewScanner] when
// invoked by [ComputeStats].
func WithDeltaOptions(opts ...Option) StatsOption {
	return func(o *streamutil.StatsOptions[Option]) { o.AddFormatOptions(opts...) }
}

// ComputeStats streams delta records from r and computes dataset statistics,
// optionally filtering records before aggregation.
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error) {
	o, err := streamutil.ResolveStatsOptions(opts, ParseFilter)
	if err != nil {
		return Stats{}, err
	}
	formatOpts := append([]Option{WithSkipDeltas(true)}, o.FormatOpts...)
	sc := NewScanner(r, formatOpts...)
	defer func() { _ = sc.Close() }()
	return scanStats(ctx, sc, o.Filter())
}

// ScanStats consumes records from sc and computes dataset statistics,
// optionally filtering records before aggregation.
func ScanStats(ctx context.Context, sc *stream.Scanner[T], opts ...StatsOption) (Stats, error) {
	o, err := streamutil.ResolveStatsOptions(opts, ParseFilter)
	if err != nil {
		return Stats{}, err
	}
	return scanStats(ctx, sc, o.Filter())
}

func scanStats(ctx context.Context, sc *stream.Scanner[T], expr boolexpr.T) (Stats, error) {
	var s Stats
	filteredOut, err := streamutil.ScanFiltered(ctx, sc, expr, s.Add)
	s.FilteredOut = filteredOut
	return s, err
}
