// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf

import (
	"context"
	"fmt"
	"io"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/cmdutil/boolexpr"
)

// Stats holds summary statistics aggregated over a dataset of PAF records.
// All fields are accumulated in O(1) memory so Stats can be computed over
// arbitrarily large PAF files.
//
// A MappingQuality of 255 denotes a missing value: such records are counted
// in MapQMissing and MapQHistogram[255] but are excluded from TotalMapQ,
// MinMapQ, MaxMapQ, the MAPQ mean and median, and the CountMapQ* methods.
// Records with an AlignmentBlockLength of 0 are counted in
// ZeroLengthAlignments and excluded from MinIdentity and MaxIdentity.
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`

	Forward int64 `json:"forward"`
	Reverse int64 `json:"reverse"`

	// Alignment types as reported by the minimap2 tp:A tag.
	Primary   int64 `json:"primary"`   // tp:A:P
	Secondary int64 `json:"secondary"` // tp:A:S
	Inversion int64 `json:"inversion"` // tp:A:I or tp:A:i

	MinQueryLength            int64 `json:"min_query_length"`
	MaxQueryLength            int64 `json:"max_query_length"`
	TotalQueryLength          int64 `json:"total_query_length"`
	TotalAlignedQueryBases    int64 `json:"total_aligned_query_bases"`
	TotalAlignedTargetBases   int64 `json:"total_aligned_target_bases"`
	TotalResidueMatches       int64 `json:"total_residue_matches"`
	TotalAlignmentBlockLength int64 `json:"total_alignment_block_length"`
	MinAlignmentLength        int64 `json:"min_alignment_length"`
	MaxAlignmentLength        int64 `json:"max_alignment_length"`
	ZeroLengthAlignments      int64 `json:"zero_length_alignments"`

	MinIdentity float64 `json:"min_identity"`
	MaxIdentity float64 `json:"max_identity"`

	MinMapQ       uint8      `json:"min_mapq"`
	MaxMapQ       uint8      `json:"max_mapq"`
	TotalMapQ     int64      `json:"total_mapq"`
	MapQMissing   int64      `json:"mapq_missing"`
	MapQHistogram [256]int64 `json:"mapq_histogram"`
}

const mapQMissing = 255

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

	s.addAlignmentType(rec)
	s.addLengths(rec, first)
	s.addMapQ(rec)
}

func (s *Stats) addAlignmentType(rec T) {
	tag, ok := rec.Tag("tp")
	if !ok {
		return
	}
	switch tag.Value {
	case "P":
		s.Primary++
	case "S":
		s.Secondary++
	case "I", "i":
		s.Inversion++
	}
}

func (s *Stats) addLengths(rec T, first bool) {
	s.TotalQueryLength += rec.QueryLength
	s.TotalAlignedQueryBases += rec.QueryEnd - rec.QueryStart
	s.TotalAlignedTargetBases += rec.TargetEnd - rec.TargetStart
	s.TotalResidueMatches += rec.ResidueMatches
	s.TotalAlignmentBlockLength += rec.AlignmentBlockLength

	if first {
		s.MinQueryLength = rec.QueryLength
		s.MaxQueryLength = rec.QueryLength
		s.MinAlignmentLength = rec.AlignmentBlockLength
		s.MaxAlignmentLength = rec.AlignmentBlockLength
	} else {
		s.MinQueryLength = min(s.MinQueryLength, rec.QueryLength)
		s.MaxQueryLength = max(s.MaxQueryLength, rec.QueryLength)
		s.MinAlignmentLength = min(s.MinAlignmentLength, rec.AlignmentBlockLength)
		s.MaxAlignmentLength = max(s.MaxAlignmentLength, rec.AlignmentBlockLength)
	}

	if rec.AlignmentBlockLength <= 0 {
		s.ZeroLengthAlignments++
		return
	}
	id := rec.Identity()
	if s.identityRecords() == 1 {
		s.MinIdentity, s.MaxIdentity = id, id
		return
	}
	s.MinIdentity = min(s.MinIdentity, id)
	s.MaxIdentity = max(s.MaxIdentity, id)
}

func (s *Stats) addMapQ(rec T) {
	q := rec.MappingQuality
	s.MapQHistogram[q]++
	if q == mapQMissing {
		s.MapQMissing++
		return
	}
	s.TotalMapQ += int64(q)
	if s.MapQRecords() == 1 {
		s.MinMapQ, s.MaxMapQ = q, q
		return
	}
	s.MinMapQ = min(s.MinMapQ, q)
	s.MaxMapQ = max(s.MaxMapQ, q)
}

// MapQRecords returns the number of included records with a MappingQuality
// other than 255 (missing).
func (s *Stats) MapQRecords() int64 {
	return s.Records - s.MapQMissing
}

// identityRecords returns the number of included records with a non-zero
// AlignmentBlockLength.
func (s *Stats) identityRecords() int64 {
	return s.Records - s.ZeroLengthAlignments
}

// Merge combines the statistics from other into s.
func (s *Stats) Merge(other *Stats) {
	if other == nil {
		return
	}
	s.FilteredOut += other.FilteredOut
	if other.Records == 0 {
		return
	}
	sEmpty, sNoMapQ, sNoIdentity := s.Records == 0, s.MapQRecords() == 0, s.identityRecords() == 0
	oNoMapQ, oNoIdentity := other.MapQRecords() == 0, other.identityRecords() == 0

	s.Records += other.Records
	s.Forward += other.Forward
	s.Reverse += other.Reverse
	s.Primary += other.Primary
	s.Secondary += other.Secondary
	s.Inversion += other.Inversion

	s.TotalQueryLength += other.TotalQueryLength
	s.TotalAlignedQueryBases += other.TotalAlignedQueryBases
	s.TotalAlignedTargetBases += other.TotalAlignedTargetBases
	s.TotalResidueMatches += other.TotalResidueMatches
	s.TotalAlignmentBlockLength += other.TotalAlignmentBlockLength
	s.ZeroLengthAlignments += other.ZeroLengthAlignments
	s.TotalMapQ += other.TotalMapQ
	s.MapQMissing += other.MapQMissing
	for i := range s.MapQHistogram {
		s.MapQHistogram[i] += other.MapQHistogram[i]
	}

	if sEmpty {
		s.MinQueryLength, s.MaxQueryLength = other.MinQueryLength, other.MaxQueryLength
		s.MinAlignmentLength, s.MaxAlignmentLength = other.MinAlignmentLength, other.MaxAlignmentLength
	} else {
		s.MinQueryLength = min(s.MinQueryLength, other.MinQueryLength)
		s.MaxQueryLength = max(s.MaxQueryLength, other.MaxQueryLength)
		s.MinAlignmentLength = min(s.MinAlignmentLength, other.MinAlignmentLength)
		s.MaxAlignmentLength = max(s.MaxAlignmentLength, other.MaxAlignmentLength)
	}

	switch {
	case oNoIdentity:
	case sNoIdentity:
		s.MinIdentity, s.MaxIdentity = other.MinIdentity, other.MaxIdentity
	default:
		s.MinIdentity = min(s.MinIdentity, other.MinIdentity)
		s.MaxIdentity = max(s.MaxIdentity, other.MaxIdentity)
	}

	switch {
	case oNoMapQ:
	case sNoMapQ:
		s.MinMapQ, s.MaxMapQ = other.MinMapQ, other.MaxMapQ
	default:
		s.MinMapQ = min(s.MinMapQ, other.MinMapQ)
		s.MaxMapQ = max(s.MaxMapQ, other.MaxMapQ)
	}
}

// MeanMapQ returns the arithmetic mean of MappingQuality across included
// records whose MAPQ is not missing (255), or 0 if there are none.
func (s *Stats) MeanMapQ() float64 {
	n := s.MapQRecords()
	if n == 0 {
		return 0
	}
	return float64(s.TotalMapQ) / float64(n)
}

// MedianMapQ returns the (lower) median MappingQuality across included
// records whose MAPQ is not missing (255), or 0 if there are none.
func (s *Stats) MedianMapQ() uint8 {
	n := s.MapQRecords()
	if n == 0 {
		return 0
	}
	target := (n + 1) / 2
	var cum int64
	for q := range mapQMissing {
		cum += s.MapQHistogram[q]
		if cum >= target {
			return uint8(q)
		}
	}
	return 0
}

// MeanAlignmentLength returns the mean AlignmentBlockLength across all
// included records, or 0 if no records were included.
func (s *Stats) MeanAlignmentLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalAlignmentBlockLength) / float64(s.Records)
}

// MeanQueryLength returns the mean QueryLength across all included records,
// or 0 if no records were included.
func (s *Stats) MeanQueryLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalQueryLength) / float64(s.Records)
}

// MeanIdentity returns the aggregate alignment identity
// (TotalResidueMatches / TotalAlignmentBlockLength), or 0 if
// TotalAlignmentBlockLength is 0.
func (s *Stats) MeanIdentity() float64 {
	if s.TotalAlignmentBlockLength == 0 {
		return 0
	}
	return float64(s.TotalResidueMatches) / float64(s.TotalAlignmentBlockLength)
}

// CountMapQAtLeast returns the number of included records with
// minQ <= MappingQuality < 255; records with a missing MAPQ are excluded.
func (s *Stats) CountMapQAtLeast(minQ uint8) int64 {
	return s.CountMapQBetween(minQ, mapQMissing-1)
}

// CountMapQBelow returns the number of included records with
// MappingQuality < maxQ; records with a missing MAPQ are excluded.
func (s *Stats) CountMapQBelow(maxQ uint8) int64 {
	if maxQ == 0 {
		return 0
	}
	return s.CountMapQBetween(0, maxQ-1)
}

// CountMapQBetween returns the number of included records with
// minQ <= MappingQuality <= maxQ; records with a missing MAPQ are excluded.
func (s *Stats) CountMapQBetween(minQ, maxQ uint8) int64 {
	maxQ = min(maxQ, mapQMissing-1)
	if minQ > maxQ {
		return 0
	}
	var total int64
	for q := int(minQ); q <= int(maxQ); q++ {
		total += s.MapQHistogram[q]
	}
	return total
}

// String returns a human-readable summary of the statistics.
func (s *Stats) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "records: %d", s.Records)
	if s.FilteredOut > 0 {
		fmt.Fprintf(&sb, " (filtered out: %d)", s.FilteredOut)
	}
	fmt.Fprintf(&sb, "\nstrand: +%d / -%d", s.Forward, s.Reverse)
	if s.Primary > 0 || s.Secondary > 0 || s.Inversion > 0 {
		fmt.Fprintf(&sb, "\ntype: primary=%d secondary=%d inversion=%d", s.Primary, s.Secondary, s.Inversion)
	}
	fmt.Fprintf(&sb, "\nquery_len: min=%d max=%d mean=%.1f", s.MinQueryLength, s.MaxQueryLength, s.MeanQueryLength())
	fmt.Fprintf(&sb, "\nalign_len: min=%d max=%d mean=%.1f total=%d", s.MinAlignmentLength, s.MaxAlignmentLength, s.MeanAlignmentLength(), s.TotalAlignmentBlockLength)
	fmt.Fprintf(&sb, "\nidentity: min=%.4f max=%.4f mean=%.4f", s.MinIdentity, s.MaxIdentity, s.MeanIdentity())
	fmt.Fprintf(&sb, "\nmapq: min=%d max=%d median=%d mean=%.1f missing=%d", s.MinMapQ, s.MaxMapQ, s.MedianMapQ(), s.MeanMapQ(), s.MapQMissing)
	return sb.String()
}

type statsOptions struct {
	hasFilter  bool
	filter     boolexpr.T
	filterExpr string
	hasExprStr bool
	pafOpts    []Option
}

// StatsOption configures [ComputeStats] and [ScanStats].
type StatsOption func(*statsOptions)

// WithFilter applies expr to each record before including it in the statistics.
// An empty expression (expr.IsEmpty()) is treated as no filter.
func WithFilter(expr boolexpr.T) StatsOption {
	return func(o *statsOptions) {
		o.hasFilter = !expr.IsEmpty()
		o.filter = expr
		o.hasExprStr = false
	}
}

// WithFilterExpr parses expr using [ParseFilter] and applies it to each record
// before including it in the statistics. An empty or whitespace-only string is
// treated as no filter.
func WithFilterExpr(expr string) StatsOption {
	return func(o *statsOptions) {
		o.hasExprStr = true
		o.filterExpr = expr
	}
}

// WithPAFOptions passes additional [Option] values to [NewScanner] when
// invoked by [ComputeStats].
func WithPAFOptions(opts ...Option) StatsOption {
	return func(o *statsOptions) {
		o.pafOpts = append(o.pafOpts, opts...)
	}
}

func resolveStatsOptions(opts []StatsOption) (statsOptions, error) {
	var o statsOptions
	for _, fn := range opts {
		fn(&o)
	}
	if o.hasExprStr {
		expr, err := ParseFilter(o.filterExpr)
		if err != nil {
			return statsOptions{}, err
		}
		o.filter = expr
		o.hasFilter = !expr.IsEmpty()
	}
	return o, nil
}

// ComputeStats streams PAF records from r and computes dataset statistics,
// optionally filtering records before aggregation.
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error) {
	o, err := resolveStatsOptions(opts)
	if err != nil {
		return Stats{}, err
	}
	sc := NewScanner(r, o.pafOpts...)
	defer func() { _ = sc.Close() }()
	return scanStats(ctx, sc, o)
}

// ScanStats consumes records from sc and computes dataset statistics,
// optionally filtering records before aggregation.
func ScanStats(ctx context.Context, sc *stream.Scanner[T], opts ...StatsOption) (Stats, error) {
	o, err := resolveStatsOptions(opts)
	if err != nil {
		return Stats{}, err
	}
	return scanStats(ctx, sc, o)
}

func scanStats(ctx context.Context, sc *stream.Scanner[T], o statsOptions) (Stats, error) {
	var s Stats
	// rec is declared outside the loop so that passing &rec to Eval
	// allocates once rather than once per record.
	var rec T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if o.hasFilter && !o.filter.Eval(&rec) {
			s.FilteredOut++
			continue
		}
		s.Add(rec)
	}
	if err := sc.Err(); err != nil {
		return s, err
	}
	return s, nil
}
