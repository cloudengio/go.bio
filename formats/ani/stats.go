// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"context"
	"fmt"
	"io"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/cmdutil/boolexpr"
)

// Stats holds summary statistics aggregated over a dataset of ANI records in
// O(1) memory.
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`
	SelfMatches int64 `json:"self_matches"`

	MinANI   float64 `json:"min_ani"`
	MaxANI   float64 `json:"max_ani"`
	TotalANI float64 `json:"total_ani"`

	MinAlignFractionQuery   float64 `json:"min_align_fraction_query"`
	MaxAlignFractionQuery   float64 `json:"max_align_fraction_query"`
	TotalAlignFractionQuery float64 `json:"total_align_fraction_query"`

	MinAlignFractionRef   float64 `json:"min_align_fraction_ref"`
	MaxAlignFractionRef   float64 `json:"max_align_fraction_ref"`
	TotalAlignFractionRef float64 `json:"total_align_fraction_ref"`

	MinDistance   float64 `json:"min_distance"`
	MaxDistance   float64 `json:"max_distance"`
	TotalDistance float64 `json:"total_distance"`
}

// Add incorporates rec into the statistics.
func (s *Stats) Add(rec T) {
	first := s.Records == 0
	s.Records++
	if rec.Query == rec.Reference {
		s.SelfMatches++
	}

	s.TotalANI += rec.ANI
	s.TotalAlignFractionQuery += rec.AlignFractionQuery
	s.TotalAlignFractionRef += rec.AlignFractionRef
	s.TotalDistance += rec.Distance

	if first {
		s.MinANI = rec.ANI
		s.MaxANI = rec.ANI
		s.MinAlignFractionQuery = rec.AlignFractionQuery
		s.MaxAlignFractionQuery = rec.AlignFractionQuery
		s.MinAlignFractionRef = rec.AlignFractionRef
		s.MaxAlignFractionRef = rec.AlignFractionRef
		s.MinDistance = rec.Distance
		s.MaxDistance = rec.Distance
		return
	}

	s.MinANI = min(s.MinANI, rec.ANI)
	s.MaxANI = max(s.MaxANI, rec.ANI)
	s.MinAlignFractionQuery = min(s.MinAlignFractionQuery, rec.AlignFractionQuery)
	s.MaxAlignFractionQuery = max(s.MaxAlignFractionQuery, rec.AlignFractionQuery)
	s.MinAlignFractionRef = min(s.MinAlignFractionRef, rec.AlignFractionRef)
	s.MaxAlignFractionRef = max(s.MaxAlignFractionRef, rec.AlignFractionRef)
	s.MinDistance = min(s.MinDistance, rec.Distance)
	s.MaxDistance = max(s.MaxDistance, rec.Distance)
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
	wasEmpty := s.Records == 0
	s.Records += other.Records
	s.SelfMatches += other.SelfMatches

	s.TotalANI += other.TotalANI
	s.TotalAlignFractionQuery += other.TotalAlignFractionQuery
	s.TotalAlignFractionRef += other.TotalAlignFractionRef
	s.TotalDistance += other.TotalDistance

	if wasEmpty {
		s.MinANI = other.MinANI
		s.MaxANI = other.MaxANI
		s.MinAlignFractionQuery = other.MinAlignFractionQuery
		s.MaxAlignFractionQuery = other.MaxAlignFractionQuery
		s.MinAlignFractionRef = other.MinAlignFractionRef
		s.MaxAlignFractionRef = other.MaxAlignFractionRef
		s.MinDistance = other.MinDistance
		s.MaxDistance = other.MaxDistance
		return
	}
	s.MinANI = min(s.MinANI, other.MinANI)
	s.MaxANI = max(s.MaxANI, other.MaxANI)
	s.MinAlignFractionQuery = min(s.MinAlignFractionQuery, other.MinAlignFractionQuery)
	s.MaxAlignFractionQuery = max(s.MaxAlignFractionQuery, other.MaxAlignFractionQuery)
	s.MinAlignFractionRef = min(s.MinAlignFractionRef, other.MinAlignFractionRef)
	s.MaxAlignFractionRef = max(s.MaxAlignFractionRef, other.MaxAlignFractionRef)
	s.MinDistance = min(s.MinDistance, other.MinDistance)
	s.MaxDistance = max(s.MaxDistance, other.MaxDistance)
}

// MeanANI returns the arithmetic mean of ANI across all included records.
func (s *Stats) MeanANI() float64 {
	if s.Records == 0 {
		return 0
	}
	return s.TotalANI / float64(s.Records)
}

// MeanAlignFractionQuery returns the mean query alignment fraction across all
// included records.
func (s *Stats) MeanAlignFractionQuery() float64 {
	if s.Records == 0 {
		return 0
	}
	return s.TotalAlignFractionQuery / float64(s.Records)
}

// MeanAlignFractionRef returns the mean reference alignment fraction across all
// included records.
func (s *Stats) MeanAlignFractionRef() float64 {
	if s.Records == 0 {
		return 0
	}
	return s.TotalAlignFractionRef / float64(s.Records)
}

// MeanDistance returns the mean distance across all included records.
func (s *Stats) MeanDistance() float64 {
	if s.Records == 0 {
		return 0
	}
	return s.TotalDistance / float64(s.Records)
}

// String returns a human-readable summary of the statistics.
func (s *Stats) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "records: %d", s.Records)
	if s.FilteredOut > 0 {
		fmt.Fprintf(&sb, " (filtered out: %d)", s.FilteredOut)
	}
	if s.SelfMatches > 0 {
		fmt.Fprintf(&sb, "\nself_matches: %d", s.SelfMatches)
	}
	fmt.Fprintf(&sb, "\nani: min=%.4f max=%.4f mean=%.4f", s.MinANI, s.MaxANI, s.MeanANI())
	fmt.Fprintf(&sb, "\naf_query: min=%.2f max=%.2f mean=%.2f", s.MinAlignFractionQuery, s.MaxAlignFractionQuery, s.MeanAlignFractionQuery())
	fmt.Fprintf(&sb, "\naf_ref: min=%.2f max=%.2f mean=%.2f", s.MinAlignFractionRef, s.MaxAlignFractionRef, s.MeanAlignFractionRef())
	fmt.Fprintf(&sb, "\ndistance: min=%.6f max=%.6f mean=%.6f", s.MinDistance, s.MaxDistance, s.MeanDistance())
	return sb.String()
}

type statsOptions struct {
	hasFilter  bool
	filter     boolexpr.T
	filterExpr string
	hasExprStr bool
	aniOpts    []Option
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

// WithANIOptions passes additional [Option] values to [NewScanner] when
// invoked by [ComputeStats].
func WithANIOptions(opts ...Option) StatsOption {
	return func(o *statsOptions) {
		o.aniOpts = append(o.aniOpts, opts...)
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

// ComputeStats streams ANI records from r and computes dataset statistics,
// optionally filtering records before aggregation.
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error) {
	o, err := resolveStatsOptions(opts)
	if err != nil {
		return Stats{}, err
	}
	sc := NewScanner(r, o.aniOpts...)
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
