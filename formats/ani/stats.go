// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"context"
	"encoding/json"
	"fmt"
	"io"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/cmdutil/boolexpr"
)

// MetricStats summarizes a single metric over the records that report it.
type MetricStats struct {
	Records int64   `json:"records"`
	Min     float64 `json:"min"`
	Max     float64 `json:"max"`
	Total   float64 `json:"total"`
}

// Add incorporates v into the statistics.
func (m *MetricStats) Add(v float64) {
	if m.Records == 0 {
		m.Min, m.Max = v, v
	} else {
		m.Min, m.Max = min(m.Min, v), max(m.Max, v)
	}
	m.Records++
	m.Total += v
}

// Merge combines the statistics from other into m.
func (m *MetricStats) Merge(other MetricStats) {
	if other.Records == 0 {
		return
	}
	if m.Records == 0 {
		*m = other
		return
	}
	m.Records += other.Records
	m.Total += other.Total
	m.Min, m.Max = min(m.Min, other.Min), max(m.Max, other.Max)
}

// Mean returns the arithmetic mean, or 0 if no record reported the metric.
func (m MetricStats) Mean() float64 {
	if m.Records == 0 {
		return 0
	}
	return m.Total / float64(m.Records)
}

// MarshalJSON implements json.Marshaler, adding the mean to the encoded
// fields.
func (m MetricStats) MarshalJSON() ([]byte, error) {
	type plain MetricStats
	return json.Marshal(struct {
		plain
		Mean float64 `json:"mean"`
	}{plain(m), m.Mean()})
}

func (m MetricStats) format(name, verb string) string {
	if m.Records == 0 {
		return name + ": n/a"
	}
	return fmt.Sprintf("%s: min="+verb+" max="+verb+" mean="+verb+" (n=%d)", name, m.Min, m.Max, m.Mean(), m.Records)
}

// Stats holds summary statistics aggregated over a dataset of ANI records in
// O(1) memory. Each metric is summarized only over the records that report
// it (see T.Metrics), so that, for example, Mash records, which have no
// alignment fraction, do not count as an alignment fraction of zero.
type Stats struct {
	Records     int64 `json:"records"`
	FilteredOut int64 `json:"filtered_out"`
	SelfMatches int64 `json:"self_matches"`

	ANI                MetricStats `json:"ani"`
	AlignFractionQuery MetricStats `json:"align_fraction_query"`
	AlignFractionRef   MetricStats `json:"align_fraction_ref"`
	Distance           MetricStats `json:"distance"`
}

// Add incorporates rec into the statistics.
func (s *Stats) Add(rec T) {
	s.Records++
	if rec.Query == rec.Reference {
		s.SelfMatches++
	}
	if rec.Metrics.Has(MetricANI) {
		s.ANI.Add(rec.ANI)
	}
	if rec.Metrics.Has(MetricAlignFractionQuery) {
		s.AlignFractionQuery.Add(rec.AlignFractionQuery)
	}
	if rec.Metrics.Has(MetricAlignFractionRef) {
		s.AlignFractionRef.Add(rec.AlignFractionRef)
	}
	if rec.Metrics.Has(MetricDistance) {
		s.Distance.Add(rec.Distance)
	}
}

// Merge combines the statistics from other into s.
func (s *Stats) Merge(other *Stats) {
	if other == nil {
		return
	}
	s.Records += other.Records
	s.FilteredOut += other.FilteredOut
	s.SelfMatches += other.SelfMatches
	s.ANI.Merge(other.ANI)
	s.AlignFractionQuery.Merge(other.AlignFractionQuery)
	s.AlignFractionRef.Merge(other.AlignFractionRef)
	s.Distance.Merge(other.Distance)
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
	sb.WriteString("\n" + s.ANI.format("ani", "%.4f"))
	sb.WriteString("\n" + s.AlignFractionQuery.format("af_query", "%.2f"))
	sb.WriteString("\n" + s.AlignFractionRef.format("af_ref", "%.2f"))
	sb.WriteString("\n" + s.Distance.format("distance", "%.6f"))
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
