// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

import (
	"cmp"
	"context"
	"fmt"
	"io"
	"slices"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/cmdutil/boolexpr"
)

// Stats holds summary statistics aggregated over a FASTA dataset.
type Stats struct {
	Records     int64  `json:"records"`
	FilteredOut int64  `json:"filtered_out"`
	TotalBases  int64  `json:"total_bases"`
	MinLength   int64  `json:"min_length"`
	MaxLength   int64  `json:"max_length"`
	Bases       Counts `json:"bases"`

	lengths []int64
	sorted  bool
}

// Add incorporates rec into the statistics.
func (s *Stats) Add(rec T) {
	first := s.Records == 0
	s.Records++

	n := rec.Len()
	s.TotalBases += n
	s.lengths = append(s.lengths, n)
	s.sorted = false

	bc := rec.BaseCounts()
	s.Bases.A += bc.A
	s.Bases.C += bc.C
	s.Bases.G += bc.G
	s.Bases.T += bc.T
	s.Bases.N += bc.N
	s.Bases.Gap += bc.Gap
	s.Bases.Other += bc.Other
	s.Bases.Lower += bc.Lower

	if first {
		s.MinLength = n
		s.MaxLength = n
		return
	}
	s.MinLength = min(s.MinLength, n)
	s.MaxLength = max(s.MaxLength, n)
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
	s.TotalBases += other.TotalBases
	s.lengths = append(s.lengths, other.lengths...)
	s.sorted = false

	s.Bases.A += other.Bases.A
	s.Bases.C += other.Bases.C
	s.Bases.G += other.Bases.G
	s.Bases.T += other.Bases.T
	s.Bases.N += other.Bases.N
	s.Bases.Gap += other.Bases.Gap
	s.Bases.Other += other.Bases.Other
	s.Bases.Lower += other.Bases.Lower

	if wasEmpty {
		s.MinLength = other.MinLength
		s.MaxLength = other.MaxLength
		return
	}
	s.MinLength = min(s.MinLength, other.MinLength)
	s.MaxLength = max(s.MaxLength, other.MaxLength)
}

func (s *Stats) ensureSorted() {
	if s.sorted {
		return
	}
	slices.SortFunc(s.lengths, func(a, b int64) int {
		return cmp.Compare(b, a)
	})
	s.sorted = true
}

// MeanLength returns the arithmetic mean sequence length across all included
// records, or 0 if no records were included.
func (s *Stats) MeanLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalBases) / float64(s.Records)
}

// MedianLength returns the median sequence length across all included records,
// or 0 if no records were included.
func (s *Stats) MedianLength() int64 {
	if len(s.lengths) == 0 {
		return 0
	}
	s.ensureSorted()
	return s.lengths[len(s.lengths)/2]
}

// NX returns the N<pct> length and L<pct> count (e.g., pct=50 for N50/L50,
// pct=90 for N90/L90). N<pct> is the shortest sequence length such that
// sequences of length >= N<pct> account for at least pct% of TotalBases, and
// L<pct> is the number of such sequences.
func (s *Stats) NX(pct int) (nLen int64, lCount int64) {
	if len(s.lengths) == 0 || s.TotalBases == 0 || pct <= 0 {
		return 0, 0
	}
	if pct > 100 {
		pct = 100
	}
	s.ensureSorted()
	var cum int64
	threshold := s.TotalBases * int64(pct)
	for i, l := range s.lengths {
		cum += l
		if cum*100 >= threshold {
			return l, int64(i + 1)
		}
	}
	return 0, 0
}

// N50 returns the N50 assembly contiguity metric.
func (s *Stats) N50() int64 {
	n, _ := s.NX(50)
	return n
}

// L50 returns the L50 assembly contiguity metric.
func (s *Stats) L50() int64 {
	_, l := s.NX(50)
	return l
}

// N90 returns the N90 assembly contiguity metric.
func (s *Stats) N90() int64 {
	n, _ := s.NX(90)
	return n
}

// L90 returns the L90 assembly contiguity metric.
func (s *Stats) L90() int64 {
	_, l := s.NX(90)
	return l
}

// GCContent returns the fraction of non-gap bases across all included records
// that are G or C, in [0, 1].
func (s *Stats) GCContent() float64 {
	nonGap := s.TotalBases - s.Bases.Gap
	if nonGap <= 0 {
		return 0
	}
	return float64(s.Bases.G+s.Bases.C) / float64(nonGap)
}

// NFraction returns the fraction of non-gap bases across all included records
// that are 'N'/'n', in [0, 1].
func (s *Stats) NFraction() float64 {
	nonGap := s.TotalBases - s.Bases.Gap
	if nonGap <= 0 {
		return 0
	}
	return float64(s.Bases.N) / float64(nonGap)
}

// String returns a human-readable summary of the statistics.
func (s *Stats) String() string {
	var sb strings.Builder
	fmt.Fprintf(&sb, "records: %d", s.Records)
	if s.FilteredOut > 0 {
		fmt.Fprintf(&sb, " (filtered out: %d)", s.FilteredOut)
	}
	n50, l50 := s.NX(50)
	n90, l90 := s.NX(90)
	fmt.Fprintf(&sb, "\nbases: total=%d min=%d max=%d mean=%.1f median=%d", s.TotalBases, s.MinLength, s.MaxLength, s.MeanLength(), s.MedianLength())
	fmt.Fprintf(&sb, "\ncontiguity: N50=%d L50=%d N90=%d L90=%d", n50, l50, n90, l90)
	fmt.Fprintf(&sb, "\ncomposition: GC=%.4f N=%d (%.4f) gaps=%d soft_masked=%d", s.GCContent(), s.Bases.N, s.NFraction(), s.Bases.Gap, s.Bases.Lower)
	return sb.String()
}

type statsOptions struct {
	hasFilter  bool
	filter     boolexpr.T
	filterExpr string
	hasExprStr bool
	fastaOpts  []Option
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

// WithFASTAOptions passes additional [Option] values to [NewScanner] when
// invoked by [ComputeStats].
func WithFASTAOptions(opts ...Option) StatsOption {
	return func(o *statsOptions) {
		o.fastaOpts = append(o.fastaOpts, opts...)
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

// ComputeStats streams FASTA records from r and computes dataset statistics,
// optionally filtering records before aggregation.
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error) {
	o, err := resolveStatsOptions(opts)
	if err != nil {
		return Stats{}, err
	}
	sc := NewScanner(r, o.fastaOpts...)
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
