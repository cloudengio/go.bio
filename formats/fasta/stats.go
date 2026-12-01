// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

import (
	"cmp"
	"context"
	"fmt"
	"io"
	"maps"
	"slices"
	"strings"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/cmdutil/boolexpr"
)

// Stats holds summary statistics aggregated over a FASTA dataset.
//
// Sequence lengths are kept as a histogram (length → count) to compute the
// median and NX metrics exactly. Its size is the number of distinct lengths,
// which is small for assemblies and for fixed-length reads, and at most the
// number of records.
type Stats struct {
	Records     int64  `json:"records"`
	FilteredOut int64  `json:"filtered_out"`
	TotalBases  int64  `json:"total_bases"`
	MinLength   int64  `json:"min_length"`
	MaxLength   int64  `json:"max_length"`
	Bases       Counts `json:"bases"`

	lengths map[int64]int64 // length → number of records
	sorted  []int64         // distinct lengths in descending order, nil if stale
}

// Add incorporates rec into the statistics.
func (s *Stats) Add(rec T) {
	n := rec.Len()
	if s.Records == 0 {
		s.MinLength, s.MaxLength = n, n
	} else {
		s.MinLength = min(s.MinLength, n)
		s.MaxLength = max(s.MaxLength, n)
	}
	s.Records++
	s.TotalBases += n
	s.addLength(n, 1)
	s.Bases.Add(rec.BaseCounts())
}

func (s *Stats) addLength(n, count int64) {
	if s.lengths == nil {
		s.lengths = make(map[int64]int64)
	}
	if _, ok := s.lengths[n]; !ok {
		s.sorted = nil
	}
	s.lengths[n] += count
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
	if s.Records == 0 {
		s.MinLength, s.MaxLength = other.MinLength, other.MaxLength
	} else {
		s.MinLength = min(s.MinLength, other.MinLength)
		s.MaxLength = max(s.MaxLength, other.MaxLength)
	}
	s.Records += other.Records
	s.TotalBases += other.TotalBases
	for n, c := range other.lengths {
		s.addLength(n, c)
	}
	s.Bases.Add(other.Bases)
}

// descending returns the distinct lengths in descending order.
func (s *Stats) descending() []int64 {
	if s.sorted == nil && len(s.lengths) > 0 {
		s.sorted = slices.SortedFunc(maps.Keys(s.lengths), func(a, b int64) int {
			return cmp.Compare(b, a)
		})
	}
	return s.sorted
}

// MeanLength returns the arithmetic mean sequence length across all included
// records, or 0 if no records were included.
func (s *Stats) MeanLength() float64 {
	if s.Records == 0 {
		return 0
	}
	return float64(s.TotalBases) / float64(s.Records)
}

// MedianLength returns the median sequence length across all included
// records, the mean of the two middle lengths when the number of records is
// even, or 0 if no records were included.
func (s *Stats) MedianLength() float64 {
	if s.Records == 0 {
		return 0
	}
	// 0-based ranks, in descending order, of the two middle records; they
	// are the same when the number of records is odd.
	lo, hi := (s.Records-1)/2, s.Records/2
	var seen, loLen int64
	found := false
	for _, l := range s.descending() {
		seen += s.lengths[l]
		if seen > lo && !found {
			loLen, found = l, true
		}
		if seen > hi {
			return (float64(loLen) + float64(l)) / 2
		}
	}
	return float64(loLen)
}

// NX returns the N<pct> length and L<pct> count (e.g., pct=50 for N50/L50,
// pct=90 for N90/L90). N<pct> is the shortest sequence length such that
// sequences of length >= N<pct> account for at least pct% of TotalBases, and
// L<pct> is the smallest number of sequences that do so.
func (s *Stats) NX(pct int) (nLen int64, lCount int64) {
	if s.Records == 0 || s.TotalBases == 0 || pct <= 0 {
		return 0, 0
	}
	pct = min(pct, 100)
	threshold := s.TotalBases * int64(pct) // compared against bases*100
	var cum, count int64
	for _, l := range s.descending() {
		c := s.lengths[l]
		if l > 0 && (cum+l*c)*100 >= threshold {
			// The fewest of the c records of length l that reach the threshold.
			need := (threshold - cum*100 + l*100 - 1) / (l * 100)
			return l, count + need
		}
		cum += l * c
		count += c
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

// GCContent returns the GC fraction across all included records; see
// [Counts.GCContent].
func (s *Stats) GCContent() float64 {
	return s.Bases.GCContent()
}

// NFraction returns the fraction of non-gap bases across all included records
// that are 'N'/'n', in [0, 1].
func (s *Stats) NFraction() float64 {
	return s.Bases.NFraction()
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
	fmt.Fprintf(&sb, "\nbases: total=%d min=%d max=%d mean=%.1f median=%.1f", s.TotalBases, s.MinLength, s.MaxLength, s.MeanLength(), s.MedianLength())
	fmt.Fprintf(&sb, "\ncontiguity: N50=%d L50=%d N90=%d L90=%d", n50, l50, n90, l90)
	fmt.Fprintf(&sb, "\ncomposition: GC=%.4f N=%d (%.4f) gaps=%d soft_masked=%d", s.GCContent(), s.Bases.N, s.NFraction(), s.Bases.Gap, s.Bases.Lower)
	return sb.String()
}

// StatsOption configures [ComputeStats] and [ScanStats].
type StatsOption func(*streamutil.StatsOptions[Option])

// WithFilter applies expr to each record before including it in the statistics.
// An empty expression (expr.IsEmpty()) is treated as no filter.
func WithFilter(expr boolexpr.T) StatsOption {
	return func(o *streamutil.StatsOptions[Option]) { o.SetFilter(expr) }
}

// WithFilterExpr parses expr using [ParseFilter] and applies it to each record
// before including it in the statistics. An empty or whitespace-only string is
// treated as no filter.
func WithFilterExpr(expr string) StatsOption {
	return func(o *streamutil.StatsOptions[Option]) { o.SetFilterExpr(expr) }
}

// WithFASTAOptions passes additional [Option] values to [NewScanner] when
// invoked by [ComputeStats].
func WithFASTAOptions(opts ...Option) StatsOption {
	return func(o *streamutil.StatsOptions[Option]) { o.AddFormatOptions(opts...) }
}

// ComputeStats streams FASTA records from r and computes dataset statistics,
// optionally filtering records before aggregation.
func ComputeStats(ctx context.Context, r io.Reader, opts ...StatsOption) (Stats, error) {
	o, err := streamutil.ResolveStatsOptions(opts, ParseFilter)
	if err != nil {
		return Stats{}, err
	}
	sc := NewScanner(r, o.FormatOpts...)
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
