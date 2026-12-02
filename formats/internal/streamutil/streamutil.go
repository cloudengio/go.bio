// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package streamutil provides the reader and statistics options, and the
// filtered scan loop, shared by the streaming format parsers.
package streamutil

import (
	"context"
	"errors"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/cmdutil/boolexpr"
)

// ErrEmptyItems is returned by a PopN implementation called with an empty
// items slice.
var ErrEmptyItems = errors.New("PopN called with an empty items slice")

// ReaderOptions holds the options common to all of the format readers.
type ReaderOptions struct {
	BatchSize  int
	BufferSize int
	StreamOpts []stream.Option
}

// SetBatchSize sets BatchSize to n, or to def if n is less than 1.
func (o *ReaderOptions) SetBatchSize(n, def int) {
	o.BatchSize = orDefault(n, def)
}

// SetBufferSize sets BufferSize to n, or to def if n is less than 1.
func (o *ReaderOptions) SetBufferSize(n, def int) {
	o.BufferSize = orDefault(n, def)
}

// AddStreamOptions appends opts to StreamOpts.
func (o *ReaderOptions) AddStreamOptions(opts ...stream.Option) {
	o.StreamOpts = append(o.StreamOpts, opts...)
}

// StreamOptions returns the options to pass to stream.NewScanner or
// stream.Iter: the batch size followed by StreamOpts, so that a batch size
// set via StreamOpts takes precedence.
func (o ReaderOptions) StreamOptions() []stream.Option {
	opts := make([]stream.Option, 0, 1+len(o.StreamOpts))
	opts = append(opts, stream.WithBatchSize(o.BatchSize))
	return append(opts, o.StreamOpts...)
}

func orDefault(n, def int) int {
	if n >= 1 {
		return n
	}
	return def
}

// StatsOptions holds the options common to the ComputeStats and ScanStats
// functions of the format packages; O is the format package's reader Option
// type.
type StatsOptions[O any] struct {
	filter     boolexpr.T
	filterExpr string
	hasExprStr bool
	// FormatOpts are passed to the format package's NewScanner by
	// ComputeStats.
	FormatOpts []O
}

// SetFilter sets the filter expression, replacing any set by SetFilterExpr.
func (o *StatsOptions[O]) SetFilter(expr boolexpr.T) {
	o.filter = expr
	o.hasExprStr = false
}

// SetFilterExpr sets a filter expression to be parsed by Resolve, replacing
// any set by SetFilter.
func (o *StatsOptions[O]) SetFilterExpr(expr string) {
	o.filterExpr = expr
	o.hasExprStr = true
}

// AddFormatOptions appends opts to FormatOpts.
func (o *StatsOptions[O]) AddFormatOptions(opts ...O) {
	o.FormatOpts = append(o.FormatOpts, opts...)
}

// Filter returns the filter expression; it is empty if there is no filter.
func (o *StatsOptions[O]) Filter() boolexpr.T {
	return o.filter
}

// ResolveStatsOptions applies opts and parses any expression set by
// SetFilterExpr using parse.
func ResolveStatsOptions[O any, F ~func(*StatsOptions[O])](opts []F, parse func(string) (boolexpr.T, error)) (StatsOptions[O], error) {
	var o StatsOptions[O]
	for _, fn := range opts {
		fn(&o)
	}
	if o.hasExprStr {
		expr, err := parse(o.filterExpr)
		if err != nil {
			return StatsOptions[O]{}, err
		}
		o.filter = expr
	}
	return o, nil
}

// ScanFiltered consumes sc, calling add for each record that matches expr,
// or for every record if expr is empty. It returns the number of records
// that did not match and the scanner's error, if any.
func ScanFiltered[R any](ctx context.Context, sc *stream.Scanner[R], expr boolexpr.T, add func(R)) (filteredOut int64, err error) {
	hasFilter := !expr.IsEmpty()
	// rec is declared outside the loop so that passing &rec to Eval
	// allocates once rather than once per record.
	var rec R
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !expr.Eval(&rec) {
			filteredOut++
			continue
		}
		add(rec)
	}
	return filteredOut, sc.Err()
}
