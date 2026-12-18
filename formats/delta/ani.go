// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package delta

import (
	"context"
	"io"

	pafani "cloudeng.io/bio/formats/paf/ani"
	"cloudeng.io/cmdutil/boolexpr"
)

type aniOptions struct {
	aniOpts   []pafani.Option
	deltaOpts []Option
	filter    boolexpr.T
	filterStr string
	hasFilter bool
}

// ANIOption configures [ComputeANI] and [StreamANI].
type ANIOption func(*aniOptions)

// WithANIOptions forwards [pafani.Option] settings (scoring, tie breaking,
// thresholds, sequence lengths, workers, sorting, progress) to the shared
// [pafani.Collector]. Note that [pafani.WithFilterExpr] applies only to PAF
// streams; use [WithANIFilter] or [WithANIFilterExpr] to filter .delta records.
func WithANIOptions(opts ...pafani.Option) ANIOption {
	return func(o *aniOptions) {
		o.aniOpts = append(o.aniOpts, opts...)
	}
}

// WithANIFilter applies a pre-parsed delta [boolexpr.T] filter before ANI
// aggregation, replacing any expression set by [WithANIFilterExpr].
func WithANIFilter(expr boolexpr.T) ANIOption {
	return func(o *aniOptions) {
		o.filter = expr
		o.hasFilter = false
	}
}

// WithANIFilterExpr parses expr using [ParseFilter] and filters .delta records
// before ANI aggregation.
func WithANIFilterExpr(expr string) ANIOption {
	return func(o *aniOptions) {
		o.filterStr = expr
		o.hasFilter = true
	}
}

// WithANIDeltaOptions appends [Option] settings passed to [NewScanner].
func WithANIDeltaOptions(opts ...Option) ANIOption {
	return func(o *aniOptions) {
		o.deltaOpts = append(o.deltaOpts, opts...)
	}
}

// ComputeANI parses a MUMmer .delta stream from r and computes pairwise
// coverage and ANI using the shared [pafani.Collector] delta-filter and metric
// engine.
func ComputeANI(ctx context.Context, r io.Reader, opts ...ANIOption) ([]pafani.Result, pafani.Summary, error) {
	var o aniOptions
	for _, fn := range opts {
		fn(&o)
	}
	if o.hasFilter && o.filterStr != "" {
		expr, err := ParseFilter(o.filterStr)
		if err != nil {
			return nil, pafani.Summary{}, err
		}
		o.filter = expr
	}

	collector, err := pafani.NewCollector(o.aniOpts...)
	if err != nil {
		return nil, pafani.Summary{}, err
	}

	deltaOpts := append([]Option{WithSkipDeltas(true)}, o.deltaOpts...)
	sc := NewScanner(r, deltaOpts...)
	defer func() { _ = sc.Close() }()

	hasFilter := !o.filter.IsEmpty()
	var rec T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !o.filter.Eval(&rec) {
			collector.Skip()
			continue
		}
		collector.Add(rec.RefName, rec.RefLength, rec.QueryName, rec.QueryLength, rec.ANIBlock())
	}
	if err := sc.Err(); err != nil {
		return nil, pafani.Summary{}, err
	}
	return collector.Compute(ctx)
}

// StreamANI computes pairwise ANI from r and streams each [pafani.Result] to
// emit.
func StreamANI(ctx context.Context, r io.Reader, emit func(pafani.Result) error, opts ...ANIOption) (pafani.Summary, error) {
	results, summary, err := ComputeANI(ctx, r, opts...)
	if err != nil {
		return summary, err
	}
	for _, res := range results {
		if err := ctx.Err(); err != nil {
			return summary, err
		}
		if err := emit(res); err != nil {
			return summary, err
		}
	}
	return summary, nil
}
