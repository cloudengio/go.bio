// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package streamutil_test

import (
	"context"
	"testing"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/cmdutil/boolexpr"
)

func TestReaderOptions(t *testing.T) {
	var o streamutil.ReaderOptions
	o.SetBatchSize(0, 7)
	o.SetBufferSize(-1, 9)
	if o.BatchSize != 7 || o.BufferSize != 9 {
		t.Fatalf("defaults: %+v", o)
	}
	o.SetBatchSize(3, 7)
	o.SetBufferSize(5, 9)
	o.AddStreamOptions(stream.WithPrefetch(0))
	if o.BatchSize != 3 || o.BufferSize != 5 || len(o.StreamOptions()) != 2 {
		t.Fatalf("got %+v", o)
	}
}

type rec struct{ v int64 }

func parser() *boolexpr.Parser {
	p := boolexpr.NewParser()
	p.RegisterOperand("v", filterutil.NewIntOperand[rec]("value", func(r *rec) int64 { return r.v }))
	return p
}

type statsOpt func(*streamutil.StatsOptions[string])

func TestStatsOptionsAndScan(t *testing.T) {
	ctx := context.Background()
	parse := parser().Parse
	opts := []statsOpt{
		func(o *streamutil.StatsOptions[string]) { o.AddFormatOptions("a", "b") },
		func(o *streamutil.StatsOptions[string]) { o.SetFilterExpr("v=>=2") },
	}
	o, err := streamutil.ResolveStatsOptions(opts, parse)
	if err != nil || len(o.FormatOpts) != 2 || o.Filter().IsEmpty() {
		t.Fatalf("resolve: %+v, %v", o, err)
	}

	popn := func(_ context.Context, items []rec) (int, bool, error) {
		for i := range 3 {
			items[i] = rec{int64(i + 1)}
		}
		return 3, true, nil
	}
	sc := stream.NewScanner(popn, stream.WithBatchSize(4))
	defer sc.Close()
	var sum int64
	filtered, err := streamutil.ScanFiltered(ctx, sc, o.Filter(), func(r rec) { sum += r.v })
	if err != nil || filtered != 1 || sum != 5 {
		t.Fatalf("filtered=%d sum=%d err=%v", filtered, sum, err)
	}

	// SetFilter replaces an expression string, and an empty filter matches all.
	expr, _ := parse("")
	opts = append(opts, func(o *streamutil.StatsOptions[string]) { o.SetFilter(expr) })
	if o, err = streamutil.ResolveStatsOptions(opts, parse); err != nil || !o.Filter().IsEmpty() {
		t.Fatalf("SetFilter: %v", err)
	}
	if _, err := streamutil.ResolveStatsOptions([]statsOpt{
		func(o *streamutil.StatsOptions[string]) { o.SetFilterExpr("nope=1") },
	}, parse); err == nil {
		t.Fatal("expected a parse error")
	}
}
