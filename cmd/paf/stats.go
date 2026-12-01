// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"context"
	"encoding/json"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/paf"
	"cloudeng.io/cmdutil/flags"
	"cloudeng.io/cmdutil/subcmd"
)

type outputFormat string

const (
	formatText outputFormat = "text"
	formatJSON outputFormat = "json"
)

func (outputFormat) EnumValues() map[string]outputFormat {
	return map[string]outputFormat{
		"text": formatText,
		"json": formatJSON,
	}
}

type statsFlags struct {
	Expr   string                   `subcmd:"expr,,optional boolean filter expression applied before computing statistics"`
	MapQ   int                      `subcmd:"mapq,0,report counts of records with mapping quality >= threshold and < threshold"`
	Format flags.Enum[outputFormat] `subcmd:"format,text,output format: text or json"`
	Output string                   `subcmd:"output,,output file path (defaults to stdout)"`
}

type statsCommand struct {
	in  io.Reader
	out io.Writer
}

type statsJSON struct {
	paf.Stats
	// MapQHistogram shadows the embedded dense [256]int64 histogram with a
	// sparse one holding only the non-zero bins.
	MapQHistogram       map[uint8]int64 `json:"mapq_histogram,omitempty"`
	MeanQueryLength     float64         `json:"mean_query_length"`
	MeanAlignmentLength float64         `json:"mean_alignment_length"`
	MeanIdentity        float64         `json:"mean_identity"`
	MeanMapQ            float64         `json:"mean_mapq"`
	MedianMapQ          uint8           `json:"median_mapq"`
	MapQThreshold       *uint8          `json:"mapq_threshold,omitempty"`
	MapQAtLeast         *int64          `json:"mapq_at_least,omitempty"`
	MapQBelow           *int64          `json:"mapq_below,omitempty"`
}

func (c *statsCommand) run(ctx context.Context, values any, args []string) error {
	sf := values.(*statsFlags)
	if sf.MapQ < 0 || sf.MapQ > 255 {
		return fmt.Errorf("--mapq must be between 0 and 255, got %d", sf.MapQ)
	}
	// Report the threshold counts if --mapq was given explicitly; the
	// fallback covers the case where no flag set is available, e.g. when
	// run is invoked directly.
	showThreshold := sf.MapQ > 0
	if fs := subcmd.FlagSetFromContext(ctx); fs != nil && fs.IsExplicitlySet("mapq") {
		showThreshold = true
	}

	var opts []paf.StatsOption
	if sf.Expr != "" {
		opts = append(opts, paf.WithFilterExpr(sf.Expr))
	}
	return cliutil.WithIO(c.in, c.out, args, sf.Output, func(in io.Reader, out io.Writer) error {
		s, err := paf.ComputeStats(ctx, in, opts...)
		if err != nil {
			return err
		}
		return writeStats(out, &s, sf.Format.Value, uint8(sf.MapQ), showThreshold)
	})
}

func sparseHistogram(h *[256]int64) map[uint8]int64 {
	m := map[uint8]int64{}
	for q, n := range h {
		if n != 0 {
			m[uint8(q)] = n
		}
	}
	return m
}

func writeStats(out io.Writer, s *paf.Stats, format outputFormat, threshold uint8, showThreshold bool) error {
	if format == formatJSON {
		payload := statsJSON{
			Stats:               *s,
			MapQHistogram:       sparseHistogram(&s.MapQHistogram),
			MeanQueryLength:     s.MeanQueryLength(),
			MeanAlignmentLength: s.MeanAlignmentLength(),
			MeanIdentity:        s.MeanIdentity(),
			MeanMapQ:            s.MeanMapQ(),
			MedianMapQ:          s.MedianMapQ(),
		}
		if showThreshold {
			atLeast := s.CountMapQAtLeast(threshold)
			below := s.CountMapQBelow(threshold)
			payload.MapQThreshold = &threshold
			payload.MapQAtLeast = &atLeast
			payload.MapQBelow = &below
		}
		enc := json.NewEncoder(out)
		enc.SetIndent("", "  ")
		return enc.Encode(payload)
	}

	if _, err := fmt.Fprintln(out, s.String()); err != nil {
		return err
	}
	if showThreshold {
		_, err := fmt.Fprintf(out, "mapq >= %d: %d, mapq < %d: %d\n",
			threshold, s.CountMapQAtLeast(threshold),
			threshold, s.CountMapQBelow(threshold))
		return err
	}
	return nil
}
