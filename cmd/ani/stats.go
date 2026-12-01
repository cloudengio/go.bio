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
	"cloudeng.io/bio/formats/ani"
	"cloudeng.io/cmdutil/flags"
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
	Expr         string                   `subcmd:"expr,,optional boolean filter expression applied before computing statistics"`
	Format       flags.Enum[inputFormat]  `subcmd:"format,auto,'input format: auto, fastani, skani, blast, mummer, mash, or sourmash'"`
	OutputFormat flags.Enum[outputFormat] `subcmd:"output-format,text,output format: text or json"`
	Output       string                   `subcmd:"output,,output file path (defaults to stdout)"`
}

type statsCommand struct {
	in  io.Reader
	out io.Writer
}

type statsJSON struct {
	ani.Stats
	MeanANI                float64 `json:"mean_ani"`
	MeanAlignFractionQuery float64 `json:"mean_align_fraction_query"`
	MeanAlignFractionRef   float64 `json:"mean_align_fraction_ref"`
	MeanDistance           float64 `json:"mean_distance"`
}

func (c *statsCommand) run(ctx context.Context, values any, args []string) error {
	sf := values.(*statsFlags)

	opts := []ani.StatsOption{
		ani.WithANIOptions(ani.WithFormat(ani.Format(sf.Format.Value))),
	}
	if sf.Expr != "" {
		opts = append(opts, ani.WithFilterExpr(sf.Expr))
	}

	return cliutil.WithIO(c.in, c.out, args, sf.Output, func(in io.Reader, out io.Writer) error {
		s, err := ani.ComputeStats(ctx, in, opts...)
		if err != nil {
			return err
		}
		return writeStats(out, &s, sf.OutputFormat.Value)
	})
}

func writeStats(out io.Writer, s *ani.Stats, format outputFormat) error {
	if format == formatJSON {
		payload := statsJSON{
			Stats:                  *s,
			MeanANI:                s.MeanANI(),
			MeanAlignFractionQuery: s.MeanAlignFractionQuery(),
			MeanAlignFractionRef:   s.MeanAlignFractionRef(),
			MeanDistance:           s.MeanDistance(),
		}
		enc := json.NewEncoder(out)
		enc.SetIndent("", "  ")
		return enc.Encode(payload)
	}
	_, err := fmt.Fprintln(out, s.String())
	return err
}
