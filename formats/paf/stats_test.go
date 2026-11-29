// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf_test

import (
	"context"
	"math"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/paf"
)

const statsPAF = "" +
	"read1\t1000\t0\t1000\t+\tchr1\t500000\t100\t1100\t950\t1000\t60\ttp:A:P\n" +
	"read2\t500\t0\t500\t-\tchr2\t300000\t2000\t2500\t490\t500\t20\ttp:A:S\n" +
	"read3\t250\t0\t250\t+\tchr1\t500000\t5000\t5250\t200\t250\t0\ttp:A:I\n" +
	"read4\t800\t0\t800\t+\tchr3\t100000\t10\t810\t760\t800\t255\n"

func TestStatsEmpty(t *testing.T) {
	ctx := context.Background()
	s, err := paf.ComputeStats(ctx, strings.NewReader(""))
	if err != nil {
		t.Fatal(err)
	}
	if s.Records != 0 || s.MeanMapQ() != 0 || s.MedianMapQ() != 0 || s.MeanAlignmentLength() != 0 || s.MeanQueryLength() != 0 || s.MeanIdentity() != 0 {
		t.Fatalf("unexpected non-zero stats for empty input: %+v", s)
	}
	if s.CountMapQAtLeast(0) != 0 || s.CountMapQBelow(255) != 0 || s.CountMapQBetween(20, 10) != 0 {
		t.Fatal("expected zero counts on empty stats")
	}
}

func TestComputeStats(t *testing.T) {
	ctx := context.Background()
	s, err := paf.ComputeStats(ctx, strings.NewReader(statsPAF), paf.WithPAFOptions(paf.WithBatchSize(2)))
	if err != nil {
		t.Fatal(err)
	}
	if s.Records != 4 || s.FilteredOut != 0 {
		t.Fatalf("Records=%d FilteredOut=%d, want 4, 0", s.Records, s.FilteredOut)
	}
	if s.Forward != 3 || s.Reverse != 1 {
		t.Fatalf("Forward=%d Reverse=%d, want 3, 1", s.Forward, s.Reverse)
	}
	if s.Primary != 1 || s.Secondary != 1 || s.Inversion != 1 {
		t.Fatalf("Primary=%d Secondary=%d Inversion=%d, want 1,1,1", s.Primary, s.Secondary, s.Inversion)
	}
	if s.MinQueryLength != 250 || s.MaxQueryLength != 1000 {
		t.Fatalf("QueryLength min/max = %d/%d", s.MinQueryLength, s.MaxQueryLength)
	}
	if s.MinAlignmentLength != 250 || s.MaxAlignmentLength != 1000 {
		t.Fatalf("AlignmentLength min/max = %d/%d", s.MinAlignmentLength, s.MaxAlignmentLength)
	}
	if math.Abs(s.MeanIdentity()-(2400.0/2550.0)) > 1e-9 {
		t.Fatalf("MeanIdentity() = %v", s.MeanIdentity())
	}
}

func TestStatsString(t *testing.T) {
	s, err := paf.ComputeStats(context.Background(), strings.NewReader(statsPAF))
	if err != nil {
		t.Fatal(err)
	}
	out := s.String()
	for _, want := range []string{"records: 4", "inversion=1", "mapq: min=0 max=60 median=20", "missing=1"} {
		if !strings.Contains(out, want) {
			t.Errorf("String() missing %q:\n%s", want, out)
		}
	}
}

func TestMapQQueries(t *testing.T) {
	ctx := context.Background()
	s, err := paf.ComputeStats(ctx, strings.NewReader(statsPAF))
	if err != nil {
		t.Fatal(err)
	}
	// MAPQ 255 (missing) is excluded from min/max/mean/median and counts.
	if s.MinMapQ != 0 || s.MaxMapQ != 60 || s.MapQMissing != 1 || s.MapQRecords() != 3 {
		t.Fatalf("MapQ min=%d max=%d missing=%d present=%d", s.MinMapQ, s.MaxMapQ, s.MapQMissing, s.MapQRecords())
	}
	if s.MedianMapQ() != 20 {
		t.Fatalf("MedianMapQ() = %d, want 20", s.MedianMapQ())
	}
	if math.Abs(s.MeanMapQ()-80.0/3) > 1e-9 {
		t.Fatalf("MeanMapQ() = %v, want 26.67", s.MeanMapQ())
	}
	if s.MapQHistogram[255] != 1 {
		t.Fatalf("MapQHistogram[255] = %d, want 1", s.MapQHistogram[255])
	}
	if got := s.CountMapQAtLeast(20); got != 2 {
		t.Fatalf("CountMapQAtLeast(20) = %d, want 2", got)
	}
	if got := s.CountMapQAtLeast(255); got != 0 {
		t.Fatalf("CountMapQAtLeast(255) = %d, want 0", got)
	}
	if got := s.CountMapQBelow(0); got != 0 {
		t.Fatalf("CountMapQBelow(0) = %d, want 0", got)
	}
	if got := s.CountMapQBetween(0, 255); got != 3 {
		t.Fatalf("CountMapQBetween(0, 255) = %d, want 3", got)
	}
	if got := s.CountMapQBelow(60); got != 2 {
		t.Fatalf("CountMapQBelow(60) = %d, want 2", got)
	}
	if got := s.CountMapQBetween(20, 60); got != 2 {
		t.Fatalf("CountMapQBetween(20, 60) = %d, want 2", got)
	}
}

func TestComputeStatsWithFilter(t *testing.T) {
	ctx := context.Background()

	// Filter via string expression.
	s, err := paf.ComputeStats(ctx, strings.NewReader(statsPAF), paf.WithFilterExpr("mapq=>=20 && mapq=<255"))
	if err != nil {
		t.Fatal(err)
	}
	if s.Records != 2 || s.FilteredOut != 2 {
		t.Fatalf("Records=%d FilteredOut=%d, want 2, 2", s.Records, s.FilteredOut)
	}
	if s.CountMapQAtLeast(60) != 1 || s.CountMapQBelow(60) != 1 {
		t.Fatalf("unexpected MapQ counts after filter: >=60:%d <60:%d", s.CountMapQAtLeast(60), s.CountMapQBelow(60))
	}
	if !strings.Contains(s.String(), "filtered out: 2") {
		t.Fatalf("expected filtered out count in String(): %s", s.String())
	}

	// Filter via pre-parsed boolexpr.T and ScanStats.
	expr, err := paf.ParseFilter("tname=chr1")
	if err != nil {
		t.Fatal(err)
	}
	sc := paf.NewScanner(strings.NewReader(statsPAF))
	defer sc.Close()
	s2, err := paf.ScanStats(ctx, sc, paf.WithFilter(expr))
	if err != nil {
		t.Fatal(err)
	}
	if s2.Records != 2 || s2.FilteredOut != 2 {
		t.Fatalf("ScanStats Records=%d FilteredOut=%d, want 2, 2", s2.Records, s2.FilteredOut)
	}

	// Empty filter expression includes all records.
	sAll, err := paf.ComputeStats(ctx, strings.NewReader(statsPAF), paf.WithFilterExpr(""))
	if err != nil {
		t.Fatal(err)
	}
	if sAll.Records != 4 || sAll.FilteredOut != 0 {
		t.Fatalf("empty filter: Records=%d FilteredOut=%d, want 4, 0", sAll.Records, sAll.FilteredOut)
	}

	// Invalid filter expression returns error.
	if _, err := paf.ComputeStats(ctx, strings.NewReader(statsPAF), paf.WithFilterExpr("bad=1")); err == nil {
		t.Fatal("expected error for invalid filter expression")
	}
}

func TestStatsMerge(t *testing.T) {
	ctx := context.Background()
	lines := strings.Split(strings.TrimSuffix(statsPAF, "\n"), "\n")

	s1, err := paf.ComputeStats(ctx, strings.NewReader(strings.Join(lines[:2], "\n")))
	if err != nil {
		t.Fatal(err)
	}
	s2, err := paf.ComputeStats(ctx, strings.NewReader(strings.Join(lines[2:], "\n")))
	if err != nil {
		t.Fatal(err)
	}
	full, err := paf.ComputeStats(ctx, strings.NewReader(statsPAF))
	if err != nil {
		t.Fatal(err)
	}

	var empty paf.Stats
	empty.Merge(nil)
	empty.Merge(&s1)
	empty.Merge(&s2)
	if empty != full {
		t.Fatalf("merged stats mismatch:\ngot:  %+v\nwant: %+v", empty, full)
	}
}

func TestStatsMissingAndZeroLength(t *testing.T) {
	ctx := context.Background()
	// Only missing MAPQs and a zero-length alignment block.
	input := "" +
		"r1\t100\t0\t0\t+\tc\t1000\t0\t0\t0\t0\t255\n" +
		"r2\t100\t0\t100\t+\tc\t1000\t0\t100\t90\t100\t255\n"
	s, err := paf.ComputeStats(ctx, strings.NewReader(input))
	if err != nil {
		t.Fatal(err)
	}
	if s.MapQRecords() != 0 || s.MeanMapQ() != 0 || s.MedianMapQ() != 0 || s.MinMapQ != 0 || s.MaxMapQ != 0 {
		t.Fatalf("unexpected MAPQ stats with all missing: %+v", s)
	}
	if s.ZeroLengthAlignments != 1 || s.MinIdentity != 0.9 || s.MaxIdentity != 0.9 {
		t.Fatalf("ZeroLength=%d identity min/max=%v/%v, want 1, 0.9/0.9", s.ZeroLengthAlignments, s.MinIdentity, s.MaxIdentity)
	}

	// Merging in either order must produce the same result as a single pass.
	lines := strings.Split(strings.TrimSuffix(input+statsPAF, "\n"), "\n")
	full, err := paf.ComputeStats(ctx, strings.NewReader(strings.Join(lines, "\n")))
	if err != nil {
		t.Fatal(err)
	}
	for split := range len(lines) + 1 {
		a, err := paf.ComputeStats(ctx, strings.NewReader(strings.Join(lines[:split], "\n")))
		if err != nil {
			t.Fatal(err)
		}
		b, err := paf.ComputeStats(ctx, strings.NewReader(strings.Join(lines[split:], "\n")))
		if err != nil {
			t.Fatal(err)
		}
		a.Merge(&b)
		if a != full {
			t.Fatalf("split %d: merged stats mismatch:\ngot:  %+v\nwant: %+v", split, a, full)
		}
	}
}
