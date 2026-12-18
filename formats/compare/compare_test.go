// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package compare_test

import (
	"math"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/compare"
)

func TestCompareANIShardedVsInMemory(t *testing.T) {
	ctx := t.Context()
	// A is paf-ani fraction TSV; B is skani percentage TSV.
	tsvA := strings.Join([]string{
		"reference\tquery\tC\tI_local\tI_global",
		"ref1\tq1\t0.80\t0.98\t0.784",
		"ref1\tq2\t0.90\t0.95\t0.855",
		"ref2\tq1\t0.50\t0.90\t0.450",
		"ref2\tq1\t0.50\t0.90\t0.450", // duplicate pair in A
		"ref3\tq3\t0.75\t0.92\t0.690", // only in A
	}, "\n") + "\n"

	skaniB := strings.Join([]string{
		"Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query",
		"ref1\tq1\t98.0\t78.0\t80.0",
		"ref1\tq2\t94.0\t88.0\t85.0",
		"ref2\tq1\t92.5\t60.0\t60.0",
		"ref4\tq4\t99.1\t95.0\t95.0", // only in B
	}, "\n") + "\n"

	for _, shards := range []int{1, 8} {
		var cbCount int
		res, err := compare.ANI(ctx, strings.NewReader(tsvA), strings.NewReader(skaniB),
			compare.WithANIShards(shards),
			compare.WithANIWorkers(3),
			compare.WithANIThreshold(1.5),
			compare.WithAFThreshold(4.0),
			compare.WithANIPairCallback(func(compare.ANIPair) error {
				cbCount++
				return nil
			}),
		)
		if err != nil {
			t.Fatalf("shards=%d compare.ANI failed: %v", shards, err)
		}
		assertANICompareResult(t, shards, res, cbCount)
	}
}

func assertANICompareResult(t *testing.T, shards int, res *compare.ANIResult, cbCount int) {
	t.Helper()
	if res.SharedPairs != 3 || res.OnlyAPairs != 1 || res.OnlyBPairs != 1 || res.DuplicatePairsA != 1 {
		t.Fatalf("shards=%d pair counts mismatch: %+v", shards, res)
	}
	if cbCount != 5 {
		t.Fatalf("shards=%d callback count = %d, want 5", shards, cbCount)
	}
	if math.Abs(res.PairJaccard-0.6) > 1e-6 {
		t.Fatalf("shards=%d jaccard = %v, want 0.6", shards, res.PairJaccard)
	}
	if res.ANI.Count != 3 || res.ANI.ExceedingThreshold != 1 || math.Abs(res.ANI.MAE-3.5/3.0) > 1e-6 {
		t.Fatalf("shards=%d ANI stats mismatch: %+v", shards, res.ANI)
	}
	if res.AlignFractionQuery.ExceedingThreshold != 2 {
		t.Fatalf("shards=%d AF query exceeding = %d, want 2", shards, res.AlignFractionQuery.ExceedingThreshold)
	}
	if len(res.TopOutliers) == 0 || res.TopOutliers[0].Reference != "ref2" || res.TopOutliers[0].Query != "q1" {
		t.Fatalf("shards=%d unexpected top outlier: %+v", shards, res.TopOutliers)
	}
}

func TestCompareAlignmentsPAFVsDelta(t *testing.T) {
	ctx := t.Context()
	// PAF A:
	// - ref1/q1 split into two overlapping intervals covering [0, 200) on ref and [0, 200) on q (+ strand)
	// - ref2/q1 covers [0, 100) on - strand (vs + strand in delta B)
	// - ref3/q3 only in A
	pafA := strings.Join([]string{
		"q1\t500\t0\t120\t+\tref1\t1000\t0\t120\t110\t120\t60\tde:f:0.01",
		"q1\t500\t100\t200\t+\tref1\t1000\t100\t200\t95\t100\t60\tde:f:0.01",
		"q1\t500\t10\t110\t-\tref2\t1000\t0\t100\t90\t100\t60",
		"q3\t400\t0\t100\t+\tref3\t400\t0\t100\t100\t100\t60",
	}, "\n") + "\n"

	// Delta B:
	// - ref1/q1 single block covering [0, 200) identically on ref and q (+ strand)
	// - ref2/q1 covering [50, 150) on + strand (50% shared -> union=150, shared=50 => Jaccard=1/3)
	// - ref4/q4 only in B
	deltaB := `ref.fa qry.fa
NUCMER
>ref1 q1 1000 500
1 200 1 200 2 2 0
0
>ref2 q1 1000 500
51 150 61 160 5 5 0
0
>ref4 q4 400 400
1 100 1 100 0 0 0
0
`

	for _, shards := range []int{1, 8} {
		pairs := make(map[string]compare.AlignPair)
		res, err := compare.Alignments(ctx, strings.NewReader(pafA), strings.NewReader(deltaB),
			compare.WithAlignShards(shards),
			compare.WithAlignWorkers(2),
			compare.WithAlignPairCallback(func(p compare.AlignPair) error {
				pairs[p.Reference+"/"+p.Query] = p
				return nil
			}),
		)
		if err != nil {
			t.Fatalf("shards=%d compare.Alignments failed: %v", shards, err)
		}
		assertAlignCompareResult(t, shards, res, pairs)
	}
}

func assertAlignCompareResult(t *testing.T, shards int, res *compare.AlignResult, pairs map[string]compare.AlignPair) {
	t.Helper()
	if res.FormatA != compare.AlignFormatPAF || res.FormatB != compare.AlignFormatDelta {
		t.Fatalf("shards=%d formats = (%s, %s), want (paf, delta)", shards, res.FormatA, res.FormatB)
	}
	if res.SharedPairs != 2 || res.OnlyAPairs != 1 || res.OnlyBPairs != 1 {
		t.Fatalf("shards=%d pair counts = %+v", shards, res)
	}
	if res.StrandAgree != 1 || res.StrandDisagree != 1 {
		t.Fatalf("shards=%d strand counts = (%d, %d), want (1, 1)", shards, res.StrandAgree, res.StrandDisagree)
	}
	assertSharedAlignPairDetails(t, pairs, res.TopOutliers)
}

func assertSharedAlignPairDetails(t *testing.T, pairs map[string]compare.AlignPair, outliers []compare.AlignPair) {
	t.Helper()
	p1 := pairs["ref1/q1"]
	if math.Abs(p1.RefJaccard-1.0) > 1e-6 || math.Abs(p1.QueryJaccard-1.0) > 1e-6 {
		t.Fatalf("ref1/q1 should have Jaccard 1.0 across split PAF blocks, got %+v", p1)
	}
	if math.Abs(p1.IdentityA-0.99) > 0.005 || math.Abs(p1.IdentityB-0.99) > 1e-6 {
		t.Fatalf("ref1/q1 identities mismatch (use-dv): %+v", p1)
	}
	p2 := pairs["ref2/q1"]
	if math.Abs(p2.RefJaccard-50.0/150.0) > 1e-6 || p2.StrandA != "-" || p2.StrandB != "+" {
		t.Fatalf("ref2/q1 unexpected interval/strand comparison: %+v", p2)
	}
	if len(outliers) == 0 || outliers[0].Reference != "ref2" {
		t.Fatalf("unexpected alignment top outlier: %+v", outliers)
	}
}

func TestCompareFilters(t *testing.T) {
	ctx := t.Context()
	pafA := "q1\t500\t0\t200\t+\tref1\t1000\t0\t200\t198\t200\t60\nq2\t500\t0\t50\t+\tref2\t1000\t0\t50\t40\t50\t60\n"
	deltaB := "r.fa q.fa\nNUCMER\n>ref1 q1 1000 500\n1 200 1 200 2 2 0\n0\n>ref2 q2 1000 500\n1 50 1 50 10 10 0\n0\n"

	res, err := compare.Alignments(ctx, strings.NewReader(pafA), strings.NewReader(deltaB),
		compare.WithAlignFilterExprA("alen=>=100"),
		compare.WithAlignFilterExprB("identity=>=0.90"),
	)
	if err != nil {
		t.Fatalf("filtered CompareAlignments: %v", err)
	}
	if res.FilteredOutA != 1 || res.FilteredOutB != 1 || res.SharedPairs != 1 || res.OnlyAPairs != 0 || res.OnlyBPairs != 0 {
		t.Fatalf("unexpected filtered counts: %+v", res)
	}
}
