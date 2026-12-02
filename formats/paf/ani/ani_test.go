// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"compress/gzip"
	"context"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/bio/formats/paf"
)

func filterLISRef(blocks []Block, useQuery bool) []Block {
	n := len(blocks)
	if n <= 1 {
		return slices.Clone(blocks)
	}
	sorted := slices.Clone(blocks)
	slices.SortFunc(sorted, func(a, b Block) int {
		sa, ea := blockSpan(a, useQuery)
		sb, eb := blockSpan(b, useQuery)
		if c := cmp.Compare(sa, sb); c != 0 {
			return c
		}
		return cmp.Compare(eb, ea)
	})
	dp := make([]float64, n)
	prev := make([]int, n)
	idy := make([]float64, n)
	starts := make([]int64, n)
	ends := make([]int64, n)
	for i, b := range sorted {
		starts[i], ends[i] = blockSpan(b, useQuery)
		if b.Alen > 0 {
			idy[i] = float64(b.Matches) / float64(b.Alen)
		}
		dp[i] = float64(b.Matches)
		prev[i] = -1
	}
	bestIdx, bestScore := 0, dp[0]
	for i := 1; i < n; i++ {
		si, ei := starts[i], ends[i]
		scoreI := float64(sorted[i].Matches)
		for j := range i {
			ej := ends[j]
			if ej >= ei {
				continue
			}
			var penalty float64
			if ej > si {
				penalty = float64(ej-si) * max(idy[i], idy[j])
			}
			if cand := dp[j] + scoreI - penalty; cand > dp[i] {
				dp[i] = cand
				prev[i] = j
			}
		}
		if dp[i] > bestScore {
			bestScore = dp[i]
			bestIdx = i
		}
	}
	var out []Block
	for cur := bestIdx; cur != -1; cur = prev[cur] {
		out = append(out, sorted[cur])
	}
	slices.Reverse(out)
	return out
}

func lisChainScore(blocks []Block, useQuery bool) float64 {
	if len(blocks) == 0 {
		return 0
	}
	score := float64(blocks[0].Matches)
	for i := 1; i < len(blocks); i++ {
		_, pe := blockSpan(blocks[i-1], useQuery)
		cs, _ := blockSpan(blocks[i], useQuery)
		var penalty float64
		if pe > cs {
			var ip, ic float64
			if blocks[i-1].Alen > 0 {
				ip = float64(blocks[i-1].Matches) / float64(blocks[i-1].Alen)
			}
			if blocks[i].Alen > 0 {
				ic = float64(blocks[i].Matches) / float64(blocks[i].Alen)
			}
			penalty = float64(pe-cs) * max(ip, ic)
		}
		score += float64(blocks[i].Matches) - penalty
	}
	return score
}

func TestFilterLISMatchesReference(t *testing.T) {
	rng := rand.New(rand.NewPCG(42, 99)) // #nosec G404 -- deterministic test data
	for trial := range 500 {
		n := rng.IntN(40)
		blocks := make([]Block, n)
		for i := range n {
			s := rng.Int64N(200)
			l := rng.Int64N(80)
			rs := rng.Int64N(200)
			rl := rng.Int64N(80)
			alen := max(l, rl)
			var matches int64
			if alen > 0 {
				matches = rng.Int64N(alen + 1)
			}
			blocks[i] = Block{QStart: s, QEnd: s + l, RStart: rs, REnd: rs + rl, Matches: matches, Alen: alen}
		}
		for _, useQuery := range []bool{true, false} {
			got := filterLIS(blocks, useQuery)
			want := filterLISRef(blocks, useQuery)
			gs, ws := lisChainScore(got, useQuery), lisChainScore(want, useQuery)
			if math.Abs(gs-ws) > 1e-9 {
				t.Fatalf("trial %d useQuery=%v score mismatch: got=%v want=%v\ngot:  %+v\nwant: %+v",
					trial, useQuery, gs, ws, got, want)
			}
			for i := 1; i < len(got); i++ {
				ps, pe := blockSpan(got[i-1], useQuery)
				cs, ce := blockSpan(got[i], useQuery)
				if cs < ps || pe >= ce {
					t.Fatalf("trial %d useQuery=%v invalid LIS chain order at %d: prev=[%d,%d) cur=[%d,%d)",
						trial, useQuery, i, ps, pe, cs, ce)
				}
			}
		}
	}
}

func TestComputePairwiseANI(t *testing.T) {
	pafData := "" +
		"qry1\t1000\t0\t500\t+\tref1\t2000\t0\t500\t400\t500\t60\tde:f:0.05\tdv:f:0.20\n" +
		"qry1\t1000\t450\t1000\t+\tref1\t2000\t450\t1000\t500\t550\t60\tdv:f:0.10\n" +
		"qry1\t1000\t100\t150\t+\tref1\t2000\t100\t150\t10\t50\t60\tdv:f:0.80\n" +
		"qry2\t500\t0\t250\t-\tref2\t1000\t200\t450\t200\t250\t60\n"

	results, summary, err := Compute(context.Background(), strings.NewReader(pafData))
	if err != nil {
		t.Fatal(err)
	}
	if summary.Alignments != 4 || summary.CandidatePairs != 2 || summary.PairsWritten != 2 {
		t.Fatalf("unexpected summary: %+v", summary)
	}
	if len(results) != 2 || results[0].Reference != "ref1" || results[1].Reference != "ref2" {
		t.Fatalf("unexpected results order/len: %+v", results)
	}

	r1 := results[0]
	wantLocal := 970.0 / 1050.0
	if math.Abs(r1.Coverage-1.0) > 1e-9 || math.Abs(r1.IdentityLocal-wantLocal) > 1e-9 || math.Abs(r1.IdentityGlobal-wantLocal) > 1e-9 {
		t.Fatalf("unexpected ref1/qry1 result: %+v (wantLocal=%v)", r1, wantLocal)
	}
	if math.Abs(r1.RefCoverage-0.5) > 1e-9 || r1.AlignedBases != 1000 {
		t.Fatalf("unexpected ref coverage: %+v", r1)
	}
}

func TestResultFormattingAndConversion(t *testing.T) {
	pafData := "qry2\t500\t0\t250\t-\tref2\t1000\t200\t450\t200\t250\t60\n"
	results, _, err := Compute(context.Background(), strings.NewReader(pafData))
	if err != nil || len(results) != 1 {
		t.Fatalf("Compute failed: err=%v len=%d", err, len(results))
	}
	r := results[0]
	if math.Abs(r.Coverage-0.5) > 1e-9 || math.Abs(r.IdentityLocal-0.8) > 1e-9 || math.Abs(r.IdentityGlobal-0.4) > 1e-9 {
		t.Fatalf("unexpected ref2/qry2 result: %+v", r)
	}
	aniRec := r.ToANI()
	if aniRec.Query != "qry2" || aniRec.Reference != "ref2" || math.Abs(aniRec.ANI-80.0) > 1e-9 || math.Abs(aniRec.AlignFractionQuery-50.0) > 1e-9 {
		t.Fatalf("unexpected ToANI: %+v", aniRec)
	}
	if line := string(r.AppendTSV(nil)); line != "ref2\tqry2\t0.500000\t0.800000\t0.400000" {
		t.Fatalf("unexpected TSV line: %q", line)
	}
}

func TestComputeOptionsAndLargeCoords(t *testing.T) {
	// Disable use-dv and delta-filter, plus > 4 GiB base counts (uint32 overflow regression check).
	bigLen := int64(5_000_000_000)
	pafData := "" +
		"q\t5000000000\t0\t3000000000\t+\tr\t5000000000\t0\t3000000000\t2900000000\t3000000000\t60\tdv:f:0.5\n" +
		"q\t5000000000\t3000000000\t5000000000\t+\tr\t5000000000\t3000000000\t5000000000\t1900000000\t2000000000\t60\tdv:f:0.5\n"

	ctx := context.Background()
	res, _, err := Compute(ctx, strings.NewReader(pafData), WithUseDivergence(false), WithDeltaFilter(false), WithMinCoverage(0.9), WithMinIdentity(0.9))
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != 1 || res[0].AlignedBases != bigLen || math.Abs(res[0].IdentityLocal-0.96) > 1e-9 {
		t.Fatalf("large-coord ANI mismatch: %+v", res)
	}

	// Filtering + Stream callback + invalid option checks.
	var streamed []Result
	var progCalled bool
	sum, err := Stream(ctx, strings.NewReader(pafData), func(r Result) error {
		streamed = append(streamed, r)
		return nil
	}, WithFilterExpr("alen=>=2500000000"), WithPAFOptions(paf.WithBufferSize(4096)), WithProgress(func(Progress) { progCalled = true }, 1))
	if err != nil {
		t.Fatal(err)
	}
	if !progCalled || sum.FilteredOut != 1 || len(streamed) != 1 || streamed[0].AlignedBases != 3_000_000_000 {
		t.Fatalf("filtered stream mismatch: sum=%+v streamed=%+v prog=%v", sum, streamed, progCalled)
	}

	if _, _, err := Compute(ctx, strings.NewReader(""), WithMinCoverage(1.5)); err == nil {
		t.Fatal("expected error for invalid min-coverage")
	}
	if _, _, err := Compute(ctx, strings.NewReader(""), WithMinIdentity(-0.1)); err == nil {
		t.Fatal("expected error for invalid min-identity")
	}
}

func TestOpenSequencesFormats(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()

	// FASTA with a >4 MiB unwrapped sequence (verifies no truncation).
	longSeq := strings.Repeat("ACGT", 1_100_000) // 4.4 MiB on one line
	faGzPath := filepath.Join(dir, "seqs.fa.gz")
	f, err := os.Create(faGzPath)
	if err != nil {
		t.Fatal(err)
	}
	gw := gzip.NewWriter(f)
	_, wErr := gw.Write([]byte(">chr1\n" + longSeq + "\n>chr2\nACGTACGT\n>unaligned\nTTTT\n"))
	if closeErr := gw.Close(); wErr != nil || closeErr != nil || f.Close() != nil {
		t.Fatal(wErr, closeErr)
	}

	stFA, err := OpenSequences(ctx, faGzPath)
	if err != nil {
		t.Fatal(err)
	}
	if stFA.Len() != 3 || stFA.lengths[0] != int64(len(longSeq)) {
		t.Fatalf("unexpected FASTA sequence lengths: %+v", stFA.lengths)
	}

	faiPath := filepath.Join(dir, "seqs.fa.fai")
	if err := os.WriteFile(faiPath, []byte("chr1\t100\t6\t50\t51\nchr2\t200\t120\t50\t51\nunaligned\t50\n"), 0o600); err != nil {
		t.Fatal(err)
	}
	stFAI, err := OpenSequences(ctx, faiPath)
	if err != nil || stFAI.Len() != 3 || stFAI.lengths[1] != 200 || stFAI.lengths[2] != 50 {
		t.Fatalf("unexpected FAI table: err=%v st=%+v", err, stFAI)
	}
}

func TestComputeWithFIDXAndSelfDiagonals(t *testing.T) {
	ctx := context.Background()
	dir := t.TempDir()
	idx, err := index.Build(ctx, strings.NewReader(">chr1\nACGT\n>chr2\nGGGG\n>unaligned\nTT\n"), index.WithMode(index.ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	fidxPath := filepath.Join(dir, "seqs.fidx")
	if err := idx.Save(fidxPath); err != nil {
		t.Fatal(err)
	}
	stFIDX, err := OpenSequences(ctx, fidxPath)
	if err != nil {
		t.Fatal(err)
	}
	if stFIDX.Len() != 3 || stFIDX.lengths[0] != 4 || stFIDX.lengths[2] != 2 {
		t.Fatalf("unexpected FIDX seq table: %+v", stFIDX)
	}

	pafData := "" +
		"chr2\t4\t0\t4\t+\tchr1\t4\t0\t4\t4\t4\t60\n" +
		"ghost\t4\t0\t4\t+\tchr1\t4\t0\t4\t4\t4\t60\n"
	res, sum, err := Compute(ctx, strings.NewReader(pafData), WithSequences(stFIDX))
	if err != nil {
		t.Fatal(err)
	}
	if sum.UnknownSeqs != 1 || sum.SelfDiagonalsAdded != 3 || len(res) != 4 {
		t.Fatalf("unexpected sequence-table summary/results: sum=%+v res=%+v", sum, res)
	}
}
