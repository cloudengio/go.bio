// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"context"
	"math/rand/v2"
	"slices"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/paf"
)

// passMUMmer is a direct port of the dynamic programming loop of MUMmer's
// flagQLIS and flagRLIS, comparing each block with all of its predecessors.
func passMUMmer(st *mummerState) {
	lis, lo, hi := st.lis, st.lo, st.hi
	for i := range lis {
		if lis[i].used {
			continue
		}
		leni := hi[i] - lo[i] + 1
		lis[i] = mummerEntry{score: st.base[st.ord[i]], from: -1}
		for j := range i {
			if lis[j].used {
				continue
			}
			if lis[j].from >= 0 && hi[lis[j].from] >= lo[i] {
				continue
			}
			lenj := hi[j] - lo[j] + 1
			olap := max(hi[j]-lo[i]+1, 0)
			diff := lis[j].diff + diffAligns(st.blocks[st.ord[i]], st.blocks[st.ord[j]])
			score := scoreLocal(lis[j].score, leni, lenj, olap, st.idy[st.ord[i]], st.maxOverlap)
			if score > lis[i].score || (score == lis[i].score && diff < lis[i].diff) {
				lis[i].from, lis[i].score, lis[i].diff = j, score, diff
			}
		}
	}
}

func TestMUMmerPassMatchesMUMmerLoop(t *testing.T) {
	rng := rand.New(rand.NewPCG(5, 6)) // #nosec G404 -- deterministic test data
	defer func() { mummerPass = (*mummerState).pass }()
	for trial := range 3000 {
		blocks := randomBlocks(rng, 1+rng.IntN(40), trial%2 == 0)
		p := mummerParams{
			ties:       []TieBreak{TieOrdered, TieRandom, TieInput}[trial%3],
			maxOverlap: []float32{100, 50, 10, 0}[trial%4],
			epsilon:    []float32{-1, 0, 5}[trial%3],
		}
		for _, useQuery := range []bool{true, false} {
			mummerPass = (*mummerState).pass
			got := mummerLIS(blocks, useQuery, p, rand.New(rand.NewPCG(uint64(trial), 1))) // #nosec G404 -- deterministic test data
			mummerPass = passMUMmer
			want := mummerLIS(blocks, useQuery, p, rand.New(rand.NewPCG(uint64(trial), 1))) // #nosec G404 -- deterministic test data
			slices.Sort(got)
			slices.Sort(want)
			if !slices.Equal(got, want) {
				t.Fatalf("trial %d %+v useQuery=%v: got %v, want %v\nblocks: %+v", trial, p, useQuery, got, want, blocks)
			}
		}
	}
}

func TestMUMmerArithmetic(t *testing.T) {
	// (10 - 1) / 10 in float32 is 0.9f; *100 and /100 round trip through
	// float64 as delta-filter does.
	if got, want := mummerIdentity(Block{Matches: 9, Alen: 10}), float32(float64(float32(float64(float32(0.9))*100.0))/100.0); got != want {
		t.Errorf("identity: got %v, want %v", got, want)
	}
	// 1000 * 0.9^2 = 810, truncated from 809.99... in double.
	idy := mummerIdentity(Block{Matches: 9, Alen: 10})
	x := float64(idy)
	if got, want := scoreLocal(0, 1000, 0, 0, idy, 100), int64(1000*(x*x)); got != want {
		t.Errorf("score: got %v, want %v", got, want)
	}
	if got := scoreLocal(500, 100, 100, 60, 1, 50); got != -1 {
		t.Errorf("overlap of 60%% with maximum 50%%: got %v, want -1", got)
	}
	if got := scoreLocal(500, 100, 100, 50, 1, 50); got != 550 {
		t.Errorf("overlap of 50%% with maximum 50%%: got %v, want 550", got)
	}
}

const scopePAF = "" +
	// q aligns to r1 and, less well, to r2 over the same part of q.
	"q\t1000\t0\t800\t+\tr1\t5000\t1000\t1800\t790\t800\t60\n" +
	"q\t1000\t0\t800\t+\tr2\t5000\t2000\t2800\t700\t800\t60\n" +
	// Two equally good alignments of p, to r3 and r4.
	"p\t1000\t0\t500\t+\tr3\t5000\t0\t500\t500\t500\t60\n" +
	"p\t1000\t0\t500\t+\tr4\t5000\t0\t500\t500\t500\t60\n"

func TestMUMmerScope(t *testing.T) {
	ctx := context.Background()
	pairs := func(res []Result) []string {
		var out []string
		for _, r := range res {
			out = append(out, r.Reference+"/"+r.Query)
		}
		return out
	}

	// paf2ani scoring filters each pair separately, so all pairs remain.
	res, sum, err := Compute(ctx, strings.NewReader(scopePAF))
	if err != nil {
		t.Fatal(err)
	}
	if got := pairs(res); !slices.Equal(got, []string{"r1/q", "r2/q", "r3/p", "r4/p"}) || sum.PairsDropped != 0 {
		t.Errorf("paf2ani: got %v, %+v", got, sum)
	}

	// MUMmer scoring filters each query sequence: q keeps only its better
	// alignment, to r1, and p one of its two equally good ones.
	res, sum, err = Compute(ctx, strings.NewReader(scopePAF), WithScoring(ScoringMUMmer))
	if err != nil {
		t.Fatal(err)
	}
	if got := pairs(res); !slices.Equal(got, []string{"r1/q", "r3/p"}) || sum.PairsDropped != 2 {
		t.Errorf("mummer: got %v, %+v", got, sum)
	}

	// With a non-negative epsilon, both of p's equivalent alignments are kept.
	res, _, err = Compute(ctx, strings.NewReader(scopePAF), WithScoring(ScoringMUMmer), WithEpsilon(0))
	if err != nil {
		t.Fatal(err)
	}
	if got := pairs(res); !slices.Equal(got, []string{"r1/q", "r3/p", "r4/p"}) {
		t.Errorf("mummer, epsilon 0: got %v", got)
	}

	// Random tie-breaks choose between r3 and r4, reproducibly for a seed.
	chosen := map[string]bool{}
	for seed := range uint64(20) {
		res, _, err := Compute(ctx, strings.NewReader(scopePAF), WithScoring(ScoringMUMmer), WithTieBreak(TieRandom), WithSeed(seed))
		if err != nil {
			t.Fatal(err)
		}
		again, _, _ := Compute(ctx, strings.NewReader(scopePAF), WithScoring(ScoringMUMmer), WithTieBreak(TieRandom), WithSeed(seed), WithWorkers(1))
		if !slices.Equal(pairs(res), pairs(again)) {
			t.Fatalf("seed %d: not reproducible: %v, %v", seed, pairs(res), pairs(again))
		}
		chosen[pairs(res)[1]] = true
	}
	if !chosen["r3/p"] || !chosen["r4/p"] {
		t.Errorf("random tie-breaks chose only %v", chosen)
	}
}

func TestDeltaFilterKeepsInputOrder(t *testing.T) {
	var recs []paf.T
	for rec, err := range paf.Iter(context.Background(), strings.NewReader(scopePAF)) {
		if err != nil {
			t.Fatal(err)
		}
		recs = append(recs, rec)
	}
	for _, tc := range []struct {
		scoring Scoring
		want    []bool
	}{
		{ScoringPAF2ANI, []bool{true, true, true, true}},
		{ScoringMUMmer, []bool{true, false, true, false}},
	} {
		kept, err := DeltaFilter(context.Background(), recs, WithScoring(tc.scoring))
		if err != nil {
			t.Fatal(err)
		}
		if !slices.Equal(kept, tc.want) {
			t.Errorf("%v: got %v, want %v", tc.scoring, kept, tc.want)
		}
	}
	if _, err := DeltaFilter(context.Background(), recs, WithMaxOverlap(101)); err == nil {
		t.Error("expected an error for max-overlap > 100")
	}
}
