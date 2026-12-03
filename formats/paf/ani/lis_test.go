// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"compress/gzip"
	"context"
	"fmt"
	"io"
	"math/rand/v2"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strings"
	"testing"
)

// paf2aniFilterLIS is a verbatim port of filterLIS from MobMess's paf2ani
// (tools/paf2ani/main.go), with uint32 replaced by int64. It sorts blocks in
// place and returns the chain last block first.
func paf2aniFilterLIS(blocks []Block, useQuery bool) []Block {
	n := len(blocks)
	if n <= 1 {
		return blocks
	}
	getSpan := func(b Block) (int64, int64) {
		if useQuery {
			return b.QStart, b.QEnd
		}
		return b.RStart, b.REnd
	}
	sort.Slice(blocks, func(i, j int) bool {
		si, ei := getSpan(blocks[i])
		sj, ej := getSpan(blocks[j])
		if si == sj {
			return ei > ej
		}
		return si < sj
	})
	dp := make([]float64, n)
	prev := make([]int, n)
	idy := make([]float64, n)
	starts := make([]int64, n)
	ends := make([]int64, n)
	for i := range n {
		starts[i], ends[i] = getSpan(blocks[i])
		if blocks[i].Alen > 0 {
			idy[i] = float64(blocks[i].Matches) / float64(blocks[i].Alen)
		}
		dp[i] = float64(blocks[i].Matches)
		prev[i] = -1
	}
	bestIdx := 0
	bestScore := dp[0]
	for i := 1; i < n; i++ {
		si, ei := starts[i], ends[i]
		scoreI := float64(blocks[i].Matches)
		for j := range i {
			ej := ends[j]
			if ej >= ei {
				continue
			}
			var penalty float64
			if ej > si {
				overlap := float64(ej - si)
				maxIdy := idy[i]
				if idy[j] > maxIdy {
					maxIdy = idy[j]
				}
				penalty = overlap * maxIdy
			}
			cand := dp[j] + scoreI - penalty
			if cand > dp[i] {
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
		out = append(out, blocks[cur])
	}
	return out
}

// paf2aniKept returns the blocks kept by paf2ani's delta filter, -q then -r.
func paf2aniKept(blocks []Block) []Block {
	b := paf2aniFilterLIS(slices.Clone(blocks), true)
	return paf2aniFilterLIS(b, false)
}

func keptBlocks(blocks []Block, kept []bool) []Block {
	var out []Block
	for i, b := range blocks {
		if kept[i] {
			out = append(out, b)
		}
	}
	return out
}

// canonical returns blocks without their positions, sorted, so that sets of
// blocks can be compared.
func canonical(blocks []Block) []Block {
	out := make([]Block, len(blocks))
	for i, b := range blocks {
		b.seq = 0
		out[i] = b
	}
	slices.SortFunc(out, func(a, b Block) int {
		for _, c := range []int{
			cmp.Compare(a.QStart, b.QStart), cmp.Compare(a.QEnd, b.QEnd),
			cmp.Compare(a.RStart, b.RStart), cmp.Compare(a.REnd, b.REnd),
			cmp.Compare(a.Matches, b.Matches), cmp.Compare(a.Alen, b.Alen),
		} {
			if c != 0 {
				return c
			}
		}
		return 0
	})
	return out
}

// randomBlocks returns n blocks. With ties, coordinates and matches come
// from small sets so that equal spans and equal scores are common, as they
// are for repeats in real data.
func randomBlocks(rng *rand.Rand, n int, ties bool) []Block {
	blocks := make([]Block, n)
	for i := range blocks {
		var qs, rs, l, m int64
		if ties {
			qs, rs = 10*rng.Int64N(20), 10*rng.Int64N(20)
			l = 10 * (1 + rng.Int64N(4))
			m = l - rng.Int64N(3)
		} else {
			qs, rs = rng.Int64N(5000), rng.Int64N(5000)
			l = 50 + rng.Int64N(2000)
			m = l - rng.Int64N(l/10+1)
		}
		blocks[i] = Block{QStart: qs, QEnd: qs + l, RStart: rs, REnd: rs + l, Matches: m, Alen: l, seq: int64(i)}
	}
	return blocks
}

// pairChainScore returns paf2ani's score of a chain, given in order.
func pairChainScore(chain []Block, useQuery bool) float64 {
	var score float64
	for i, b := range chain {
		score += float64(b.Matches)
		if i == 0 {
			continue
		}
		_, pe := blockSpan(chain[i-1], useQuery)
		s, _ := blockSpan(b, useQuery)
		if pe > s {
			pi := float64(chain[i-1].Matches) / float64(chain[i-1].Alen)
			bi := float64(b.Matches) / float64(b.Alen)
			score -= float64(pe-s) * max(pi, bi)
		}
	}
	return score
}

func chainOf(blocks []Block, idx []int) []Block {
	out := make([]Block, len(idx))
	for i, k := range idx {
		out[len(idx)-1-i] = blocks[k] // idx is last block first
	}
	return out
}

func TestPairKeptInputMatchesPAF2ANI(t *testing.T) {
	rng := rand.New(rand.NewPCG(42, 99)) // #nosec G404 -- deterministic test data
	for trial := range 4000 {
		blocks := randomBlocks(rng, 2+rng.IntN(30), trial%2 == 0)
		got := canonical(keptBlocks(blocks, pairKept(blocks, TieInput, nil)))
		want := canonical(paf2aniKept(blocks))
		if !slices.Equal(got, want) {
			t.Fatalf("trial %d: kept blocks differ from paf2ani:\ninput: %+v\ngot:   %+v\nwant:  %+v", trial, blocks, got, want)
		}
	}
}

func TestPairLISTieBreaksKeepTheBestScore(t *testing.T) {
	rng := rand.New(rand.NewPCG(1, 2)) // #nosec G404 -- deterministic test data
	for trial := range 2000 {
		blocks := randomBlocks(rng, 2+rng.IntN(30), trial%2 == 0)
		all := make([]int, len(blocks))
		for i := range all {
			all[i] = i
		}
		for _, useQuery := range []bool{true, false} {
			want := pairChainScore(chainOf(blocks, pairLIS(blocks, all, useQuery, TieInput, nil)), useQuery)
			for _, ties := range []TieBreak{TieOrdered, TieRandom} {
				r := rand.New(rand.NewPCG(uint64(trial), 7)) // #nosec G404 -- deterministic test data
				got := pairChainScore(chainOf(blocks, pairLIS(blocks, all, useQuery, ties, r)), useQuery)
				if got != want {
					t.Fatalf("trial %d %v useQuery=%v: chain score %v, want %v", trial, ties, useQuery, got, want)
				}
			}
		}
	}
}

func TestPairKeptOrderedIgnoresInputOrder(t *testing.T) {
	rng := rand.New(rand.NewPCG(3, 4)) // #nosec G404 -- deterministic test data
	for trial := range 2000 {
		blocks := distinctBlocks(randomBlocks(rng, 2+rng.IntN(30), true))
		want := canonical(keptBlocks(blocks, pairKept(blocks, TieOrdered, nil)))
		shuffled := slices.Clone(blocks)
		rng.Shuffle(len(shuffled), func(i, j int) { shuffled[i], shuffled[j] = shuffled[j], shuffled[i] })
		for i := range shuffled {
			shuffled[i].seq = int64(i)
		}
		if got := canonical(keptBlocks(shuffled, pairKept(shuffled, TieOrdered, nil))); !slices.Equal(got, want) {
			t.Fatalf("trial %d: kept blocks depend on input order:\ngot:  %+v\nwant: %+v", trial, got, want)
		}
	}
}

// distinctBlocks removes blocks identical to an earlier one, since only the
// input order can distinguish those.
func distinctBlocks(blocks []Block) []Block {
	seen := map[Block]bool{}
	var out []Block
	for _, b := range blocks {
		k := b
		k.seq = 0
		if !seen[k] {
			seen[k] = true
			b.seq = int64(len(out))
			out = append(out, b)
		}
	}
	return out
}

func TestPairKeptRandom(t *testing.T) {
	// Three identical, equally good alternatives for the second block.
	blocks := []Block{
		{QStart: 0, QEnd: 100, RStart: 0, REnd: 100, Matches: 100, Alen: 100, seq: 0},
		{QStart: 200, QEnd: 300, RStart: 200, REnd: 300, Matches: 90, Alen: 100, seq: 1},
		{QStart: 200, QEnd: 300, RStart: 200, REnd: 300, Matches: 90, Alen: 100, seq: 2},
		{QStart: 200, QEnd: 300, RStart: 200, REnd: 300, Matches: 90, Alen: 100, seq: 3},
	}
	ordered := pairKept(blocks, TieOrdered, nil)
	if !slices.Equal(ordered, []bool{true, true, false, false}) {
		t.Errorf("ordered: got %v", ordered)
	}
	chosen := map[string]bool{}
	for seed := range uint64(50) {
		kept := pairKept(blocks, TieRandom, rand.New(rand.NewPCG(seed, 0)))  // #nosec G404 -- deterministic test data
		again := pairKept(blocks, TieRandom, rand.New(rand.NewPCG(seed, 0))) // #nosec G404 -- deterministic test data
		if !slices.Equal(kept, again) {
			t.Fatalf("seed %d: not reproducible: %v, %v", seed, kept, again)
		}
		if n := countTrue(kept); n != 2 || !kept[0] {
			t.Fatalf("seed %d: got %v", seed, kept)
		}
		chosen[fmt.Sprint(kept)] = true
	}
	if len(chosen) != 3 {
		t.Errorf("random tie-breaks chose %v, want all three alternatives", chosen)
	}
}

func countTrue(b []bool) int {
	n := 0
	for _, v := range b {
		if v {
			n++
		}
	}
	return n
}

func readGzipLines(t *testing.T, path string) []string {
	t.Helper()
	f, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		t.Fatal(err)
	}
	data, err := io.ReadAll(gz)
	if err != nil {
		t.Fatal(err)
	}
	return strings.Split(strings.TrimSuffix(string(data), "\n"), "\n")
}

// TestPAF2ANIGolden checks that with TieInput the results are exactly those
// of paf2ani, on input with many ties, and that the tie-breaks matter.
func TestPAF2ANIGolden(t *testing.T) {
	ctx := context.Background()
	dir := filepath.Join("testdata", "paf2ani")
	lens, err := os.Open(filepath.Join(dir, "seqs.fa.len"))
	if err != nil {
		t.Fatal(err)
	}
	defer lens.Close()
	seqs, err := ReadFAI(lens)
	if err != nil {
		t.Fatal(err)
	}
	pafData := strings.Join(readGzipLines(t, filepath.Join(dir, "ties.paf.gz")), "\n")

	rows := func(opts ...Option) []string {
		res, _, err := Compute(ctx, strings.NewReader(pafData), append([]Option{WithSequences(seqs)}, opts...)...)
		if err != nil {
			t.Fatal(err)
		}
		out := []string{strings.TrimSuffix(TSVHeader, "\n")}
		for _, r := range res {
			out = append(out, string(r.AppendTSV(nil)))
		}
		slices.Sort(out)
		return out
	}
	for _, tc := range []struct {
		golden string
		useDv  bool
	}{
		{"paf2ani.tsv.gz", true},
		{"paf2ani-nodv.tsv.gz", false},
	} {
		want := readGzipLines(t, filepath.Join(dir, tc.golden))
		slices.Sort(want)
		if got := rows(WithTieBreak(TieInput), WithUseDivergence(tc.useDv), WithWorkers(3)); !slices.Equal(got, want) {
			t.Errorf("%s: TieInput results differ from paf2ani", tc.golden)
		}
		if got := rows(WithTieBreak(TieOrdered), WithUseDivergence(tc.useDv)); slices.Equal(got, want) {
			t.Errorf("%s: TieOrdered gives paf2ani's results; the fixture does not exercise ties", tc.golden)
		}
	}
}
