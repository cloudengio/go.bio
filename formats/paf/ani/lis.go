// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"container/heap"
	"math"
	"math/rand/v2"
	"slices"
)

// Block represents a single alignment interval between a (reference, query)
// pair, in PAF's 0-based, half-open coordinates.
type Block struct {
	QStart  int64
	QEnd    int64
	RStart  int64
	REnd    int64
	Matches int64
	Alen    int64

	seq int64 // position of the alignment in its input, for tie-breaking
}

func blockSpan(b Block, useQuery bool) (int64, int64) {
	if useQuery {
		return b.QStart, b.QEnd
	}
	return b.RStart, b.REnd
}

// diffAligns is MUMmer's DiffAligns: the distance between the facing ends
// of two alignments, summed over both sequences. A smaller value means a
// tighter chain, and MUMmer uses it to break ties between equally scored
// chains. The expression is MUMmer's, in its 1-based, closed coordinates.
func diffAligns(i, j Block) int64 {
	axis := func(iLo, iHi, jLo, jHi int64) int64 {
		if jLo < iLo {
			return absInt64(jHi - iLo)
		}
		return absInt64(iHi - jLo)
	}
	return axis(i.RStart+1, i.REnd, j.RStart+1, j.REnd) +
		axis(i.QStart+1, i.QEnd, j.QStart+1, j.QEnd)
}

// compareBlocks orders blocks by all of their coordinates, matches and
// alignment length, and then by their position in the input, so that the
// order of blocks that differ in any respect does not depend on the input.
func compareBlocks(a, b Block) int {
	for _, c := range [...]int{
		cmp.Compare(a.QStart, b.QStart), cmp.Compare(a.QEnd, b.QEnd),
		cmp.Compare(a.RStart, b.RStart), cmp.Compare(a.REnd, b.REnd),
		cmp.Compare(b.Matches, a.Matches), cmp.Compare(a.Alen, b.Alen),
	} {
		if c != 0 {
			return c
		}
	}
	return cmp.Compare(a.seq, b.seq)
}

func absInt64(v int64) int64 {
	if v < 0 {
		return -v
	}
	return v
}

// pairLIS runs one pass of paf2ani's weighted longest increasing
// subsequence (LIS) over the blocks of a single (reference, query) pair:
// -q (useQuery) or -r. order gives the indices of the blocks to consider, in
// the order they are presented, which matters only for TieInput. pairLIS
// returns the indices of the chain it selects, last block first.
//
// The score of a chain is the sum of its blocks' matches, less, for each
// pair of consecutive blocks that overlap, the overlap times the higher of
// their identities; a block may not follow one that ends at or after its own
// end.
func pairLIS(blocks []Block, order []int, useQuery bool, ties TieBreak, rng *rand.Rand) []int {
	n := len(order)
	if n <= 1 {
		return slices.Clone(order)
	}
	s := slices.Clone(order)
	slices.SortFunc(s, func(a, b int) int { return comparePairBlocks(blocks[a], blocks[b], useQuery, ties) })

	dp := make([]float64, n)
	diff := make([]int64, n)
	prev := make([]int, n)
	idy := make([]float64, n)
	ends := make([]int64, n)
	for i, k := range s {
		b := blocks[k]
		_, ends[i] = blockSpan(b, useQuery)
		if b.Alen > 0 {
			idy[i] = float64(b.Matches) / float64(b.Alen)
		}
		dp[i] = float64(b.Matches)
		prev[i] = -1
	}
	runPairLISDP(blocks, s, useQuery, ends, idy, dp, diff, prev, ties)

	var out []int
	for cur := pairBest(dp, diff, ties, rng); cur != -1; cur = prev[cur] {
		out = append(out, s[cur])
	}
	return out
}

func runPairLISDP(blocks []Block, s []int, useQuery bool, ends []int64, idy, dp []float64, diff []int64, prev []int, ties TieBreak) {
	n := len(s)
	active := make(lisEndHeap, 0, min(n, 64))
	poolDP := math.Inf(-1)
	var pool []int

	consider := func(i, j int, si int64, scoreI float64) {
		var penalty float64
		if ends[j] > si {
			penalty = float64(ends[j]-si) * max(idy[i], idy[j])
		}
		cand := dp[j] + scoreI - penalty
		var d int64
		if ties != TieInput {
			d = diff[j] + diffAligns(blocks[s[i]], blocks[s[j]])
		}
		if pairBetter(cand, d, dp[i], diff[i], j, prev[i], ties) {
			dp[i], prev[i], diff[i] = cand, j, d
		}
	}

	heap.Push(&active, lisEndItem{end: ends[0], idx: 0})
	for i := 1; i < n; i++ {
		si, ei := blockSpan(blocks[s[i]], useQuery)
		for len(active) > 0 && active[0].end < si {
			j := heap.Pop(&active).(lisEndItem).idx
			poolDP, pool = updateDisjointPool(dp, j, poolDP, pool, ties)
		}
		scoreI := float64(blocks[s[i]].Matches)
		for _, j := range pool {
			consider(i, j, si, scoreI)
		}
		for _, item := range active {
			if ends[item.idx] < ei {
				consider(i, item.idx, si, scoreI)
			}
		}
		heap.Push(&active, lisEndItem{end: ei, idx: i})
	}
}

func updateDisjointPool(dp []float64, j int, poolDP float64, pool []int, ties TieBreak) (float64, []int) {
	// Keep every disjoint predecessor within floating-point rounding tolerance
	// of poolDP because dp[j1] and dp[j2] differing by a few ULPs can add
	// to the same float64 dp[j] + scoreI on a later block.
	const ulpTol = 1e-12
	if len(pool) == 0 {
		return dp[j], append(pool, j)
	}
	tol := ulpTol * (1 + math.Abs(max(dp[j], poolDP)))
	if dp[j] > poolDP+tol {
		return dp[j], append(pool[:0], j)
	}
	if dp[j] > poolDP {
		poolDP = dp[j]
		tol = ulpTol * (1 + math.Abs(poolDP))
		pool = slices.DeleteFunc(pool, func(k int) bool { return poolDP-dp[k] > tol })
		return poolDP, append(pool, j)
	}
	if poolDP-dp[j] > tol {
		return poolDP, pool
	}
	if ties == TieInput {
		for idx, k := range pool {
			if dp[k] == dp[j] {
				if j < k {
					pool[idx] = j
				}
				return poolDP, pool
			}
		}
	}
	return poolDP, append(pool, j)
}

// comparePairBlocks orders blocks by start and then by decreasing end; for
// TieInput, blocks that are equal in both remain in the order presented
// (as far as an unstable sort allows), otherwise they are ordered by
// decreasing matches and then by compareBlocks.
func comparePairBlocks(a, b Block, useQuery bool, ties TieBreak) int {
	sa, ea := blockSpan(a, useQuery)
	sb, eb := blockSpan(b, useQuery)
	if c := cmp.Compare(sa, sb); c != 0 {
		return c
	}
	if c := cmp.Compare(eb, ea); c != 0 || ties == TieInput {
		return c
	}
	if c := cmp.Compare(b.Matches, a.Matches); c != 0 {
		return c
	}
	return compareBlocks(a, b)
}

// pairBetter reports whether a candidate chain of score cand and diff d
// replaces the current one: paf2ani keeps the first strictly higher score
// (TieInput, matching j order when two candidates tie); otherwise equal
// scores are decided by the smaller diff, as MUMmer does, then smallest j.
func pairBetter(cand float64, d int64, cur float64, curDiff int64, j, curPrev int, ties TieBreak) bool {
	if ties == TieInput {
		return cand > cur || (cand == cur && curPrev >= 0 && j < curPrev)
	}
	if cand != cur {
		return cand > cur
	}
	if d != curDiff {
		return d < curDiff
	}
	return curPrev >= 0 && j < curPrev
}

// pairBest returns the position at which the best chain ends: the first
// highest scoring one for TieInput; otherwise the highest scoring, then the
// one with the smallest diff, either the first such or, for TieRandom, one
// chosen at random.
func pairBest(dp []float64, diff []int64, ties TieBreak, rng *rand.Rand) int {
	best := 0
	for i := 1; i < len(dp); i++ {
		if dp[i] > dp[best] || (ties != TieInput && dp[i] == dp[best] && diff[i] < diff[best]) {
			best = i
		}
	}
	if ties != TieRandom {
		return best
	}
	var equal []int
	for i := range dp {
		if dp[i] == dp[best] && diff[i] == diff[best] {
			equal = append(equal, i)
		}
	}
	return equal[rng.IntN(len(equal))]
}

// pairKept applies paf2ani's delta filter, -q then -r, to the blocks of a
// single (reference, query) pair and reports which of them are kept.
func pairKept(blocks []Block, ties TieBreak, rng *rand.Rand) []bool {
	all := make([]int, len(blocks))
	for i := range all {
		all[i] = i
	}
	q := pairLIS(blocks, all, true, ties, rng)
	if ties != TieInput {
		// The order of the -r pass's input only matters for TieInput.
		slices.Sort(q)
	}
	// For TieInput the -r pass sees the -q chain last block first, as
	// paf2ani's does, since that order decides its ties.
	kept := make([]bool, len(blocks))
	for _, k := range pairLIS(blocks, q, false, ties, rng) {
		kept[k] = true
	}
	return kept
}

func mergedSpan(blocks []Block, useQuery bool) int64 {
	if len(blocks) == 0 {
		return 0
	}
	if len(blocks) == 1 {
		s, e := blockSpan(blocks[0], useQuery)
		return max(e-s, 0)
	}
	slices.SortFunc(blocks, func(a, b Block) int {
		sa, ea := blockSpan(a, useQuery)
		sb, eb := blockSpan(b, useQuery)
		if c := cmp.Compare(sa, sb); c != 0 {
			return c
		}
		return cmp.Compare(ea, eb)
	})
	var uniq int64
	curStart, curEnd := blockSpan(blocks[0], useQuery)
	for _, b := range blocks[1:] {
		s, e := blockSpan(b, useQuery)
		if s <= curEnd {
			curEnd = max(curEnd, e)
			continue
		}
		uniq += max(curEnd-curStart, 0)
		curStart, curEnd = s, e
	}
	return uniq + max(curEnd-curStart, 0)
}
