// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"container/heap"
	"math/rand/v2"
	"slices"
)

// This file implements the -q and -r filters of MUMmer's delta-filter
// (DeltaGraph_t::flagQLIS and flagRLIS in MUMmer 4's src/tigr/delta.cc). The
// arithmetic, including its float32 and integer truncation, follows MUMmer's
// so that scores, and hence the alignments kept, agree exactly.

type mummerParams struct {
	ties       TieBreak
	maxOverlap float32 // delta-filter -o, as a percentage
	epsilon    float32 // delta-filter -e; negative keeps one of the equally best chains
}

type mummerEntry struct {
	score int64
	diff  int64
	from  int
	used  bool
}

// mummerIdentity returns delta-filter's identity for b, (alen - errors) /
// alen, using the float32 arithmetic of DeltaAlignment_t::read and
// DeltaEdge_t::build. For alignments converted from a delta file by
// paftools.js delta2paf, alen is MUMmer's "total" and alen - matches its
// error count.
func mummerIdentity(b Block) float32 {
	if b.Alen <= 0 {
		return 0
	}
	total := float32(b.Alen)
	errs := float32(b.Alen - b.Matches)
	pct := float32(float64((total-errs)/total) * 100.0)
	return float32(float64(pct) / 100.0)
}

// scoreLocal is MUMmer's ScoreLocal: the score of chain ending in a block
// of length leni and identity idyi that overlaps by olap a predecessor of
// length lenj and chain score scorej, or -1 if the overlap exceeds
// maxOverlap percent of either block.
func scoreLocal(scorej, leni, lenj, olap int64, idyi, maxOverlap float32) int64 {
	if olap > 0 &&
		(float64(float32(olap)/float32(leni))*100.0 > float64(maxOverlap) ||
			float64(float32(olap)/float32(lenj))*100.0 > float64(maxOverlap)) {
		return -1
	}
	x := float64(idyi)
	return scorej + int64(float64(leni-olap)*(x*x))
}

// mummerLIS runs delta-filter's -q (useQuery) or -r LIS over blocks, all of
// the alignments of one query (or reference) sequence that are still kept,
// given in input order. It returns the indices of the blocks it keeps.
func mummerLIS(blocks []Block, useQuery bool, p mummerParams, rng *rand.Rand) []int {
	n := len(blocks)
	if n == 0 {
		return nil
	}
	idy := make([]float32, n)
	base := make([]int64, n)
	for i, b := range blocks {
		idy[i] = mummerIdentity(b)
		s, e := blockSpan(b, useQuery)
		base[i] = scoreLocal(0, e-s, 0, 0, idy[i], 0)
	}
	// Sort by start, and by score for equal starts so that the highest
	// scoring alignments are seen first (EdgeletQCmp_t, EdgeletRCmp_t).
	ord := make([]int, n)
	for i := range ord {
		ord[i] = i
	}
	slices.SortFunc(ord, func(a, b int) int {
		sa, _ := blockSpan(blocks[a], useQuery)
		sb, _ := blockSpan(blocks[b], useQuery)
		if c := cmp.Compare(sa, sb); c != 0 {
			return c
		}
		if c := cmp.Compare(base[b], base[a]); c != 0 || p.ties == TieInput {
			return c
		}
		return compareBlocks(blocks[a], blocks[b])
	})

	// lo and hi are MUMmer's 1-based, closed coordinates.
	lo := make([]int64, n)
	hi := make([]int64, n)
	for i, k := range ord {
		s, e := blockSpan(blocks[k], useQuery)
		lo[i], hi[i] = s+1, e
	}

	st := &mummerState{blocks: blocks, ord: ord, lo: lo, hi: hi, base: base, idy: idy,
		maxOverlap: p.maxOverlap, lis: make([]mummerEntry, n)}
	lis := st.lis
	var allbest []int
	for {
		mummerPass(st)
		if !mummerUpdateBest(lis, &allbest, p.epsilon) {
			break
		}
	}

	beg, end := mummerPickBest(lis, allbest, p, rng), len(allbest)
	if beg == end {
		beg = 0
	} else {
		end = beg + 1
	}
	var kept []int
	for ; beg < end; beg++ {
		for i := allbest[beg]; i >= 0 && i < n; i = lis[i].from {
			kept = append(kept, ord[i])
		}
	}
	return kept
}

// mummerPass runs one pass of the LIS dynamic programming; tests replace it
// with a direct port of MUMmer's loop to check that the two agree.
var mummerPass = (*mummerState).pass

// mummerState holds the blocks of one sequence, sorted, and the LIS state
// for them; lo and hi are MUMmer's 1-based, closed coordinates.
type mummerState struct {
	blocks     []Block
	ord        []int
	lo, hi     []int64
	base       []int64
	idy        []float32
	maxOverlap float32
	lis        []mummerEntry
}

// consider updates lis[i] with the chain extending j's, of the given score
// and diff, if it is better. MUMmer's loop over j keeps the first strictly
// better candidate, starting from i on its own, so the result is the
// candidate with the highest score, then the smallest diff, then the
// smallest j, with i on its own (from == -1) first; comparing on all three
// allows the candidates to be considered in any order.
func (st *mummerState) consider(i, j int, score, diff int64) {
	e := &st.lis[i]
	if score > e.score || (score == e.score && (diff < e.diff || (diff == e.diff && e.from >= 0 && j < e.from))) {
		e.from, e.score, e.diff = j, score, diff
	}
}

// pass is one iteration of the dynamic programming loop of flagQLIS and
// flagRLIS over the unused blocks. It computes the same result as MUMmer's
// loop, which compares each block with all of its predecessors, but only
// compares it with those that overlap it individually: a predecessor j that
// ends before i starts scores lis[j].score + base[i], since ScoreLocal adds
// the same truncated term, so of those only the ones with the highest score
// need to be considered. They are moved from a heap ordered by end to that
// pool as i advances, since blocks are sorted by start.
func (st *mummerState) pass() {
	lis, lo, hi := st.lis, st.lo, st.hi
	active := make(lisEndHeap, 0, 64)
	poolScore := int64(-1)
	var pool, popped []int
	for i := range lis {
		for len(active) > 0 && active[0].end < lo[i] {
			j := heap.Pop(&active).(lisEndItem).idx
			popped = append(popped, j)
			switch {
			case len(pool) == 0 || lis[j].score > poolScore:
				poolScore, pool = lis[j].score, append(pool[:0], j)
			case lis[j].score == poolScore:
				pool = append(pool, j)
			}
		}
		if lis[i].used {
			continue
		}
		bi := st.blocks[st.ord[i]]
		leni := hi[i] - lo[i] + 1
		lis[i] = mummerEntry{score: st.base[st.ord[i]], from: -1}
		// A chained predecessor cannot end after its successor, so the
		// predecessors in the pool all qualify; should rounding in
		// ScoreLocal's overlap test ever allow one that does, fall back to
		// considering every block in the pool individually.
		candidates := pool
		for _, j := range pool {
			if lis[j].from >= 0 && hi[lis[j].from] >= lo[i] {
				candidates = popped
				break
			}
		}
		for _, j := range candidates {
			st.extend(i, j, leni, bi)
		}
		for _, item := range active {
			st.extend(i, item.idx, leni, bi)
		}
		heap.Push(&active, lisEndItem{end: hi[i], idx: i})
	}
}

// extend considers extending the chain ending at j with block i.
func (st *mummerState) extend(i, j int, leni int64, bi Block) {
	lis, lo, hi := st.lis, st.lo, st.hi
	if lis[j].from >= 0 && hi[lis[j].from] >= lo[i] {
		return
	}
	lenj := hi[j] - lo[j] + 1
	olap := max(hi[j]-lo[i]+1, 0)
	score := scoreLocal(lis[j].score, leni, lenj, olap, st.idy[st.ord[i]], st.maxOverlap)
	st.consider(i, j, score, lis[j].diff+diffAligns(bi, st.blocks[st.ord[j]]))
}

type lisEndItem struct {
	end int64
	idx int
}

type lisEndHeap []lisEndItem

func (h lisEndHeap) Len() int           { return len(h) }
func (h lisEndHeap) Less(i, j int) bool { return h[i].end < h[j].end }
func (h lisEndHeap) Swap(i, j int)      { h[i], h[j] = h[j], h[i] }
func (h *lisEndHeap) Push(x any)        { *h = append(*h, x.(lisEndItem)) }
func (h *lisEndHeap) Pop() any {
	old := *h
	item := old[len(old)-1]
	*h = old[:len(old)-1]
	return item
}

// mummerUpdateBest is MUMmer's UpdateBest: it records the best unused chain
// in allbest, and marks its blocks as used, if it is the first or is
// equivalent to the first, and reports whether it did.
func mummerUpdateBest(lis []mummerEntry, allbest *[]int, epsilon float32) bool {
	n := len(lis)
	best := 0
	for best < n && lis[best].used {
		best++
	}
	if best == n {
		return false
	}
	for i := best + 1; i < n; i++ {
		if !lis[i].used && mummerBetter(lis[i], lis[best]) {
			best = i
		}
	}
	if len(*allbest) > 0 && !mummerEquivalent(lis[(*allbest)[0]].score, lis[best].score, epsilon) {
		return false
	}
	*allbest = append(*allbest, best)
	for i := best; i >= 0 && i < n; i = lis[i].from {
		lis[i].used = true
	}
	return true
}

// mummerBetter reports whether chain a is better than b: it has a higher
// score or, for equal scores, a smaller diff.
func mummerBetter(a, b mummerEntry) bool {
	return a.score > b.score || (a.score == b.score && a.diff < b.diff)
}

// mummerEquivalent reports whether a chain of the given score is
// equivalent to the best chain: for a negative epsilon, if it scores the
// same, and otherwise if it scores within epsilon percent.
func mummerEquivalent(front, score int64, epsilon float32) bool {
	if epsilon < 0 {
		return score >= front
	}
	// The negation of MUMmer's test for non-equivalence, which differs from
	// <= for a best score of 0, where the percentage is NaN.
	return !(float64(float32(front-score)/float32(front))*100.0 > float64(epsilon))
}

// mummerPickBest is MUMmer's PickBest: with a negative epsilon it returns
// the position in allbest of the chain to keep, one of the leading chains
// with the same diff as the first, chosen at random by delta-filter and here
// for TieRandom, and otherwise the first. With a non-negative epsilon it
// returns len(allbest), to keep all of the equivalent chains.
func mummerPickBest(lis []mummerEntry, allbest []int, p mummerParams, rng *rand.Rand) int {
	size := len(allbest)
	if p.epsilon >= 0 || size == 0 {
		return size
	}
	eqc := 0
	for eqc < size && lis[allbest[eqc]].diff == lis[allbest[0]].diff {
		eqc++
	}
	if p.ties == TieRandom {
		return rng.IntN(eqc)
	}
	return 0
}
