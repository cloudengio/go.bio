// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"container/heap"
	"math"
	"slices"
)

// Block represents a single alignment interval between a (reference, query) pair.
type Block struct {
	QStart  int64
	QEnd    int64
	RStart  int64
	REnd    int64
	Matches int64
	Alen    int64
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
	n := len(old)
	item := old[n-1]
	*h = old[:n-1]
	return item
}

func blockSpan(b Block, useQuery bool) (int64, int64) {
	if useQuery {
		return b.QStart, b.QEnd
	}
	return b.RStart, b.REnd
}

// filterLIS implements MUMmer delta-filter's -q (useQuery=true) and -r
// (useQuery=false) 1-to-1 weighted longest increasing subsequence (LIS) block
// selection.
func filterLIS(blocks []Block, useQuery bool) []Block {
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

	bestIdx := runLISDP(sorted, starts, ends, idy, dp, prev)

	var out []Block
	for cur := bestIdx; cur != -1; cur = prev[cur] {
		out = append(out, sorted[cur])
	}
	slices.Reverse(out)
	return out
}

func runLISDP(blocks []Block, starts, ends []int64, idy, dp []float64, prev []int) int {
	bestIdx := 0
	bestScore := dp[0]
	bestDisjointIdx := -1
	bestDisjointDP := math.Inf(-1)

	active := make(lisEndHeap, 0, min(len(blocks), 64))
	heap.Push(&active, lisEndItem{end: ends[0], idx: 0})

	for i := 1; i < len(blocks); i++ {
		si, ei := starts[i], ends[i]
		scoreI := float64(blocks[i].Matches)
		// Any predecessor with end < si also satisfies end < si <= ei and has
		// zero overlap with i and all subsequent blocks (whose start >= si).
		for len(active) > 0 && active[0].end < si {
			popped := heap.Pop(&active).(lisEndItem)
			if dp[popped.idx] > bestDisjointDP {
				bestDisjointDP = dp[popped.idx]
				bestDisjointIdx = popped.idx
			}
		}
		if bestDisjointIdx >= 0 {
			if cand := bestDisjointDP + scoreI; cand > dp[i] {
				dp[i] = cand
				prev[i] = bestDisjointIdx
			}
		}
		for _, item := range active {
			if item.end >= ei {
				continue
			}
			j := item.idx
			var penalty float64
			if item.end > si {
				penalty = float64(item.end-si) * max(idy[i], idy[j])
			}
			if cand := dp[j] + scoreI - penalty; cand > dp[i] {
				dp[i] = cand
				prev[i] = j
			}
		}
		heap.Push(&active, lisEndItem{end: ei, idx: i})
		if dp[i] > bestScore {
			bestScore = dp[i]
			bestIdx = i
		}
	}
	return bestIdx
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
