// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"cmp"
	"context"
	"fmt"
	"math/rand/v2"
	"slices"
	"sync"
	"sync/atomic"

	"cloudeng.io/bio/formats/paf"
)

// Scoring selects how the delta filter scores chains of alignments, and
// which alignments compete with each other.
type Scoring int

const (
	// ScoringPAF2ANI is the scoring of MobMess's paf2ani: the alignments of
	// each (reference, query) pair are filtered separately, and a chain
	// scores the sum of its alignments' matches less, for consecutive
	// alignments that overlap, the overlap times the higher of their
	// identities.
	ScoringPAF2ANI Scoring = iota
	// ScoringMUMmer is the scoring of MUMmer's delta-filter -q -r: -q
	// filters all of the alignments of each query sequence, whichever
	// reference they align to, and -r all of those of each reference
	// sequence. A chain scores the sum of each alignment's length, less
	// its overlap with the previous one, times its identity squared;
	// alignments that overlap by more than the maximum overlap
	// ([WithMaxOverlap]) cannot be chained.
	ScoringMUMmer
)

// String implements fmt.Stringer.
func (s Scoring) String() string {
	switch s {
	case ScoringPAF2ANI:
		return "paf2ani"
	case ScoringMUMmer:
		return "mummer"
	}
	return fmt.Sprintf("Scoring(%d)", int(s))
}

// TieBreak selects how the delta filter chooses between equally scored
// alternatives.
type TieBreak int

const (
	// TieOrdered breaks ties deterministically: alignments with the same
	// start are ordered by decreasing score, then by their coordinates,
	// matches and length, and only identical alignments by their position
	// in the input; of equally scored chains, the one whose alignments are
	// closest together (MUMmer's diff) is kept, then the one that sorts
	// first. The result does not depend on the order of the input.
	TieOrdered TieBreak = iota
	// TieRandom is TieOrdered, except that one of the equally best chains
	// is chosen at random, as delta-filter does. The choice is reproducible
	// for a given seed ([WithSeed]).
	TieRandom
	// TieInput leaves ties to the order in which the alignments are
	// presented, after an unstable sort by start (and end, or score).
	// With ScoringPAF2ANI it reproduces paf2ani run with a single thread.
	TieInput
)

// String implements fmt.Stringer.
func (t TieBreak) String() string {
	switch t {
	case TieOrdered:
		return "ordered"
	case TieRandom:
		return "random"
	case TieInput:
		return "input"
	}
	return fmt.Sprintf("TieBreak(%d)", int(t))
}

// rngFor returns the random number generator to use for one group of
// alignments, or nil unless ties are broken at random. Seeding it from the
// group, rather than sharing one, makes the choices independent of how the
// groups are scheduled across workers.
func rngFor(o options, group uint64) *rand.Rand {
	if o.ties != TieRandom {
		return nil
	}
	return rand.New(rand.NewPCG(o.seed, group)) // #nosec G404 -- tie-breaking, not security
}

// blockRef identifies one alignment within a pair.
type blockRef struct {
	pair *pairData
	k    int
}

func (r blockRef) block() Block {
	return r.pair.block(r.k)
}

// applyDeltaFilter marks the alignments that the delta filter drops.
func applyDeltaFilter(ctx context.Context, shards []map[uint64]*pairData, o options) error {
	if !o.deltaFilter {
		return nil
	}
	if o.scoring == ScoringMUMmer {
		return filterMUMmer(ctx, shards, o)
	}
	parallelFor(ctx, len(shards), o.workers, func(s int) {
		for key, p := range shards[s] {
			if p.count > 1 {
				p.kept = pairKept(p.extra, o.ties, rngFor(o, key))
			}
		}
	})
	return ctx.Err()
}

// filterMUMmer applies delta-filter -q, to the alignments of each query
// sequence, and then -r, to those of each reference sequence that are left.
func filterMUMmer(ctx context.Context, shards []map[uint64]*pairData, o options) error {
	nseqs := o.seqs.Len()
	byQuery := make([][]blockRef, nseqs)
	byRef := make([][]blockRef, nseqs)
	for _, shard := range shards {
		for key, p := range shard {
			refID, qryID := uint32(key>>32), uint32(key)
			for k := range int(p.count) {
				byQuery[qryID] = append(byQuery[qryID], blockRef{p, k})
				byRef[refID] = append(byRef[refID], blockRef{p, k})
			}
		}
	}
	mp := mummerParams{ties: o.ties, maxOverlap: float32(o.maxOverlap), epsilon: float32(o.epsilon)}
	for pass, groups := range [][][]blockRef{byQuery, byRef} {
		useQuery := pass == 0
		parallelFor(ctx, nseqs, o.workers, func(id int) {
			refs := groups[id]
			// Only the alignments left by -q take part in -r.
			refs = slices.DeleteFunc(refs, func(r blockRef) bool { return !r.pair.isKept(r.k) })
			// Present the alignments in input order, as delta-filter does.
			slices.SortFunc(refs, func(a, b blockRef) int { return cmp.Compare(a.block().seq, b.block().seq) })
			blocks := make([]Block, len(refs))
			for i, r := range refs {
				blocks[i] = r.block()
			}
			keep := make([]bool, len(refs))
			for _, i := range mummerLIS(blocks, useQuery, mp, rngFor(o, uint64(id)<<1|uint64(pass))) {
				keep[i] = true
			}
			for i, r := range refs {
				if !keep[i] {
					r.pair.drop(r.k)
				}
			}
		})
		if err := ctx.Err(); err != nil {
			return err
		}
	}
	return nil
}

// parallelFor calls fn for each of 0..n-1 using up to workers goroutines,
// stopping early if ctx is canceled.
func parallelFor(ctx context.Context, n, workers int, fn func(int)) {
	if n <= 0 {
		return
	}
	var next atomic.Int64
	var wg sync.WaitGroup
	for range min(max(workers, 1), n) {
		wg.Go(func() {
			for ctx.Err() == nil {
				i := int(next.Add(1) - 1)
				if i >= n {
					return
				}
				fn(i)
			}
		})
	}
	wg.Wait()
}

// DeltaFilter reports which of recs the delta filter keeps: kept[i] is true
// if recs[i] is kept, so the kept records, taken in order, are in their
// input order. The filter is configured by the [WithScoring],
// [WithTieBreak], [WithSeed], [WithMaxOverlap], [WithEpsilon],
// [WithUseDivergence] and [WithWorkers] options; others are ignored, and
// the filter is applied whether or not [WithDeltaFilter] is set.
func DeltaFilter(ctx context.Context, recs []paf.T, opts ...Option) ([]bool, error) {
	o, err := resolveOptions(opts)
	if err != nil {
		return nil, err
	}
	o.deltaFilter = true
	o.seqs = newSeqTable(false, 256)
	shards := make([]map[uint64]*pairData, numShards)
	for i, rec := range recs {
		refID := o.seqs.add(rec.TargetName, rec.TargetLength)
		qryID := o.seqs.add(rec.QueryName, rec.QueryLength)
		addBlock(shards, refID, qryID, blockFromRecord(rec, int64(i), o.useDivergence))
	}
	if err := applyDeltaFilter(ctx, shards, o); err != nil {
		return nil, err
	}
	kept := make([]bool, len(recs))
	for _, shard := range shards {
		for _, p := range shard {
			for k := range int(p.count) {
				kept[p.block(k).seq] = p.isKept(k)
			}
		}
	}
	return kept, nil
}
