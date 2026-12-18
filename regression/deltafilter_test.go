// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"context"
	"fmt"
	"path/filepath"
	"slices"
	"testing"

	"cloudeng.io/bio/formats/paf"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

// deltaFilterInput writes two references and a draft assembly that aligns
// to them with repeats, segments shared by both references, an inversion
// and a transposition, so that delta-filter -q -r has alignments to drop:
// those to the weaker copies of the repeats, to the reference that matches
// a shared segment less well, and overlapping ones.
func deltaFilterInput(t *testing.T, dir string) (ref, qry string) {
	t.Helper()
	s := newSynth(31)
	a := s.genome(400_000)
	repeats := [][]byte{s.genome(3000), s.genome(1500), s.genome(6000)}
	for i := range 12 {
		r := repeats[i%len(repeats)]
		copy(a[15_000+i*32_000:], s.substitute(r, 0.005*float64(i+1)))
	}
	b := s.genome(150_000)
	copy(b[40_000:], s.substitute(a[50_000:80_000], 0.04))
	copy(b[100_000:], s.substitute(a[200_000:215_000], 0.01))

	q := s.substitute(a, 0.02)
	copy(q[100_000:], reverseComplement(slices.Clone(q[100_000:110_000])))
	moved := slices.Clone(q[250_000:260_000])
	copy(q[250_000:], q[260_000:270_000])
	copy(q[260_000:], moved)
	// A draft assembly of q: contigs of varying length that overlap their
	// neighbors, so that the same part of a reference aligns to several.
	var contigs []record
	for start, i := 0, 0; start < len(q); i++ {
		end := min(start+8_000+s.rng.IntN(40_000), len(q))
		contigs = append(contigs, record{id: fmt.Sprintf("ctg%d", i), seq: q[start:end]})
		if end == len(q) {
			break
		}
		start = end - 2_000
	}
	contigs = append(contigs, record{id: "qryB", seq: s.substitute(b, 0.01)})

	ref = filepath.Join(dir, "ref.fa")
	qry = filepath.Join(dir, "qry.fa")
	writeFile(t, ref, fastaBytes(80, record{id: "refA", seq: a}, record{id: "refB", seq: b}))
	writeFile(t, qry, fastaBytes(80, contigs...))
	return ref, qry
}

func alignmentKey(rec paf.T) string {
	return fmt.Sprintf("%s:%d-%d%c%s:%d-%d/%d/%d", rec.QueryName, rec.QueryStart, rec.QueryEnd,
		rec.Strand, rec.TargetName, rec.TargetStart, rec.TargetEnd, rec.ResidueMatches, rec.AlignmentBlockLength)
}

// nucmerDelta runs nucmer --maxmatch on the input of deltaFilterInput and
// returns the directory it ran in and the path of its .delta output.
func nucmerDelta(t *testing.T) (dir, deltaPath string) {
	t.Helper()
	dir = t.TempDir()
	ref, qry := deltaFilterInput(t, dir)
	runTool(t, dir, "nucmer", "--maxmatch", "-p", "out", ref, qry)
	return dir, filepath.Join(dir, "out.delta")
}

// deltaFilterCase is a delta-filter -q -r configuration and the equivalent
// options for the delta filter with mummer scoring.
type deltaFilterCase struct {
	name string
	args []string
	opts []pafani.Option
}

var deltaFilterCases = []deltaFilterCase{
	{"default", nil, nil},
	{"max-overlap-0", []string{"-o", "0"}, []pafani.Option{pafani.WithMaxOverlap(0)}},
	{"epsilon-5", []string{"-e", "5"}, []pafani.Option{pafani.WithEpsilon(5)}},
	{"epsilon-90", []string{"-e", "90"}, []pafani.Option{pafani.WithEpsilon(90)}},
}

// mummerOptions returns the options for the delta filter with mummer
// scoring that correspond to tc.
func (tc deltaFilterCase) mummerOptions() []pafani.Option {
	return append([]pafani.Option{pafani.WithScoring(pafani.ScoringMUMmer)}, tc.opts...)
}

// run runs delta-filter -q -r with tc's arguments on deltaPath and returns
// the path of its output.
func (tc deltaFilterCase) run(t *testing.T, dir, deltaPath string) string {
	t.Helper()
	args := append([]string{"-q", "-r"}, tc.args...)
	return runToolTo(t, dir, tc.name+".delta", "delta-filter", append(args, deltaPath)...)
}

// TestDeltaFilterVsMUMmer compares the alignments kept by the delta filter
// with mummer scoring against those kept by MUMmer's delta-filter -q -r,
// both given nucmer's alignments, converted to PAF by paftools.js
// delta2paf.
func TestDeltaFilterVsMUMmer(t *testing.T) {
	requireTools(t, "nucmer", "delta-filter", "paftools.js")
	ctx := context.Background()
	dir, delta := nucmerDelta(t)
	all := readPAF(t, runToolTo(t, dir, "all.paf", "paftools.js", "delta2paf", delta))
	if len(all) < 20 {
		t.Fatalf("nucmer produced only %d alignments", len(all))
	}

	for _, tc := range deltaFilterCases {
		t.Run(tc.name, func(t *testing.T) {
			filtered := tc.run(t, dir, delta)
			var want []string
			for _, rec := range readPAF(t, runToolTo(t, dir, tc.name+".paf", "paftools.js", "delta2paf", filtered)) {
				want = append(want, alignmentKey(rec))
			}
			if len(want) == 0 || len(want) == len(all) {
				t.Fatalf("delta-filter kept %d of %d alignments; the test needs it to drop some", len(want), len(all))
			}

			kept, err := pafani.DeltaFilter(ctx, all, append(tc.mummerOptions(), pafani.WithUseDivergence(false))...)
			if err != nil {
				t.Fatal(err)
			}
			var got []string
			for i, rec := range all {
				if kept[i] {
					got = append(got, alignmentKey(rec))
				}
			}
			compareKept(t, got, want)
			t.Logf("kept %d of %d alignments, as delta-filter does", len(got), len(all))
		})
	}
}

// compareKept reports the alignments kept by only one of the filters.
func compareKept(t *testing.T, got, want []string) {
	t.Helper()
	slices.Sort(got)
	slices.Sort(want)
	if slices.Equal(got, want) {
		return
	}
	t.Errorf("kept %d alignments, delta-filter kept %d", len(got), len(want))
	for _, k := range got {
		if !slices.Contains(want, k) {
			t.Errorf("  kept, delta-filter did not: %s", k)
		}
	}
	for _, k := range want {
		if !slices.Contains(got, k) {
			t.Errorf("  delta-filter kept, we did not: %s", k)
		}
	}
}
