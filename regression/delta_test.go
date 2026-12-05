// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"os"
	"path/filepath"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/delta"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

func TestDelta2PAFVsPaftools(t *testing.T) {
	requireTools(t, "paftools.js")
	ctx := t.Context()
	dir := t.TempDir()

	deltaText := `ref.fa qry.fa
NUCMER
>ref1 qry1 10000 5000
1 150 1 151 3 3 0
-5
0
500 599 450 351 2 2 0
10
-10
0
800 809 900 909 2 2 0
1
1
-1
-1
0
>ref2 qry1 20000 5000
1 400 101 500 5 5 0
0
>ref1 qry1 10000 5000
2000 2299 1000 1299 4 4 0
0
`
	deltaPath := filepath.Join(dir, "test.delta")
	writeFile(t, deltaPath, []byte(deltaText))

	wantPAFPath := runToolTo(t, dir, "want.paf", "paftools.js", "delta2paf", deltaPath)
	wantBytes, err := os.ReadFile(wantPAFPath)
	if err != nil {
		t.Fatal(err)
	}
	wantLines := strings.Split(strings.TrimSpace(string(wantBytes)), "\n")

	var gotLines []string
	for rec, err := range delta.Iter(ctx, strings.NewReader(deltaText)) {
		if err != nil {
			t.Fatalf("delta.Iter: %v", err)
		}
		p, err := rec.ToPAF(true)
		if err != nil {
			t.Fatalf("ToPAF: %v", err)
		}
		gotLines = append(gotLines, p.String())
	}

	if len(gotLines) != len(wantLines) {
		t.Fatalf("line count mismatch: got %d, want %d\ngot:\n%s\nwant:\n%s",
			len(gotLines), len(wantLines), strings.Join(gotLines, "\n"), string(wantBytes))
	}
	for i := range wantLines {
		if gotLines[i] != wantLines[i] {
			t.Fatalf("PAF line %d mismatch:\n got: %s\nwant: %s", i, gotLines[i], wantLines[i])
		}
	}

	// Verify delta.ComputeANI matches paf/ani.Compute on paftools.js delta2paf output.
	for _, scoring := range []pafani.Scoring{pafani.ScoringPAF2ANI, pafani.ScoringMUMmer} {
		gotANI, _, err := delta.ComputeANI(ctx, strings.NewReader(deltaText),
			delta.WithANIOptions(pafani.WithScoring(scoring)),
		)
		if err != nil {
			t.Fatalf("delta.ComputeANI (%s): %v", scoring, err)
		}
		wantANI, _, err := pafani.Compute(ctx, strings.NewReader(string(wantBytes)),
			pafani.WithScoring(scoring), pafani.WithUseDivergence(false),
		)
		if err != nil {
			t.Fatalf("pafani.Compute (%s): %v", scoring, err)
		}
		if len(gotANI) != len(wantANI) {
			t.Fatalf("ANI result count (%s): got %d, want %d", scoring, len(gotANI), len(wantANI))
		}
		for i := range wantANI {
			if gotANI[i] != wantANI[i] {
				t.Fatalf("ANI result[%d] (%s) mismatch:\n got: %+v\nwant: %+v", i, scoring, gotANI[i], wantANI[i])
			}
		}
	}
}
