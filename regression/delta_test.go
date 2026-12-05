// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"slices"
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

// deltaRecords returns the records of the .delta file at path and its
// header.
func deltaRecords(t *testing.T, path string) (delta.Header, []delta.T) {
	t.Helper()
	f, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	dr := delta.NewReader(f)
	hdr, err := dr.ReadHeader()
	if err != nil {
		t.Fatalf("%s: %v", path, err)
	}
	sc := dr.Scanner()
	defer func() { _ = sc.Close() }()
	var recs []delta.T
	for sc.Scan(t.Context()) {
		recs = append(recs, sc.Data())
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("%s: %v", path, err)
	}
	return hdr, recs
}

// checkDeltaFile checks that the records of the .delta file at path are
// written back exactly as nucmer or delta-filter wrote them, and that they
// convert to the PAF records paftools.js delta2paf writes for them.
func checkDeltaFile(t *testing.T, dir, path string) []delta.T {
	t.Helper()
	recs := checkDeltaRoundTrip(t, path)

	pafOut := runToolTo(t, dir, filepath.Base(path)+".paf", "paftools.js", "delta2paf", path)
	want, err := os.ReadFile(pafOut)
	if err != nil {
		t.Fatal(err)
	}
	wantLines := strings.Split(strings.TrimSpace(string(want)), "\n")
	if len(wantLines) != len(recs) {
		t.Fatalf("%s: %d records, paftools.js wrote %d PAF lines", filepath.Base(path), len(recs), len(wantLines))
	}
	for i, rec := range recs {
		p, err := rec.ToPAF(true)
		if err != nil {
			t.Fatal(err)
		}
		if got := p.String(); got != wantLines[i] {
			t.Errorf("%s: record %d:\n got: %s\nwant: %s", filepath.Base(path), i, got, wantLines[i])
		}
	}
	return recs
}

// checkDeltaRoundTrip checks that the records of the .delta file at path
// are written back exactly as they were read, and returns them.
func checkDeltaRoundTrip(t *testing.T, path string) []delta.T {
	t.Helper()
	hdr, recs := deltaRecords(t, path)
	if len(recs) == 0 {
		t.Fatalf("%s: no alignments", path)
	}
	var buf bytes.Buffer
	w := delta.NewWriter(&buf)
	if err := w.WriteHeader(hdr); err != nil {
		t.Fatal(err)
	}
	for _, rec := range recs {
		if err := w.WriteRecord(rec); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Flush(); err != nil {
		t.Fatal(err)
	}
	orig, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(buf.Bytes(), orig) {
		t.Errorf("%s: written .delta differs from the original", filepath.Base(path))
	}
	return recs
}

// compareANI reports the differences between two sets of ANI results.
func compareANI(t *testing.T, got, want []pafani.Result) {
	t.Helper()
	if len(got) != len(want) {
		t.Fatalf("got %d ANI results, want %d", len(got), len(want))
	}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("ANI result %d:\n got: %+v\nwant: %+v", i, got[i], want[i])
		}
	}
}

// TestDeltaVsNucmer checks the .delta reader, writer and PAF conversion on
// nucmer's output and on delta-filter's, and that ANI computed from nucmer's
// .delta with mummer scoring is the ANI of the alignments delta-filter -q -r
// keeps.
func TestDeltaVsNucmer(t *testing.T) {
	requireTools(t, "nucmer", "delta-filter", "paftools.js")
	ctx := t.Context()
	dir, deltaPath := nucmerDelta(t)
	all := checkDeltaFile(t, dir, deltaPath)
	reverse := 0
	for _, rec := range all {
		if rec.Strand == '-' {
			reverse++
		}
	}
	if reverse == 0 || reverse == len(all) {
		t.Fatalf("%d of %d alignments are reverse-strand; the test needs both", reverse, len(all))
	}

	allPAF, err := os.ReadFile(filepath.Join(dir, "out.delta.paf"))
	if err != nil {
		t.Fatal(err)
	}
	for _, tc := range deltaFilterCases {
		t.Run(tc.name, func(t *testing.T) {
			filtered := tc.run(t, dir, deltaPath)
			kept := checkDeltaFile(t, dir, filtered)

			got, sum, err := delta.ComputeANI(ctx, strings.NewReader(mustRead(t, deltaPath)),
				delta.WithANIOptions(tc.mummerOptions()...))
			if err != nil {
				t.Fatal(err)
			}
			if sum.Alignments != int64(len(all)) {
				t.Errorf("read %d alignments, want %d", sum.Alignments, len(all))
			}
			want, _, err := delta.ComputeANI(ctx, strings.NewReader(mustRead(t, filtered)),
				delta.WithANIOptions(pafani.WithDeltaFilter(false)))
			if err != nil {
				t.Fatal(err)
			}
			compareANI(t, got, want)

			// The same results from the PAF conversion of nucmer's output.
			fromPAF, _, err := pafani.Compute(ctx, bytes.NewReader(allPAF),
				append(tc.mummerOptions(), pafani.WithUseDivergence(false))...)
			if err != nil {
				t.Fatal(err)
			}
			compareANI(t, fromPAF, want)
			t.Logf("%d pairs from the %d of %d alignments delta-filter keeps", len(want), len(kept), len(all))
		})
	}
}

func mustRead(t *testing.T, path string) string {
	t.Helper()
	b, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	return string(b)
}

// promerInput writes a reference and a query that contains a forward and a
// reverse-complemented copy of parts of it, so that promer finds alignments
// in forward and reverse reading frames of both sequences.
func promerInput(t *testing.T, dir string) (ref, qry string) {
	t.Helper()
	s := newSynth(47)
	a := s.genome(60_000)
	q := slices.Concat(s.substitute(a[:20_000], 0.03),
		reverseComplement(s.substitute(a[30_000:50_000], 0.03)))
	ref = filepath.Join(dir, "ref.fa")
	qry = filepath.Join(dir, "qry.fa")
	writeFile(t, ref, fastaBytes(80, record{id: "refA", seq: a}))
	writeFile(t, qry, fastaBytes(80, record{id: "qryA", seq: q}))
	return ref, qry
}

// promerCoords returns the coordinates of an alignment as show-coords -T
// reports them for promer output: as written in the .delta, with each
// sequence's reading frame negative if its coordinates descend.
func promerCoords(rec delta.T) string {
	r0, r1 := rec.RefStart+1, rec.RefEnd
	q0, q1 := rec.QueryStart+1, rec.QueryEnd
	rf, qf := "+", "+"
	if rec.RefReversed {
		r0, r1, rf = r1, r0, "-"
	}
	if (rec.Strand == '-') != rec.RefReversed {
		q0, q1, qf = q1, q0, "-"
	}
	return fmt.Sprintf("%d %d %d %d %d %d %s%s", r0, r1, q0, q1,
		rec.RefEnd-rec.RefStart, rec.QueryEnd-rec.QueryStart, rf, qf)
}

// TestDeltaVsPromer checks the .delta reader and writer on promer's output,
// whose alignments can be in a reverse reading frame of either sequence:
// the records must be written back exactly as promer wrote them, and their
// coordinates and orientations must be those show-coords reports.
func TestDeltaVsPromer(t *testing.T) {
	requireTools(t, "promer", "show-coords")
	dir := t.TempDir()
	ref, qry := promerInput(t, dir)
	runTool(t, dir, "promer", "-p", "out", ref, qry)
	deltaPath := filepath.Join(dir, "out.delta")
	recs := checkDeltaRoundTrip(t, deltaPath)

	orientations := map[string]int{}
	var got []string
	for _, rec := range recs {
		if rec.Program != delta.ProgramPROMER {
			t.Fatalf("record has program %q, want %q", rec.Program, delta.ProgramPROMER)
		}
		c := promerCoords(rec)
		orientations[c[len(c)-2:]]++
		got = append(got, c)
	}
	if len(orientations) != 4 {
		t.Fatalf("alignments have reading frame orientations %v; the test needs all four", orientations)
	}

	var want []string
	for line := range strings.Lines(string(runTool(t, dir, "show-coords", "-T", "-H", deltaPath))) {
		// S1 E1 S2 E2 LEN1 LEN2 %IDY %SIM %STP FRM1 FRM2 TAGS
		f := strings.Fields(line)
		if len(f) < 11 {
			t.Fatalf("unexpected show-coords line: %q", line)
		}
		rf, qf := "+", "+"
		if strings.HasPrefix(f[9], "-") {
			rf = "-"
		}
		if strings.HasPrefix(f[10], "-") {
			qf = "-"
		}
		want = append(want, strings.Join(f[:6], " ")+" "+rf+qf)
	}
	compareKept(t, got, want)
	t.Logf("%d promer alignments, by reference and query frame orientation: %v", len(recs), orientations)
}
