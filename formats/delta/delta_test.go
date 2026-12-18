// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package delta_test

import (
	"bytes"
	"errors"
	"path/filepath"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/delta"
	"cloudeng.io/bio/formats/fasta/index"
	pafani "cloudeng.io/bio/formats/paf/ani"
)

const sampleDelta = `ref.fa qry.fa
NUCMER
>ref1 qry1 1000 500
10 109 1 101 3 3 0
-5
0
500 599 450 351 2 2 0
10
-10
0
>ref2 qry1 2000 500
1 200 101 300 5 5 0
0
`

const promerDelta = `/tmp/ref.fa /tmp/qry.fa
PROMER
>r1 q1 900 600
1 300 600 301 4 2 1
10
0
`

func TestParseBasicAndToPAF(t *testing.T) {
	ctx := t.Context()
	dr := delta.NewReader(strings.NewReader(sampleDelta))
	hdr, err := dr.ReadHeader()
	if err != nil {
		t.Fatalf("ReadHeader: %v", err)
	}
	if hdr.RefFile != "ref.fa" || hdr.QueryFile != "qry.fa" || hdr.Program != delta.ProgramNUCMER {
		t.Fatalf("unexpected header: %+v", hdr)
	}

	sc := dr.Scanner()
	defer func() { _ = sc.Close() }()

	var recs []delta.T
	for sc.Scan(ctx) {
		recs = append(recs, sc.Data())
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("Scan: %v", err)
	}
	if len(recs) != 3 {
		t.Fatalf("got %d records, want 3", len(recs))
	}

	wants := []wantDeltaPAF{
		{9, 109, 0, 101, '+', 101, 98, "qry1\t500\t0\t101\t+\tref1\t1000\t9\t109\t98\t101\t0\tNM:i:3\tcg:Z:4M1I96M"},
		{499, 599, 350, 450, '-', 101, 99, "qry1\t500\t350\t450\t-\tref1\t1000\t499\t599\t99\t101\t0\tNM:i:2\tcg:Z:9M1D9M1I81M"},
		{0, 200, 100, 300, '+', 200, 195, "qry1\t500\t100\t300\t+\tref2\t2000\t0\t200\t195\t200\t0\tNM:i:5\tcg:Z:200M"},
	}

	for i, want := range wants {
		assertDeltaPAF(t, i, recs[i], want)
	}
}

type wantDeltaPAF struct {
	rStart, rEnd int64
	qStart, qEnd int64
	strand       byte
	alen         int64
	matches      int64
	paf          string
}

func assertDeltaPAF(t *testing.T, idx int, rec delta.T, want wantDeltaPAF) {
	t.Helper()
	if rec.RefStart != want.rStart || rec.RefEnd != want.rEnd || rec.QueryStart != want.qStart || rec.QueryEnd != want.qEnd || rec.Strand != want.strand {
		t.Fatalf("rec[%d] coords mismatch: %+v", idx, rec)
	}
	if rec.AlignmentBlockLength() != want.alen || rec.ResidueMatches() != want.matches {
		t.Fatalf("rec[%d] alen=%d matches=%d, want %d/%d", idx, rec.AlignmentBlockLength(), rec.ResidueMatches(), want.alen, want.matches)
	}
	pafRec, err := rec.ToPAF(true)
	if err != nil {
		t.Fatalf("rec[%d] ToPAF: %v", idx, err)
	}
	if got := pafRec.String(); got != want.paf {
		t.Fatalf("rec[%d] paf mismatch:\n got: %s\nwant: %s", idx, got, want.paf)
	}
}

func TestConsecutiveIndelCoalescingAndSkipDeltas(t *testing.T) {
	// Multiple consecutive indels (l=0 => +1/+1 -> 2D, -1/-1 -> 2I) without trailing newline.
	input := "r.fa q.fa\nNUCMER\n>r q 50 50\n1 10 1 10 2 2 0\n1\n1\n-1\n-1\n0"
	var recs []delta.T
	for rec, err := range delta.Iter(t.Context(), strings.NewReader(input)) {
		if err != nil {
			t.Fatalf("Iter: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 1 {
		t.Fatalf("got %d records, want 1", len(recs))
	}
	pafRec, err := recs[0].ToPAF(true)
	if err != nil {
		t.Fatalf("ToPAF: %v", err)
	}
	want := "q\t50\t0\t10\t+\tr\t50\t0\t10\t10\t12\t0\tNM:i:2\tcg:Z:2D2I8M"
	if got := pafRec.String(); got != want {
		t.Fatalf("coalesced CIGAR mismatch:\n got: %s\nwant: %s", got, want)
	}

	// SkipDeltas must preserve AlignmentBlockLength and ResidueMatches.
	sc := delta.NewScanner(strings.NewReader(input), delta.WithSkipDeltas(true))
	defer func() { _ = sc.Close() }()
	if !sc.Scan(t.Context()) {
		t.Fatalf("expected record, err=%v", sc.Err())
	}
	skipped := sc.Data()
	if skipped.Deltas != nil {
		t.Fatalf("expected nil Deltas with WithSkipDeltas, got %v", skipped.Deltas)
	}
	if skipped.AlignmentBlockLength() != 12 || skipped.ResidueMatches() != 10 {
		t.Fatalf("got alen=%d matches=%d, want 12/10", skipped.AlignmentBlockLength(), skipped.ResidueMatches())
	}
}

func TestPROMER(t *testing.T) {
	var recs []delta.T
	for rec, err := range delta.Iter(t.Context(), strings.NewReader(promerDelta)) {
		if err != nil {
			t.Fatalf("Iter promer: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 1 {
		t.Fatalf("got %d, want 1", len(recs))
	}
	r := recs[0]
	if r.Program != delta.ProgramPROMER || r.Strand != '-' || r.StopCodons != 1 || r.SimErrors != 2 {
		t.Fatalf("unexpected promer record: %+v", r)
	}
	if _, err := r.ToPAF(true); !errors.Is(err, delta.ErrUnsupportedPROMER) {
		t.Fatalf("expected ErrUnsupportedPROMER, got %v", err)
	}
	pafNoCG, err := r.ToPAF(false)
	if err != nil {
		t.Fatalf("ToPAF(false) promer: %v", err)
	}
	if pafNoCG.AlignmentBlockLength != 300 || pafNoCG.ResidueMatches != 288 {
		t.Fatalf("unexpected paf fields: %+v", pafNoCG)
	}
}

func TestWriterRoundTrip(t *testing.T) {
	ctx := t.Context()
	dr := delta.NewReader(strings.NewReader(sampleDelta))
	hdr, err := dr.ReadHeader()
	if err != nil {
		t.Fatalf("ReadHeader: %v", err)
	}
	sc := dr.Scanner()
	defer func() { _ = sc.Close() }()

	var buf bytes.Buffer
	w := delta.NewWriter(&buf)
	if err := w.WriteHeader(hdr); err != nil {
		t.Fatalf("WriteHeader: %v", err)
	}
	var orig []delta.T
	for sc.Scan(ctx) {
		rec := sc.Data()
		orig = append(orig, rec)
		if err := w.WriteRecord(rec); err != nil {
			t.Fatalf("WriteRecord: %v", err)
		}
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("Scan: %v", err)
	}
	if err := w.Flush(); err != nil {
		t.Fatalf("Flush: %v", err)
	}
	if buf.String() != sampleDelta {
		t.Fatalf("round-trip delta text differs:\n got:\n%s\nwant:\n%s", buf.String(), sampleDelta)
	}

	var reparsed []delta.T
	for rec, err := range delta.Iter(ctx, bytes.NewReader(buf.Bytes()), delta.WithBatchSize(1), delta.WithPrefetch(2)) {
		if err != nil {
			t.Fatalf("reparse: %v", err)
		}
		reparsed = append(reparsed, rec)
	}
	if len(reparsed) != len(orig) {
		t.Fatalf("reparsed %d, want %d", len(reparsed), len(orig))
	}
}

func TestReaderErrors(t *testing.T) {
	cases := []struct {
		name    string
		input   string
		wantErr error
	}{
		{name: "empty_file", input: "", wantErr: nil},
		{name: "header_only", input: "r q\nNUCMER\n", wantErr: nil},
		{name: "bad_header_line1", input: ">r q 10 10\n", wantErr: delta.ErrInvalidHeader},
		{name: "truncated_header", input: "r q\n", wantErr: delta.ErrInvalidHeader},
		{name: "bad_program", input: "r q\nBLASTN\n", wantErr: delta.ErrInvalidHeader},
		{name: "bad_group", input: "r q\nNUCMER\n>r q 10\n", wantErr: delta.ErrInvalidGroup},
		{name: "block_before_group", input: "r q\nNUCMER\n1 10 1 10 0 0 0\n0\n", wantErr: delta.ErrInvalidGroup},
		{name: "too_few_fields", input: "r q\nNUCMER\n>r q 10 10\n1 10 1\n", wantErr: delta.ErrTooFewFields},
		{name: "coords_out_of_range", input: "r q\nNUCMER\n>r q 10 10\n1 12 1 10 0 0 0\n0\n", wantErr: delta.ErrInvalidCoords},
		{name: "unterminated_block", input: "r q\nNUCMER\n>r q 10 10\n1 10 1 10 0 0 0\n", wantErr: delta.ErrUnterminatedBlock},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			sc := delta.NewScanner(strings.NewReader(tc.input))
			defer func() { _ = sc.Close() }()
			for sc.Scan(t.Context()) {
			}
			err := sc.Err()
			if tc.wantErr == nil {
				if err != nil {
					t.Fatalf("unexpected error: %v", err)
				}
				return
			}
			if !errors.Is(err, tc.wantErr) {
				t.Fatalf("got error %v, want errors.Is(..., %v)", err, tc.wantErr)
			}
		})
	}

	// Trailing span mismatch observed in real nucmer boundary extensions:
	// accepted by default (e.g. for delta filter/stats/ani/topaf --cigar=false),
	// rejected by WithStrictDeltas(true) and by ToPAF(true)/AppendCIGAR.
	mismatched := "r.fa q.fa\nNUCMER\n>IMGPR_plasmid_2687453176_000001 contig_28030_GH048 94019 24750\n85779 94019 10457 2214 6161 6161 0\n0\n"
	scStrict := delta.NewScanner(strings.NewReader(mismatched), delta.WithStrictDeltas(true))
	defer func() { _ = scStrict.Close() }()
	for scStrict.Scan(t.Context()) {
	}
	if err := scStrict.Err(); !errors.Is(err, delta.ErrInconsistentDelta) {
		t.Fatalf("WithStrictDeltas(true): got %v, want ErrInconsistentDelta", err)
	}

	var recs []delta.T
	for rec, err := range delta.Iter(t.Context(), strings.NewReader(mismatched)) {
		if err != nil {
			t.Fatalf("default Iter on boundary-mismatched block failed: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 1 || recs[0].AlignmentBlockLength() != 8244 {
		t.Fatalf("unexpected lenient record: %+v", recs)
	}
	if _, err := recs[0].ToPAF(false); err != nil {
		t.Fatalf("ToPAF(false) on boundary-mismatched block failed: %v", err)
	}
	if _, err := recs[0].ToPAF(true); !errors.Is(err, delta.ErrInconsistentDelta) {
		t.Fatalf("ToPAF(true) on boundary-mismatched block: got %v, want ErrInconsistentDelta", err)
	}
}

func TestFilterAndStats(t *testing.T) {
	ctx := t.Context()
	idx, err := index.Build(ctx, strings.NewReader(">ref1\nACGT\n"), index.WithMode(index.ModeIDOnly))
	if err != nil {
		t.Fatalf("index.Build: %v", err)
	}
	idxPath := filepath.Join(t.TempDir(), "ref.fidx")
	if err := idx.Save(idxPath); err != nil {
		t.Fatalf("idx.Save: %v", err)
	}
	expr, err := delta.ParseFilter("rname-in=" + idxPath + " && strand=- && errors=<=2 && identity=>=0.95")
	if err != nil {
		t.Fatalf("ParseFilter: %v", err)
	}

	stats, err := delta.ComputeStats(ctx, strings.NewReader(sampleDelta), delta.WithFilter(expr))
	if err != nil {
		t.Fatalf("ComputeStats: %v", err)
	}
	if stats.Records != 1 || stats.FilteredOut != 2 || stats.Reverse != 1 || stats.Forward != 0 {
		t.Fatalf("unexpected stats: %+v", stats)
	}
	if !strings.Contains(stats.String(), "filtered out: 2") {
		t.Fatalf("unexpected stats string: %s", stats.String())
	}

	expr2, err := delta.ParseFilter("qcov=>=0.35 && rcov=>=0.05 && sim-errors=>=3 && stop-codons=0 && matches=>=190 && alen=200")
	if err != nil {
		t.Fatalf("ParseFilter: %v", err)
	}
	stats2, err := delta.ComputeStats(ctx, strings.NewReader(sampleDelta), delta.WithFilter(expr2))
	if err != nil {
		t.Fatalf("ComputeStats 2: %v", err)
	}
	if stats2.Records != 1 || stats2.FilteredOut != 2 {
		t.Fatalf("unexpected stats2: %+v", stats2)
	}
}

func TestComputeANIMatchesPAFANI(t *testing.T) {
	ctx := t.Context()
	// Include split pair headers (ref1/qry1 appears twice) to verify blocks for the same pair accumulate.
	input := `ref.fa qry.fa
NUCMER
>ref1 qry1 1000 500
1 200 1 201 2 2 0
-50
0
>ref2 qry1 1000 500
1 150 1 150 5 5 0
0
>ref1 qry1 1000 500
250 449 250 449 4 4 0
0
`
	// Convert delta -> PAF lines cleanly and compare both scoring modes directly against paf/ani.Compute.
	var pafBuf bytes.Buffer
	for rec, err := range delta.Iter(ctx, strings.NewReader(input)) {
		if err != nil {
			t.Fatalf("Iter: %v", err)
		}
		p, err := rec.ToPAF(false)
		if err != nil {
			t.Fatalf("ToPAF: %v", err)
		}
		line, _ := p.AppendText(nil)
		pafBuf.Write(line)
		pafBuf.WriteByte('\n')
	}

	for _, scoring := range []pafani.Scoring{pafani.ScoringPAF2ANI, pafani.ScoringMUMmer} {
		got, gotSum, err := delta.ComputeANI(ctx, strings.NewReader(input),
			delta.WithANIOptions(pafani.WithScoring(scoring), pafani.WithWorkers(2)),
		)
		if err != nil {
			t.Fatalf("ComputeANI (%s): %v", scoring, err)
		}
		want, wantSum, err := pafani.Compute(ctx, bytes.NewReader(pafBuf.Bytes()),
			pafani.WithScoring(scoring), pafani.WithWorkers(2),
		)
		if err != nil {
			t.Fatalf("pafani.Compute (%s): %v", scoring, err)
		}
		if len(got) != len(want) {
			t.Fatalf("len mismatch (%s): got %d, want %d", scoring, len(got), len(want))
		}
		for i := range want {
			if got[i] != want[i] {
				t.Fatalf("result[%d] (%s) mismatch:\n got: %+v\nwant: %+v", i, scoring, got[i], want[i])
			}
		}
		if gotSum.Alignments != wantSum.Alignments || gotSum.CandidatePairs != wantSum.CandidatePairs || gotSum.PairsDropped != wantSum.PairsDropped {
			t.Fatalf("summary mismatch (%s): got %+v, want %+v", scoring, gotSum, wantSum)
		}
	}
}

// TestWriterRoundTripPROMER checks that the orientation of each sequence is
// preserved: promer writes the reference coordinates descending for a
// reverse reading frame of the reference, which the strand alone does not
// capture.
func TestWriterRoundTripPROMER(t *testing.T) {
	input := `/tmp/ref.fa /tmp/qry.fa
PROMER
>r1 q1 900 600
1 300 1 300 4 2 0
0
1 300 600 301 4 2 1
10
0
300 1 1 300 3 1 0
-7
0
300 1 600 301 2 2 0
0
`
	type orient struct {
		strand      byte
		refReversed bool
	}
	want := []orient{{'+', false}, {'-', false}, {'-', true}, {'+', true}}
	var buf bytes.Buffer
	dr := delta.NewReader(strings.NewReader(input))
	hdr, err := dr.ReadHeader()
	if err != nil {
		t.Fatalf("ReadHeader: %v", err)
	}
	w := delta.NewWriter(&buf)
	if err := w.WriteHeader(hdr); err != nil {
		t.Fatal(err)
	}
	sc := dr.Scanner()
	defer func() { _ = sc.Close() }()
	i := 0
	for sc.Scan(t.Context()) {
		rec := sc.Data()
		if i >= len(want) {
			t.Fatalf("too many records")
		}
		if got := (orient{rec.Strand, rec.RefReversed}); got != want[i] {
			t.Errorf("rec[%d]: got %c/%v, want %c/%v", i, got.strand, got.refReversed, want[i].strand, want[i].refReversed)
		}
		if rec.RefStart != 0 || rec.RefEnd != 300 {
			t.Errorf("rec[%d]: reference not normalized: [%d, %d)", i, rec.RefStart, rec.RefEnd)
		}
		if err := w.WriteRecord(rec); err != nil {
			t.Fatal(err)
		}
		i++
	}
	if err := sc.Err(); err != nil {
		t.Fatal(err)
	}
	if i != len(want) {
		t.Fatalf("got %d records, want %d", i, len(want))
	}
	if err := w.Flush(); err != nil {
		t.Fatal(err)
	}
	if buf.String() != input {
		t.Errorf("round trip differs:\n got:\n%s\nwant:\n%s", buf.String(), input)
	}
}
