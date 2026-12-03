// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"context"
	"errors"
	"fmt"
	"io"
	"maps"
	"math"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"

	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/fasta/index"
)

// fastaInput is a FASTA file to compare on.
type fastaInput struct {
	name, path string
}

// fixturePath returns the absolute path of a file in testdata, since the
// tools are run in temporary directories.
func fixturePath(t *testing.T, elems ...string) string {
	t.Helper()
	p, err := filepath.Abs(filepath.Join(append([]string{"testdata"}, elems...)...))
	if err != nil {
		t.Fatal(err)
	}
	return p
}

// fastaInputs returns the seqkit fixtures and a synthetic draft assembly.
func fastaInputs(t *testing.T) []fastaInput {
	t.Helper()
	var inputs []fastaInput
	for _, name := range []string{
		"contigs.fa", "viruses.fasta", "hsa.fa", "SIRV_150601a.fasta", "hairpin.fa.gz",
		"mouse-p53-cds.fna", "Lactococcus-lactis-phage-BK5-T-ORF25.fasta", "titin.fas",
	} {
		inputs = append(inputs, fastaInput{name: name, path: fixturePath(t, "seqkit", name)})
	}
	// An even number of contigs, so that the median is the mean of the two
	// middle lengths.
	asm := filepath.Join(t.TempDir(), "assembly.fa")
	writeFile(t, asm, fastaBytes(60, newSynth(11).assembly(400, 3000)...))
	return append(inputs, fastaInput{name: "synthetic-assembly", path: asm})
}

func readFASTA(t *testing.T, path string) []fasta.T {
	t.Helper()
	var recs []fasta.T
	for rec, err := range fasta.Iter(context.Background(), openData(t, path)) {
		if err != nil {
			t.Fatalf("%s: %v", path, err)
		}
		recs = append(recs, rec)
	}
	return recs
}

func atoi(t *testing.T, s string) int64 {
	t.Helper()
	v, err := strconv.ParseInt(s, 10, 64)
	if err != nil {
		t.Fatalf("%q: %v", s, err)
	}
	return v
}

func atof(t *testing.T, s string) float64 {
	t.Helper()
	v, err := strconv.ParseFloat(s, 64)
	if err != nil {
		t.Fatalf("%q: %v", s, err)
	}
	return v
}

// roundedEqual reports whether got, rounded to places decimal places,
// agrees with want, as printed by a tool to that many places. It allows for
// either rounding rule at a tie, since seqkit rounds 40.625 to 40.62 and
// computes its values in a different order, so got may differ from the
// tool's unrounded value in the last bit.
func roundedEqual(got, want float64, places int) bool {
	half := 0.5 * math.Pow(10, -float64(places))
	return math.Abs(got-want) <= half*(1+1e-9)
}

// TestFASTAStatsVsSeqkit compares fasta.ComputeStats with seqkit stats.
func TestFASTAStatsVsSeqkit(t *testing.T) {
	requireTools(t, "seqkit")
	ctx := context.Background()
	for _, in := range fastaInputs(t) {
		t.Run(in.name, func(t *testing.T) {
			rows := tsvRows(t, runTool(t, t.TempDir(), "seqkit", "stats", "--all", "--tabular", "-N", "90", in.path))
			if len(rows) != 1 {
				t.Fatalf("seqkit stats: %d rows", len(rows))
			}
			want := rows[0]
			got, err := fasta.ComputeStats(ctx, openData(t, in.path))
			if err != nil {
				t.Fatal(err)
			}
			for _, c := range []struct {
				col string
				got int64
			}{
				{"num_seqs", got.Records},
				{"sum_len", got.TotalBases},
				{"min_len", got.MinLength},
				{"max_len", got.MaxLength},
				{"N50", got.N50()},
				{"N50_num", got.L50()},
				{"N90", got.N90()},
				{"sum_gap", got.Bases.Gap},
			} {
				if w := atoi(t, want[c.col]); c.got != w {
					t.Errorf("%s: got %d, seqkit %d", c.col, c.got, w)
				}
			}
			if g, w := got.MeanLength(), atof(t, want["avg_len"]); !roundedEqual(g, w, 1) {
				t.Errorf("avg_len: got %v, seqkit %v", g, w)
			}
			if g, w := got.MedianLength(), atof(t, want["Q2"]); g != w {
				t.Errorf("Q2 (median): got %v, seqkit %v", g, w)
			}
			if want["type"] == "Protein" {
				// seqkit counts X, not N, and reports no GC for protein.
				return
			}
			if g, w := got.Bases.N, atoi(t, want["sum_n"]); g != w {
				t.Errorf("sum_n: got %d, seqkit %d", g, w)
			}
			// seqkit's GC(%) is (G+C) over all bases, whereas Stats.GCContent
			// is over A, C, G and T only, so compare using the base counts.
			gc := float64(got.Bases.G+got.Bases.C) / float64(got.TotalBases) * 100
			if g, w := gc, atof(t, want["GC(%)"]); !roundedEqual(g, w, 2) {
				t.Errorf("GC(%%): got %v, seqkit %v", g, w)
			}
		})
	}
}

// TestFASTARecordsVsSeqkit compares each record's ID, length and GC content
// with seqkit fx2tab, whose GC is, like fasta.T.GCContent, over A, C, G and
// T only.
func TestFASTARecordsVsSeqkit(t *testing.T) {
	requireTools(t, "seqkit")
	for _, in := range fastaInputs(t) {
		t.Run(in.name, func(t *testing.T) {
			rows := tsvRows(t, runTool(t, t.TempDir(), "seqkit", "fx2tab", "--name", "--only-id", "--length", "--gc", "--header-line", in.path))
			recs := readFASTA(t, in.path)
			if len(recs) != len(rows) {
				t.Fatalf("got %d records, seqkit %d", len(recs), len(rows))
			}
			protein := in.name == "titin.fas" || strings.HasPrefix(in.name, "Lactococcus")
			for i, rec := range recs {
				row := rows[i]
				if rec.ID != row["#id"] || rec.Len() != atoi(t, row["length"]) {
					t.Fatalf("record %d: got %s/%d, seqkit %s/%s", i, rec.ID, rec.Len(), row["#id"], row["length"])
				}
				if protein {
					continue
				}
				if g, w := rec.GCContent()*100, atof(t, row["GC"]); !roundedEqual(g, w, 2) {
					t.Errorf("record %s: GC got %v, seqkit %v", rec.ID, g, w)
				}
			}
		})
	}
}

// TestFASTAEmptyIDsDivergence records a deliberate difference: seqkit
// accepts records with an empty ID, whereas fasta rejects them.
func TestFASTAEmptyIDsDivergence(t *testing.T) {
	requireTools(t, "seqkit")
	path := fixturePath(t, "seqkit", "empty_id_and_seq.fa")
	rows := tsvRows(t, runTool(t, t.TempDir(), "seqkit", "stats", "--tabular", path))
	if got := rows[0]["num_seqs"]; got != "11" {
		t.Errorf("seqkit now reports %s records, not 11; review this divergence", got)
	}
	if _, err := fasta.ComputeStats(context.Background(), openData(t, path)); !errors.Is(err, fasta.ErrEmptyHeader) {
		t.Errorf("expected fasta.ErrEmptyHeader, got %v", err)
	}
}

// filteredIDs returns the IDs of the records in path that match expr.
func filteredIDs(t *testing.T, path, expr string) []string {
	t.Helper()
	e, err := fasta.ParseFilter(expr)
	if err != nil {
		t.Fatal(err)
	}
	var ids []string
	for _, rec := range readFASTA(t, path) {
		if rec.Filter(e) {
			ids = append(ids, rec.ID)
		}
	}
	return ids
}

// seqkitIDs returns the IDs of the records output by a seqkit command.
func seqkitIDs(t *testing.T, args ...string) []string {
	t.Helper()
	dir := t.TempDir()
	out := runToolTo(t, dir, "out.fa", "seqkit", args...)
	return nonEmptyLines(runTool(t, dir, "seqkit", "seq", "--name", "--only-id", out))
}

// TestFASTAFilterVsSeqkit compares fasta filter expressions with the
// equivalent seqkit seq and grep commands.
func TestFASTAFilterVsSeqkit(t *testing.T) {
	requireTools(t, "seqkit")
	hairpin := fixturePath(t, "seqkit", "hairpin.fa.gz")
	sirv := fixturePath(t, "seqkit", "SIRV_150601a.fasta")
	asm := filepath.Join(t.TempDir(), "assembly.fa")
	writeFile(t, asm, fastaBytes(70, newSynth(12).assembly(300, 2000)...))
	for _, tc := range []struct {
		name, path, expr string
		seqkit           []string
	}{
		{"min length", hairpin, "len=>=120", []string{"seq", "--min-len", "120"}},
		{"max length", hairpin, "len=<=60", []string{"seq", "--max-len", "60"}},
		{"length range", asm, "len=>=1500 && len=<=4000", []string{"seq", "--min-len", "1500", "--max-len", "4000"}},
		{"id regexp", hairpin, "id-re=^hsa-mir-1", []string{"grep", "--use-regexp", "--pattern", "^hsa-mir-1"}},
		{"id glob", hairpin, "id=mmu-let-7*", []string{"grep", "--use-regexp", "--pattern", "^mmu-let-7"}},
		{"description regexp", hairpin, "desc-re='Homo sapiens'", []string{"grep", "--by-name", "--use-regexp", "--pattern", "Homo sapiens"}},
		{"sequence regexp", hairpin, "seq-re=UGAGGUAG", []string{"grep", "--by-seq", "--only-positive-strand", "--use-regexp", "--pattern", "UGAGGUAG"}},
		{"sequence regexp dna", sirv, "seq-re=GATTACA", []string{"grep", "--by-seq", "--only-positive-strand", "--use-regexp", "--pattern", "GATTACA"}},
		{"sequence character class", asm, "seq-re=[RYKMSW]", []string{"grep", "--by-seq", "--only-positive-strand", "--use-regexp", "--pattern", "[RYKMSW]"}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			want := seqkitIDs(t, append(tc.seqkit, tc.path)...)
			got := filteredIDs(t, tc.path, tc.expr)
			if len(want) == 0 {
				t.Fatal("seqkit selected no records; the test case is not useful")
			}
			if !slices.Equal(got, want) {
				t.Errorf("%q selected %d records, seqkit %d\nonly ours: %v\nonly seqkit: %v",
					tc.expr, len(got), len(want), difference(got, want), difference(want, got))
			}
		})
	}
}

// difference returns the elements of a that are not in b, up to 10.
func difference(a, b []string) []string {
	in := make(map[string]bool, len(b))
	for _, s := range b {
		in[s] = true
	}
	var out []string
	for _, s := range a {
		if !in[s] && len(out) < 10 {
			out = append(out, s)
		}
	}
	return out
}

func buildIndex(t *testing.T, path string, opts ...index.Option) *index.T {
	t.Helper()
	idx, err := index.Build(context.Background(), openData(t, path), opts...)
	if err != nil {
		t.Fatal(err)
	}
	return idx
}

// TestFASTAIndexVsSamtoolsFaidx compares the IDs and lengths recorded by
// index.Build, in every mode, with a samtools faidx index.
func TestFASTAIndexVsSamtoolsFaidx(t *testing.T) {
	requireTools(t, "samtools")
	for _, in := range fastaInputs(t) {
		t.Run(in.name, func(t *testing.T) {
			dir := t.TempDir()
			src := filepath.Join(dir, "in.fa")
			data, err := io.ReadAll(openData(t, in.path))
			if err != nil {
				t.Fatal(err)
			}
			writeFile(t, src, data)
			runTool(t, dir, "samtools", "faidx", src)
			fai, err := os.ReadFile(src + ".fai")
			if err != nil {
				t.Fatal(err)
			}
			lines := nonEmptyLines(fai)
			for _, mode := range index.Modes() {
				checkIndexVsFai(t, buildIndex(t, src, index.WithMode(mode)), mode, lines)
			}
		})
	}
}

// checkIndexVsFai compares idx with the lines of a samtools .fai file.
func checkIndexVsFai(t *testing.T, idx *index.T, mode index.Mode, lines []string) {
	t.Helper()
	if idx.NumSeqs() != len(lines) {
		t.Fatalf("%v: %d sequences, samtools %d", mode, idx.NumSeqs(), len(lines))
	}
	var total int64
	for _, line := range lines {
		f := strings.Split(line, "\t")
		length := atoi(t, f[1])
		total += length
		e, ok := idx.Info(f[0])
		if !ok || !idx.HasID(f[0]) || int64(e.Length) != length { // #nosec G115 -- lengths are small
			t.Fatalf("%v: %s: got %+v, %v; samtools length %d", mode, f[0], e, ok, length)
		}
	}
	if idx.TotalBases() != total {
		t.Errorf("%v: %d bases, samtools %d", mode, idx.TotalBases(), total)
	}
	if idx.HasID("not-a-sequence-id") {
		t.Errorf("%v: unexpected ID", mode)
	}
}

// locateKey identifies a match as reported by both seqkit locate and
// index.LocateRC: the sequence ID, 0-based start and strand.
type locateKey struct {
	id     string
	start  uint64
	strand byte
}

// locatePatterns returns patterns drawn from recs, their reverse
// complements, low-complexity patterns, and patterns absent from recs.
func locatePatterns(s *synth, recs []fasta.T) []string {
	var pats []string
	for len(pats) < 60 {
		rec := recs[s.rng.IntN(len(recs))]
		n := 5 + s.rng.IntN(20)
		if len(rec.Seq) <= n {
			continue
		}
		start := s.rng.IntN(len(rec.Seq) - n)
		pat := strings.ToUpper(string(rec.Seq[start : start+n]))
		if strings.ContainsAny(pat, "NRYKMSW") {
			continue // seqkit treats these as degenerate only with -d
		}
		pats = append(pats, pat)
		if len(pats)%3 == 0 {
			pats = append(pats, string(reverseComplement([]byte(pat))))
		}
	}
	return append(pats, "AAAAAA", "ACGTACGT", "GATTACA", "TTTTTTTTTT", string(s.genome(30)))
}

// TestFASTALocateVsSeqkit compares index.LocateRC and index.CountRC on an
// FM-index with seqkit locate.
func TestFASTALocateVsSeqkit(t *testing.T) {
	requireTools(t, "seqkit")
	asm := filepath.Join(t.TempDir(), "assembly.fa")
	writeFile(t, asm, fastaBytes(60, newSynth(13).assembly(60, 4000)...))
	for _, in := range []fastaInput{
		{"SIRV", fixturePath(t, "seqkit", "SIRV_150601a.fasta")},
		{"synthetic-assembly", asm},
	} {
		t.Run(in.name, func(t *testing.T) {
			recs := readFASTA(t, in.path)
			pats := locatePatterns(newSynth(14), recs)
			want := seqkitLocate(t, in.path, pats)
			idx := buildIndex(t, in.path, index.WithSASampleRate(4))
			for i, p := range pats {
				name := fmt.Sprintf("p%d", i)
				w := want[name]
				if p == string(reverseComplement([]byte(p))) {
					// seqkit reports each match of a palindrome on both
					// strands; index.LocateRC reports it once.
					w = filterStrand(w, '+')
				}
				if got := indexLocate(idx, p); !maps.Equal(got, w) {
					t.Errorf("pattern %s %q: %d matches, seqkit %d", name, p, len(got), len(w))
				}
				if c := idx.CountRC([]byte(p)); c != int64(len(w)) {
					t.Errorf("pattern %s %q: CountRC %d, seqkit %d", name, p, c, len(w))
				}
				if idx.ContainsRC([]byte(p)) != (len(w) > 0) {
					t.Errorf("pattern %s %q: ContainsRC disagrees with seqkit", name, p)
				}
			}
		})
	}
}

// seqkitLocate runs seqkit locate for pats, named p0, p1, ..., on both
// strands of path, returning the matches of each pattern by name.
func seqkitLocate(t *testing.T, path string, pats []string) map[string]map[locateKey]bool {
	t.Helper()
	dir := t.TempDir()
	patFile := filepath.Join(dir, "patterns.fa")
	var prec []record
	for i, p := range pats {
		prec = append(prec, record{id: fmt.Sprintf("p%d", i), seq: []byte(p)})
	}
	writeFile(t, patFile, fastaBytes(1000, prec...))
	out := runTool(t, dir, "seqkit", "locate", "--ignore-case", "--pattern-file", patFile, path)
	want := map[string]map[locateKey]bool{}
	for _, row := range tsvRows(t, out) {
		name := row["patternName"]
		if want[name] == nil {
			want[name] = map[locateKey]bool{}
		}
		want[name][locateKey{row["seqID"], uint64(atoi(t, row["start"]) - 1), row["strand"][0]}] = true // #nosec G115 -- positions are positive
	}
	return want
}

// indexLocate returns all of the matches of p reported by idx.LocateRC.
func indexLocate(idx *index.T, p string) map[locateKey]bool {
	got := map[locateKey]bool{}
	for _, m := range idx.LocateRC([]byte(p), 0) {
		strand := byte('+')
		if m.ReverseComplement {
			strand = '-'
		}
		got[locateKey{m.ID, m.Offset, strand}] = true
	}
	return got
}

func filterStrand(m map[locateKey]bool, strand byte) map[locateKey]bool {
	out := map[locateKey]bool{}
	for k := range m {
		if k.strand == strand {
			out[k] = true
		}
	}
	return out
}

// TestKmerIndexVsJellyfish checks a kmer-mode index against the canonical
// k-mers counted by jellyfish: every k-mer that jellyfish counts must be
// found, and k-mers that it does not count must not be found, allowing for
// the filter's small false positive rate. Like jellyfish, the index skips
// k-mers containing N or other non-ACGT bytes.
func TestKmerIndexVsJellyfish(t *testing.T) {
	requireTools(t, "jellyfish")
	const k = 21
	s := newSynth(15)
	g := s.genome(150_000)
	for i := 1000; i < len(g); i += 7919 {
		// Scaffolding gaps and soft-masking.
		copy(g[i:], strings.Repeat("N", 40))
		for j := i + 500; j < i+800; j++ {
			g[j] += 'a' - 'A'
		}
	}
	dir := t.TempDir()
	src := filepath.Join(dir, "genome.fa")
	writeFile(t, src, fastaBytes(80, record{id: "chr", seq: g}))
	runTool(t, dir, "jellyfish", "count", "--mer-len", strconv.Itoa(k), "--size", "1M", "--canonical", "--output", "mers.jf", src)
	dump := nonEmptyLines(runTool(t, dir, "jellyfish", "dump", "--column", "mers.jf"))

	idx := buildIndex(t, src, index.WithMode(index.ModeKmer), index.WithKmerSize(k))
	counted := make(map[string]bool, len(dump))
	for _, line := range dump {
		kmer, _, _ := strings.Cut(line, " ")
		counted[kmer] = true
		rc := reverseComplement([]byte(kmer))
		if !idx.Contains([]byte(kmer)) || !idx.Contains(rc) {
			t.Fatalf("k-mer %s, counted by jellyfish, is not in the index", kmer)
		}
	}
	// Every k-mer of the genome without an N is counted by jellyfish; check
	// that this holds, so that the comparison above is complete.
	upper := []byte(strings.ToUpper(string(g)))
	var expected int
	seen := map[string]bool{}
	for i := 0; i+k <= len(upper); i++ {
		w := string(upper[i : i+k])
		if strings.Contains(w, "N") {
			continue
		}
		c := min(w, string(reverseComplement([]byte(w))))
		if !seen[c] {
			seen[c] = true
			expected++
		}
	}
	if expected != len(counted) {
		t.Errorf("jellyfish counted %d distinct canonical k-mers, expected %d", len(counted), expected)
	}

	// k-mers spanning an N are skipped by both.
	if idx.Contains(upper[1000-10 : 1000-10+k]) {
		t.Error("a k-mer containing N was found")
	}
	// Random k-mers that jellyfish did not count.
	var negatives, fps int
	for negatives < 20000 {
		kmer := s.genome(k)
		c := min(string(kmer), string(reverseComplement(kmer)))
		if counted[c] {
			continue
		}
		negatives++
		if idx.Contains(kmer) {
			fps++
		}
	}
	// The 16-bit binary fuse filter has a false positive rate of about
	// 1.5e-5 per k-mer.
	if fps > 5 {
		t.Errorf("%d false positives in %d k-mers absent from jellyfish's counts", fps, negatives)
	}
}
