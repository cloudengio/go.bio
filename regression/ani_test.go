// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"bytes"
	"context"
	"encoding/csv"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"

	"cloudeng.io/bio/formats/ani"
)

// aniGenome is a synthetic genome with a known divergence from the
// reference genome.
type aniGenome struct {
	file string
	ani  float64 // expected ANI with the reference, as a percentage
}

// aniGenomes are the reference (ref.fa) and its variants with 1%, 3% and 6%
// substitutions and, for alignment fractions below 100%, a variant with 1%
// substitutions and a 20% deletion.
var aniGenomes = []aniGenome{
	{"ref.fa", 100}, {"g1.fa", 99}, {"g3.fa", 97}, {"g6.fa", 94}, {"gdel.fa", 99},
}

// aniOutput is the output of an ANI tool, with its expected records parsed
// independently of the package under test.
type aniOutput struct {
	name   string
	format ani.Format
	path   string
	want   []aniWant
	// tolerance is how far the tool's estimate of a genome's ANI with the
	// reference may be from the truth, in percentage points.
	tolerance float64
}

// aniWant is an expected record; absent metrics are NaN.
type aniWant struct {
	query, ref string
	ani        float64
	afQuery    float64
	afRef      float64
	distance   float64
}

var nan = math.NaN()

// aniData runs the ANI tools once and is shared by the ANI tests, since
// generating the genomes and running the tools takes a few seconds.
var aniData = struct {
	once    sync.Once
	dir     string
	outputs []aniOutput
}{}

func aniOutputs(t *testing.T) []aniOutput {
	t.Helper()
	requireTools(t, "fastANI", "skani", "mash", "sourmash")
	aniData.once.Do(func() {
		dir, err := os.MkdirTemp("", "bio-regression-ani-")
		if err != nil {
			t.Fatal(err)
		}
		aniData.dir = dir
		aniData.outputs = generateANIOutputs(t, dir)
	})
	if aniData.outputs == nil {
		t.Fatal("generating the ANI tool outputs failed")
	}
	return aniData.outputs
}

func generateANIOutputs(t *testing.T, dir string) []aniOutput {
	s := newSynth(31)
	ref := s.genome(500_000)
	del := s.substitute(ref, 0.01)
	del = append(del[:200_000:200_000], del[300_000:]...)
	for _, g := range []struct {
		file string
		seq  []byte
	}{
		{"ref.fa", ref}, {"g1.fa", s.substitute(ref, 0.01)}, {"g3.fa", s.substitute(ref, 0.03)},
		{"g6.fa", s.substitute(ref, 0.06)}, {"gdel.fa", del},
	} {
		writeFile(t, filepath.Join(dir, g.file), fastaBytes(80, record{id: strings.TrimSuffix(g.file, ".fa"), seq: g.seq}))
	}
	var files []string
	for _, g := range aniGenomes {
		files = append(files, g.file)
	}
	writeFile(t, filepath.Join(dir, "genomes.txt"), []byte(strings.Join(files, "\n")+"\n"))
	queries := files[1:]

	runTool(t, dir, "fastANI", "--ql", "genomes.txt", "--rl", "genomes.txt", "-o", "fastani.txt")
	skaniDist := runToolTo(t, dir, "skani-dist.tsv", "skani", append([]string{"dist", "-r", "ref.fa", "-q"}, queries...)...)
	skaniTriangle := runToolTo(t, dir, "skani-triangle.tsv", "skani", append([]string{"triangle", "-E"}, files...)...)
	runTool(t, dir, "mash", append([]string{"sketch", "-o", "genomes"}, files...)...)
	mashDist := runToolTo(t, dir, "mash.tsv", "mash", "dist", "genomes.msh", "genomes.msh")
	for _, f := range files {
		runTool(t, dir, "sourmash", "sketch", "dna", "-p", "k=31,scaled=100", "-o", f+".sig", f)
		// The same sketches with a name, which sourmash reports in its
		// name column in place of the filename.
		runTool(t, dir, "sourmash", "sketch", "dna", "-p", "k=31,scaled=100", "--name", "named-"+f, "-o", "named-"+f+".sig", f)
	}
	sigs := func(prefix string, names ...string) []string {
		var out []string
		for _, n := range names {
			out = append(out, prefix+n+".sig")
		}
		return out
	}
	search := func(out, prefix string) string {
		args := append([]string{"search", "--threshold", "0", "-o", out, prefix + "g1.fa.sig"}, sigs(prefix, files...)...)
		runTool(t, dir, "sourmash", args...)
		return filepath.Join(dir, out)
	}
	gather := func(out, prefix string) string {
		args := append([]string{"gather", "--threshold-bp", "0", "-o", out, prefix + "gdel.fa.sig"}, sigs(prefix, "ref.fa", "g6.fa")...)
		runTool(t, dir, "sourmash", args...)
		return filepath.Join(dir, out)
	}
	return []aniOutput{
		{"fastANI", ani.FormatFastANI, filepath.Join(dir, "fastani.txt"), wantFastANI(t, filepath.Join(dir, "fastani.txt")), 1},
		{"skani dist", ani.FormatSkani, skaniDist, wantSkani(t, skaniDist), 1},
		{"skani triangle", ani.FormatSkani, skaniTriangle, wantSkani(t, skaniTriangle), 1},
		{"mash dist", ani.FormatMash, mashDist, wantMash(t, mashDist), 1.5},
		{"sourmash search", ani.FormatSourmash, search("search.csv", ""), wantSourmash(t, filepath.Join(dir, "search.csv"), "ani"), 1.5},
		{"sourmash search named", ani.FormatSourmash, search("search-named.csv", "named-"), wantSourmash(t, filepath.Join(dir, "search-named.csv"), "ani"), 1.5},
		{"sourmash gather", ani.FormatSourmash, gather("gather.csv", ""), wantSourmash(t, filepath.Join(dir, "gather.csv"), "average_containment_ani"), 1.5},
	}
}

func readLines(t *testing.T, path string) []string {
	t.Helper()
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	return nonEmptyLines(data)
}

func wantFastANI(t *testing.T, path string) []aniWant {
	var want []aniWant
	for _, line := range readLines(t, path) {
		f := strings.Fields(line)
		a := atof(t, f[2])
		want = append(want, aniWant{query: f[0], ref: f[1], ani: a,
			afQuery: atof(t, f[3]) / atof(t, f[4]) * 100, afRef: nan, distance: 1 - a/100})
	}
	return want
}

func wantSkani(t *testing.T, path string) []aniWant {
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	var want []aniWant
	for _, row := range tsvRows(t, data) {
		a := atof(t, row["ANI"])
		want = append(want, aniWant{query: row["Query_file"], ref: row["Ref_file"], ani: a,
			afQuery: atof(t, row["Align_fraction_query"]), afRef: atof(t, row["Align_fraction_ref"]), distance: 1 - a/100})
	}
	return want
}

func wantMash(t *testing.T, path string) []aniWant {
	var want []aniWant
	for _, line := range readLines(t, path) {
		f := strings.Split(line, "\t")
		d := atof(t, f[2])
		want = append(want, aniWant{query: f[1], ref: f[0], ani: (1 - d) * 100, afQuery: nan, afRef: nan, distance: d})
	}
	return want
}

// wantSourmash parses sourmash CSV output, whose reference is its name
// column, or its filename column if the signature has no name.
func wantSourmash(t *testing.T, path, aniCol string) []aniWant {
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	rows, err := csv.NewReader(bytes.NewReader(data)).ReadAll()
	if err != nil {
		t.Fatal(err)
	}
	col := map[string]int{}
	for i, h := range rows[0] {
		col[h] = i
	}
	var want []aniWant
	for _, r := range rows[1:] {
		ref := r[col["name"]]
		if ref == "" {
			ref = r[col["filename"]]
		}
		a := atof(t, r[col[aniCol]]) * 100
		want = append(want, aniWant{query: r[col["query_filename"]], ref: ref, ani: a, afQuery: nan, afRef: nan, distance: 1 - a/100})
	}
	return want
}

func readANI(t *testing.T, path string, format ani.Format) []ani.T {
	t.Helper()
	var recs []ani.T
	for rec, err := range ani.Iter(context.Background(), openData(t, path), ani.WithFormat(format)) {
		if err != nil {
			t.Fatalf("%s (%s): %v", path, format, err)
		}
		recs = append(recs, rec)
	}
	return recs
}

func closeTo(got, want float64) bool {
	if math.IsNaN(want) {
		return true
	}
	return math.Abs(got-want) <= 1e-9*math.Max(1, math.Abs(want))
}

// TestANIRecordsVsTools checks that each tool's output is parsed, with its
// format given and detected automatically, to the values that the tool
// wrote, and that the tools' estimates are close to the synthetic genomes'
// known ANI, which checks the test data itself.
func TestANIRecordsVsTools(t *testing.T) {
	truth := map[string]float64{}
	for _, g := range aniGenomes {
		truth[g.file] = g.ani
	}
	for _, out := range aniOutputs(t) {
		t.Run(out.name, func(t *testing.T) {
			recs := readANI(t, out.path, out.format)
			if len(recs) != len(out.want) || len(recs) == 0 {
				t.Fatalf("parsed %d records, want %d", len(recs), len(out.want))
			}
			auto := readANI(t, out.path, ani.FormatAuto)
			for i, rec := range recs {
				checkANIRecord(t, out, i, rec, auto[i], truth)
			}
		})
	}
}

// checkANIRecord compares the i'th record of out, as parsed with its
// format and with auto-detection, with the tool's output and the truth.
func checkANIRecord(t *testing.T, out aniOutput, i int, rec, auto ani.T, truth map[string]float64) {
	t.Helper()
	w := out.want[i]
	if rec.Format != out.format || rec.Query != w.query || rec.Reference != w.ref ||
		!closeTo(rec.ANI, w.ani) || !closeTo(rec.AlignFractionQuery, w.afQuery) ||
		!closeTo(rec.AlignFractionRef, w.afRef) || !closeTo(rec.Distance, w.distance) {
		t.Errorf("record %d: got %+v\nwant %+v", i, rec, w)
	}
	if auto.Query != rec.Query || auto.Reference != rec.Reference || auto.ANI != rec.ANI || auto.Format != rec.Format {
		t.Errorf("record %d: auto-detected %+v, want %+v", i, auto, rec)
	}
	if exp, ok := expectedANI(truth, w); ok && math.Abs(rec.ANI-exp) > out.tolerance {
		t.Errorf("%s vs %s: %s estimated ANI %.3f, expected about %.1f", w.query, w.ref, out.name, rec.ANI, exp)
	}
}

// expectedANI returns the known ANI of a comparison with the reference.
func expectedANI(truth map[string]float64, w aniWant) (float64, bool) {
	q, r := baseGenome(w.query), baseGenome(w.ref)
	if r == "ref.fa" && q != "ref.fa" {
		return truth[q], true
	}
	if q == "ref.fa" && r != "ref.fa" {
		return truth[r], true
	}
	return 0, false
}

// baseGenome returns the genome file named by a tool, without the
// directories, signature suffixes and name prefixes added by the tests.
func baseGenome(name string) string {
	name = strings.TrimPrefix(filepath.Base(name), "named-")
	return strings.TrimSuffix(name, ".sig")
}

// TestANIStatsVsTools compares ani.ComputeStats with statistics computed
// from the independently parsed tool output.
func TestANIStatsVsTools(t *testing.T) {
	for _, out := range aniOutputs(t) {
		t.Run(out.name, func(t *testing.T) {
			s, err := ani.ComputeStats(context.Background(), openData(t, out.path), ani.WithANIOptions(ani.WithFormat(out.format)))
			if err != nil {
				t.Fatal(err)
			}
			var self int64
			var aniStats ani.MetricStats
			for _, w := range out.want {
				if w.query == w.ref {
					self++
				}
				aniStats.Add(w.ani)
			}
			if s.Records != int64(len(out.want)) || s.SelfMatches != self {
				t.Errorf("records %d, self %d; want %d, %d", s.Records, s.SelfMatches, len(out.want), self)
			}
			if s.ANI.Records != aniStats.Records || !closeTo(s.ANI.Min, aniStats.Min) ||
				!closeTo(s.ANI.Max, aniStats.Max) || !closeTo(s.ANI.Mean(), aniStats.Mean()) {
				t.Errorf("ANI stats: got %+v (mean %v), want %+v (mean %v)", s.ANI, s.ANI.Mean(), aniStats, aniStats.Mean())
			}
		})
	}
}

// TestANIFilterVsTools compares ani filter expressions with the same
// conditions applied to the independently parsed tool output.
func TestANIFilterVsTools(t *testing.T) {
	for _, tc := range []struct {
		expr string
		keep func(w aniWant) bool
	}{
		{"ani=>=98", func(w aniWant) bool { return w.ani >= 98 }},
		{"ani=<96 && self=false", func(w aniWant) bool { return w.ani < 96 && w.query != w.ref }},
		{"self=true", func(w aniWant) bool { return w.query == w.ref }},
		{"ref=*ref.fa*", func(w aniWant) bool { return strings.Contains(w.ref, "ref.fa") }},
		{"query-re=g[13]", func(w aniWant) bool { return strings.Contains(w.query, "g1") || strings.Contains(w.query, "g3") }},
	} {
		t.Run(tc.expr, func(t *testing.T) {
			expr, err := ani.ParseFilter(tc.expr)
			if err != nil {
				t.Fatal(err)
			}
			for _, out := range aniOutputs(t) {
				var got, want []string
				for i, rec := range readANI(t, out.path, out.format) {
					if rec.Filter(expr) {
						got = append(got, fmt.Sprint(i))
					}
					if tc.keep(out.want[i]) {
						want = append(want, fmt.Sprint(i))
					}
				}
				if strings.Join(got, ",") != strings.Join(want, ",") {
					t.Errorf("%s: %q selected records %v, want %v", out.name, tc.expr, got, want)
				}
			}
		})
	}
}
