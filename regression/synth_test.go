// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"bytes"
	"fmt"
	"math"
	"math/rand/v2"
	"testing"
)

// synth generates deterministic synthetic sequence data.
type synth struct {
	rng *rand.Rand
}

func newSynth(seed uint64) *synth {
	return &synth{rng: rand.New(rand.NewPCG(seed, seed^0x9e3779b97f4a7c15))} // #nosec G404 -- deterministic test data
}

const dnaBases = "ACGT"

// genome returns a random DNA sequence of length n.
func (s *synth) genome(n int) []byte {
	g := make([]byte, n)
	for i := range g {
		g[i] = dnaBases[s.rng.IntN(4)]
	}
	return g
}

// substitute returns a copy of g in which each base is replaced by a
// different one with probability rate.
func (s *synth) substitute(g []byte, rate float64) []byte {
	out := bytes.Clone(g)
	for i := range out {
		if s.rng.Float64() < rate {
			out[i] = dnaBases[(indexBase(out[i])+1+s.rng.IntN(3))%4]
		}
	}
	return out
}

func indexBase(b byte) int {
	switch b {
	case 'C':
		return 1
	case 'G':
		return 2
	case 'T':
		return 3
	}
	return 0
}

// errors returns a copy of g with substitutions, insertions and deletions,
// each at the given rate, as in a long sequencing read.
func (s *synth) errors(g []byte, rate float64) []byte {
	out := make([]byte, 0, len(g)+len(g)/10)
	for _, b := range g {
		switch r := s.rng.Float64(); {
		case r < rate:
			out = append(out, dnaBases[(indexBase(b)+1+s.rng.IntN(3))%4])
		case r < 2*rate:
			out = append(out, b, dnaBases[s.rng.IntN(4)])
		case r < 3*rate:
			// deleted
		default:
			out = append(out, b)
		}
	}
	return out
}

func toLower(b byte) byte {
	if b >= 'A' && b <= 'Z' {
		return b + 'a' - 'A'
	}
	return b
}

func reverseComplement(seq []byte) []byte {
	comp := map[byte]byte{'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
	out := make([]byte, len(seq))
	for i, b := range seq {
		out[len(seq)-1-i] = comp[b]
	}
	return out
}

type record struct {
	id, desc string
	seq      []byte
}

// fastaBytes formats recs as FASTA with lines of width bases; it is written
// independently of the package under test.
func fastaBytes(width int, recs ...record) []byte {
	var buf bytes.Buffer
	for _, r := range recs {
		buf.WriteByte('>')
		buf.WriteString(r.id)
		if r.desc != "" {
			buf.WriteByte(' ')
			buf.WriteString(r.desc)
		}
		buf.WriteByte('\n')
		for i := 0; i < len(r.seq); i += width {
			buf.Write(r.seq[i:min(i+width, len(r.seq))])
			buf.WriteByte('\n')
		}
	}
	return buf.Bytes()
}

// assembly returns n contigs with log-normally distributed lengths around
// median, containing soft-masked (lowercase) repeats, runs of N from
// scaffolding gaps and occasional IUPAC ambiguity codes, as found in real
// draft assemblies.
func (s *synth) assembly(n, median int) []record {
	recs := make([]record, n)
	for i := range recs {
		length := max(50, int(float64(median)*math.Exp(s.rng.NormFloat64())))
		seq := s.genome(length)
		for range length / 2000 {
			// A soft-masked region.
			start := s.rng.IntN(length)
			for j := start; j < min(length, start+50+s.rng.IntN(300)); j++ {
				seq[j] = toLower(seq[j])
			}
		}
		if s.rng.IntN(3) == 0 {
			// A scaffolding gap.
			start := s.rng.IntN(length)
			for j := start; j < min(length, start+1+s.rng.IntN(100)); j++ {
				seq[j] = 'N'
			}
		}
		for range s.rng.IntN(3) {
			seq[s.rng.IntN(length)] = "RYKMSWn"[s.rng.IntN(7)]
		}
		recs[i] = record{id: fmt.Sprintf("contig_%04d", i+1), desc: fmt.Sprintf("len=%d", length), seq: seq}
	}
	return recs
}

// reads samples n reads with lengths in [minLen, maxLen) from g, with
// sequencing errors at rate, half of them reverse complemented.
func (s *synth) reads(g []byte, n, minLen, maxLen int, rate float64) []record {
	recs := make([]record, n)
	for i := range recs {
		length := minLen + s.rng.IntN(maxLen-minLen)
		start := s.rng.IntN(len(g) - length)
		seq := s.errors(g[start:start+length], rate)
		strand := "+"
		if s.rng.IntN(2) == 0 {
			seq, strand = reverseComplement(seq), "-"
		}
		recs[i] = record{id: fmt.Sprintf("read_%04d", i+1), desc: fmt.Sprintf("pos=%d strand=%s", start, strand), seq: seq}
	}
	return recs
}

func TestSynthIsDeterministic(t *testing.T) {
	a, b := newSynth(1), newSynth(1)
	if !bytes.Equal(fastaBytes(60, a.assembly(5, 1000)...), fastaBytes(60, b.assembly(5, 1000)...)) {
		t.Fatal("synthetic data is not deterministic")
	}
	if got := string(reverseComplement([]byte("AACGTN"))); got != "NACGTT" {
		t.Fatalf("reverseComplement: %q", got)
	}
}
