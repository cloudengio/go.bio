// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"encoding/binary"
	"fmt"
	"io"
	"math"
	"math/bits"
)

const DefaultSASampleRate = 32

type fmIndex struct {
	n           uint64
	sigma       uint8
	bitsPerSym  uint8
	byteToSym   [256]int16
	symToByte   []byte
	cTable      []uint64
	planes      []uint64
	ck32        []uint32
	ck64        []uint64
	saRate      uint64
	sampledBits []uint64
	sampledRank []uint64
	saSamples32 []uint32
	saSamples64 []uint64
}

func buildFMIndex(text []byte, saRate int) (*fmIndex, error) {
	if len(text) == 0 {
		return nil, fmt.Errorf("fasta/index: empty FM-index text")
	}
	if saRate < 0 || (saRate > 0 && saRate&(saRate-1) != 0) {
		return nil, fmt.Errorf("fasta/index: SA sample rate %d must be 0 or a power of 2", saRate)
	}

	fm := &fmIndex{
		n:      uint64(len(text)),
		saRate: uint64(saRate),
	}
	counts := fm.initAlphabet(text)
	fm.initCTable(counts)

	numBlocks := int(numBlocks(uint64(len(text))))
	fm.planes = make([]uint64, numBlocks*int(fm.bitsPerSym))
	if fm.n <= math.MaxUint32 {
		fm.ck32 = make([]uint32, (numBlocks+1)*int(fm.sigma))
	} else {
		fm.ck64 = make([]uint64, (numBlocks+1)*int(fm.sigma))
	}

	if fm.n <= math.MaxInt32 {
		sa := make([]int32, len(text))
		sais(text, sa, 256)
		populateFromSA(fm, text, sa)
	} else {
		sa := make([]int64, len(text))
		sais(text, sa, 256)
		populateFromSA(fm, text, sa)
	}
	return fm, nil
}

func (fm *fmIndex) initAlphabet(text []byte) [256]uint64 {
	var counts [256]uint64
	for _, b := range text {
		counts[b]++
	}
	for i := range fm.byteToSym {
		fm.byteToSym[i] = -1
	}
	for b := range 256 {
		if counts[b] > 0 {
			fm.byteToSym[b] = int16(len(fm.symToByte))
			fm.symToByte = append(fm.symToByte, byte(b))
		}
	}
	fm.sigma = uint8(len(fm.symToByte))
	bitsNeeded := uint8(1)
	for (1 << bitsNeeded) < len(fm.symToByte) {
		bitsNeeded++
	}
	fm.bitsPerSym = bitsNeeded
	return counts
}

func (fm *fmIndex) initCTable(counts [256]uint64) {
	fm.cTable = make([]uint64, fm.sigma)
	var sum uint64
	for s, b := range fm.symToByte {
		fm.cTable[s] = sum
		sum += counts[b]
	}
}

func (fm *fmIndex) setCheckpoint(idx int, v uint64) {
	if fm.ck32 != nil {
		fm.ck32[idx] = uint32(v)
		return
	}
	fm.ck64[idx] = v
}

func (fm *fmIndex) checkpoint(idx int) uint64 {
	if fm.ck32 != nil {
		return uint64(fm.ck32[idx])
	}
	return fm.ck64[idx]
}

func populateFromSA[I saIndex](fm *fmIndex, text []byte, sa []I) {
	n := len(text)
	sigma := int(fm.sigma)
	running := make([]uint64, sigma)
	var sampledCount uint64
	if fm.saRate > 0 {
		numBlocks := (n + 63) / 64
		fm.sampledBits = make([]uint64, numBlocks)
		fm.sampledRank = make([]uint64, numBlocks)
		capSamples := n/int(fm.saRate) + 1
		if fm.n/fm.saRate <= math.MaxUint32 {
			fm.saSamples32 = make([]uint32, 0, capSamples)
		} else {
			fm.saSamples64 = make([]uint64, 0, capSamples)
		}
	}

	for i, pos := range sa {
		block := i >> 6
		bit := uint(i & 63)
		if bit == 0 {
			off := block * sigma
			for s := range sigma {
				fm.setCheckpoint(off+s, running[s])
			}
			if fm.saRate > 0 {
				fm.sampledRank[block] = sampledCount
			}
		}

		bwtPos := int(pos) - 1
		if pos == 0 {
			bwtPos = n - 1
		}
		sym := int(fm.byteToSym[text[bwtPos]])
		running[sym]++
		planeBase := block * int(fm.bitsPerSym)
		for b := range int(fm.bitsPerSym) {
			if (sym>>b)&1 != 0 {
				fm.planes[planeBase+b] |= uint64(1) << bit
			}
		}
		fm.recordSASample(uint64(pos), block, bit, &sampledCount)
	}
	numBlocks := (n + 63) / 64
	off := numBlocks * sigma
	for s := range sigma {
		fm.setCheckpoint(off+s, running[s])
	}
}

func (fm *fmIndex) recordSASample(pos uint64, block int, bit uint, sampledCount *uint64) {
	if fm.saRate == 0 || pos&(fm.saRate-1) != 0 {
		return
	}
	fm.sampledBits[block] |= uint64(1) << bit
	*sampledCount++
	q := pos / fm.saRate
	if fm.saSamples32 != nil {
		fm.saSamples32 = append(fm.saSamples32, uint32(q))
		return
	}
	fm.saSamples64 = append(fm.saSamples64, q)
}

func (fm *fmIndex) occ(sym int, pos uint64) uint64 {
	block := int(pos >> 6)
	rem := pos & 63
	base := fm.checkpoint(block*int(fm.sigma) + sym)
	if rem == 0 {
		return base
	}
	return base + fm.blockCount(block, sym, (uint64(1)<<rem)-1)
}

func (fm *fmIndex) symAt(pos uint64) int {
	block := int(pos >> 6)
	bit := pos & 63
	planeBase := block * int(fm.bitsPerSym)
	var sym int
	for b := range int(fm.bitsPerSym) {
		if (fm.planes[planeBase+b]>>bit)&1 != 0 {
			sym |= 1 << b
		}
	}
	return sym
}

func (fm *fmIndex) searchRange(pattern []byte) (l, r uint64) {
	if len(pattern) == 0 || fm == nil {
		return 0, 0
	}
	l, r = 0, fm.n
	for i := len(pattern) - 1; i >= 0; i-- {
		sym := int(fm.byteToSym[pattern[i]])
		if sym < 0 {
			return 0, 0
		}
		c := fm.cTable[sym]
		l = c + fm.occ(sym, l)
		r = c + fm.occ(sym, r)
		if l >= r {
			return 0, 0
		}
	}
	return l, r
}

func (fm *fmIndex) contains(pattern []byte) bool {
	l, r := fm.searchRange(pattern)
	return l < r
}

func (fm *fmIndex) count(pattern []byte) int64 {
	l, r := fm.searchRange(pattern)
	if l >= r {
		return 0
	}
	return int64(r - l)
}

func (fm *fmIndex) locatePos(idx uint64) uint64 {
	var steps uint64
	cur := idx
	for steps < fm.saRate {
		word := cur >> 6
		bit := cur & 63
		if (fm.sampledBits[word]>>bit)&1 != 0 {
			mask := (uint64(1) << bit) - 1
			sampleIdx := fm.sampledRank[word] + uint64(bits.OnesCount64(fm.sampledBits[word]&mask))
			var q uint64
			if fm.saSamples32 != nil {
				q = uint64(fm.saSamples32[sampleIdx])
			} else {
				q = fm.saSamples64[sampleIdx]
			}
			return (q*fm.saRate + steps) % fm.n
		}
		sym := fm.symAt(cur)
		if sym >= len(fm.cTable) {
			return 0
		}
		cur = fm.cTable[sym] + fm.occ(sym, cur)
		steps++
	}
	return 0
}

func (fm *fmIndex) locate(pattern []byte, limit int) []uint64 {
	if fm == nil || fm.saRate == 0 {
		return nil
	}
	l, r := fm.searchRange(pattern)
	if l >= r {
		return nil
	}
	total := int(r - l)
	if limit > 0 && total > limit {
		total = limit
	}
	// Grow the result as hits are located rather than allocating for all of
	// them up front, since a short query may have a very large number.
	out := make([]uint64, 0, min(total, 4096))
	for i := range total {
		out = append(out, fm.locatePos(l+uint64(i)))
	}
	return out
}

func (fm *fmIndex) writeTo(w io.Writer) error {
	bw := &binWriter{w: w}
	bw.write(fm.n)
	bw.write(fm.sigma)
	bw.write(fm.bitsPerSym)
	bw.writeBytes(fm.symToByte)
	bw.write(fm.cTable)
	bw.writeUint64Slice(fm.planes)
	if fm.ck32 != nil {
		bw.writeUint32Slice(fm.ck32)
	} else {
		bw.writeUint64Slice(fm.ck64)
	}
	bw.write(fm.saRate)
	if fm.saRate == 0 {
		return bw.err
	}
	bw.writeUint64Slice(fm.sampledBits)
	bw.writeUint64Slice(fm.sampledRank)
	var is32 uint8
	if fm.saSamples32 != nil {
		is32 = 1
	}
	bw.write(is32)
	if is32 == 1 {
		bw.writeUint32Slice(fm.saSamples32)
	} else {
		bw.writeUint64Slice(fm.saSamples64)
	}
	return bw.err
}

func readFMIndex(r io.Reader) (*fmIndex, error) {
	fm := &fmIndex{}
	for i := range fm.byteToSym {
		fm.byteToSym[i] = -1
	}
	br := &binReader{r: r}
	br.read(&fm.n)
	br.read(&fm.sigma)
	br.read(&fm.bitsPerSym)
	if br.err != nil {
		return nil, br.err
	}
	if err := fm.validateHeader(); err != nil {
		return nil, err
	}
	fm.symToByte = make([]byte, fm.sigma)
	br.readFull(fm.symToByte)
	for s, b := range fm.symToByte {
		fm.byteToSym[b] = int16(s)
	}
	fm.cTable = make([]uint64, fm.sigma)
	br.read(fm.cTable)
	fm.planes = br.readUint64Slice()
	if fm.n <= math.MaxUint32 {
		fm.ck32 = br.readUint32Slice()
	} else {
		fm.ck64 = br.readUint64Slice()
	}
	br.read(&fm.saRate)
	if br.err != nil {
		return nil, br.err
	}
	if fm.saRate > 0 {
		fm.sampledBits = br.readUint64Slice()
		fm.sampledRank = br.readUint64Slice()
		var is32 uint8
		br.read(&is32)
		if is32 == 1 {
			fm.saSamples32 = br.readUint32Slice()
		} else {
			fm.saSamples64 = br.readUint64Slice()
		}
		if br.err != nil {
			return nil, br.err
		}
	}
	if err := fm.validate(); err != nil {
		return nil, err
	}
	return fm, nil
}

func (fm *fmIndex) validateHeader() error {
	if fm.n == 0 || fm.sigma == 0 || fm.bitsPerSym == 0 || fm.bitsPerSym > 8 || (1<<fm.bitsPerSym) < int(fm.sigma) {
		return fmt.Errorf("fasta/index: invalid FM-index header (n=%d sigma=%d bits=%d)", fm.n, fm.sigma, fm.bitsPerSym)
	}
	return nil
}

// numBlocks returns the number of 64-entry BWT blocks for a text of length
// n, without the overflow of (n+63)/64 for n near math.MaxUint64.
func numBlocks(n uint64) uint64 {
	return n>>6 + (n&63+63)>>6
}

func (fm *fmIndex) validate() error {
	numBlocks := numBlocks(fm.n)
	if uint64(len(fm.planes)) != numBlocks*uint64(fm.bitsPerSym) {
		return fmt.Errorf("fasta/index: FM-index plane size mismatch")
	}
	wantCK := (numBlocks + 1) * uint64(fm.sigma)
	var gotCK uint64
	if fm.n <= math.MaxUint32 {
		gotCK = uint64(len(fm.ck32))
	} else {
		gotCK = uint64(len(fm.ck64))
	}
	if gotCK != wantCK {
		return fmt.Errorf("fasta/index: FM-index checkpoint size mismatch")
	}
	if err := fm.validateTables(numBlocks); err != nil {
		return err
	}
	if fm.saRate == 0 {
		return nil
	}
	return fm.validateSamples(numBlocks)
}

// validateTables checks that the alphabet, C table, rank checkpoints and BWT
// planes are mutually consistent. Together these ensure that every rank
// computed by searchRange and locatePos lies within [0, n], so that a
// damaged index cannot cause an out-of-range access when queried.
func (fm *fmIndex) validateTables(numBlocks uint64) error {
	for i := 1; i < len(fm.symToByte); i++ {
		if fm.symToByte[i] <= fm.symToByte[i-1] {
			return fmt.Errorf("fasta/index: invalid FM-index alphabet")
		}
	}
	sigma := uint64(fm.sigma)
	var sum uint64
	for s := range sigma {
		if fm.checkpoint(int(s)) != 0 {
			return fmt.Errorf("fasta/index: non-zero initial FM-index checkpoint")
		}
		if fm.cTable[s] != sum {
			return fmt.Errorf("fasta/index: invalid FM-index C table")
		}
		sum += fm.checkpoint(int(numBlocks*sigma + s))
	}
	if sum != fm.n {
		return fmt.Errorf("fasta/index: FM-index symbol counts do not sum to its length")
	}
	for b := range numBlocks {
		valid := ^uint64(0)
		if rem := fm.n - b*64; rem < 64 {
			valid = uint64(1)<<rem - 1
		}
		for s := range sigma {
			got := fm.blockCount(int(b), int(s), valid)
			if fm.checkpoint(int((b+1)*sigma+s))-fm.checkpoint(int(b*sigma+s)) != got {
				return fmt.Errorf("fasta/index: FM-index checkpoints do not match its BWT")
			}
		}
	}
	return nil
}

// blockCount returns the number of occurrences of sym among the entries of
// BWT block selected by mask.
func (fm *fmIndex) blockCount(block, sym int, mask uint64) uint64 {
	planeBase := block * int(fm.bitsPerSym)
	for b := range int(fm.bitsPerSym) {
		p := fm.planes[planeBase+b]
		if (sym>>b)&1 != 0 {
			mask &= p
		} else {
			mask &= ^p
		}
	}
	return uint64(bits.OnesCount64(mask))
}

func (fm *fmIndex) validateSamples(numBlocks uint64) error {
	if fm.saRate&(fm.saRate-1) != 0 {
		return fmt.Errorf("fasta/index: invalid FM-index SA sample rate %d", fm.saRate)
	}
	if uint64(len(fm.sampledBits)) != numBlocks || uint64(len(fm.sampledRank)) != numBlocks {
		return fmt.Errorf("fasta/index: FM-index sample metadata size mismatch")
	}
	var totalSamples uint64
	for i, w := range fm.sampledBits {
		if fm.sampledRank[i] != totalSamples {
			return fmt.Errorf("fasta/index: FM-index sample rank mismatch")
		}
		totalSamples += uint64(bits.OnesCount64(w))
	}
	gotSamples := uint64(len(fm.saSamples32) + len(fm.saSamples64))
	if totalSamples == 0 || gotSamples != totalSamples {
		return fmt.Errorf("fasta/index: FM-index sample table mismatch")
	}
	return nil
}

type binWriter struct {
	w   io.Writer
	err error
}

func (bw *binWriter) write(v any) {
	if bw.err == nil {
		bw.err = binary.Write(bw.w, binary.LittleEndian, v)
	}
}

func (bw *binWriter) writeBytes(b []byte) {
	if bw.err == nil {
		_, bw.err = bw.w.Write(b)
	}
}

func (bw *binWriter) writeStr(s string) {
	bw.write(uint32(len(s)))
	if bw.err == nil {
		_, bw.err = io.WriteString(bw.w, s)
	}
}

func (bw *binWriter) writeUint64Slice(s []uint64) {
	bw.write(uint64(len(s)))
	bw.write(s)
}

func (bw *binWriter) writeUint32Slice(s []uint32) {
	bw.write(uint64(len(s)))
	bw.write(s)
}

type binReader struct {
	r   io.Reader
	err error
}

func (br *binReader) read(v any) {
	if br.err == nil {
		br.err = binary.Read(br.r, binary.LittleEndian, v)
	}
}

func (br *binReader) readFull(b []byte) {
	if br.err == nil {
		_, br.err = io.ReadFull(br.r, b)
	}
}

func (br *binReader) readStr() string {
	var n uint32
	br.read(&n)
	if br.err != nil || n == 0 {
		return ""
	}
	return string(readLittleEndianSlice[byte](br, uint64(n)))
}

func (br *binReader) readUint64Slice() []uint64 {
	var n uint64
	br.read(&n)
	return readLittleEndianSlice[uint64](br, n)
}

func (br *binReader) readUint32Slice() []uint32 {
	var n uint64
	br.read(&n)
	return readLittleEndianSlice[uint32](br, n)
}

const maxDirectReadElems = 1 << 20

func readLittleEndianSlice[E any](br *binReader, n uint64) []E {
	if br.err != nil || n == 0 {
		return nil
	}
	if n <= maxDirectReadElems {
		s := make([]E, n)
		br.read(s)
		return s
	}
	out := make([]E, 0, maxDirectReadElems)
	chunk := make([]E, maxDirectReadElems)
	for rem := n; rem > 0; {
		take := min(rem, uint64(len(chunk)))
		cur := chunk[:take]
		br.read(cur)
		if br.err != nil {
			return nil
		}
		out = append(out, cur...)
		rem -= take
	}
	return out
}
