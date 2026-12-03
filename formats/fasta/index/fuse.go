// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"fmt"
	"io"
	"math"
	"math/bits"
)

// binaryFuse16 implements a 16-bit Binary Fuse Filter (Graf & Lemire, 2022)
// providing ~0.0015% false positive rate at ~18 bits per unique key and O(1)
// 3-probe lookup.
type binaryFuse16 struct {
	seed               uint64
	segmentLength      uint32
	segmentLengthMask  uint32
	segmentCount       uint32
	segmentCountLength uint32
	fingerprints       []uint16
}

func mix64(k uint64) uint64 {
	k ^= k >> 30
	k *= 0xbf58476d1ce4e5b9
	k ^= k >> 27
	k *= 0x94d049bb133111eb
	k ^= k >> 31
	return k
}

func fuseSegmentLength(size uint32) uint32 {
	if size == 0 {
		return 1
	}
	exp := int(math.Floor(math.Log(float64(size))/math.Log(3.33) + 2.25))
	exp = max(2, min(exp, 18))
	return uint32(1) << exp
}

func fuseSizeFactor(size uint32) float64 {
	if size <= 2 {
		return 4.0
	}
	return max(1.125, 0.875+0.25*max(1.0, math.Log(1000000.0)/math.Log(float64(size))))
}

func (bf *binaryFuse16) tryPeel(uniq []uint64, seedBase uint64, t2count []uint8, t2hash []uint64, alone []uint32, stackHash []uint64, stackIdx []uint8) bool {
	for attempt := range uint64(64) {
		bf.seed = mix64(seedBase + attempt)
		clear(t2count)
		clear(t2hash)

		for _, key := range uniq {
			h := mix64(key ^ bf.seed)
			h0, h1, h2 := bf.hashes(h)
			t2count[h0]++
			t2hash[h0] ^= h
			t2count[h1]++
			t2hash[h1] ^= h
			t2count[h2]++
			t2hash[h2] ^= h
		}

		alonePos := collectAlone(t2count, alone)
		reverseOrder := bf.peelStack(t2count, t2hash, alone, alonePos, stackHash, stackIdx)
		if reverseOrder == len(uniq) {
			bf.fillFingerprints(stackHash[:reverseOrder], stackIdx[:reverseOrder])
			return true
		}
	}
	return false
}

func collectAlone(t2count []uint8, alone []uint32) int {
	n := 0
	for i, c := range t2count {
		if c == 1 {
			alone[n] = uint32(i)
			n++
		}
	}
	return n
}

func (bf *binaryFuse16) peelStack(t2count []uint8, t2hash []uint64, alone []uint32, alonePos int, stackHash []uint64, stackIdx []uint8) int {
	reverseOrder := 0
	for alonePos > 0 {
		alonePos--
		idx := alone[alonePos]
		if t2count[idx] == 0 {
			continue
		}
		h := t2hash[idx]
		h0, h1, h2 := bf.hashes(h)
		found := uint8(0)
		switch idx {
		case h1:
			found = 1
		case h2:
			found = 2
		}
		stackHash[reverseOrder] = h
		stackIdx[reverseOrder] = found
		reverseOrder++

		for _, slot := range [3]uint32{h0, h1, h2} {
			t2count[slot]--
			t2hash[slot] ^= h
			if t2count[slot] == 1 {
				alone[alonePos] = slot
				alonePos++
			}
		}
	}
	return reverseOrder
}

func (bf *binaryFuse16) fillFingerprints(stackHash []uint64, stackIdx []uint8) {
	clear(bf.fingerprints)
	for i := len(stackHash) - 1; i >= 0; i-- {
		h := stackHash[i]
		h0, h1, h2 := bf.hashes(h)
		fp := uint16(h ^ (h >> 32))
		switch stackIdx[i] {
		case 0:
			bf.fingerprints[h0] = fp ^ bf.fingerprints[h1] ^ bf.fingerprints[h2]
		case 1:
			bf.fingerprints[h1] = fp ^ bf.fingerprints[h0] ^ bf.fingerprints[h2]
		case 2:
			bf.fingerprints[h2] = fp ^ bf.fingerprints[h0] ^ bf.fingerprints[h1]
		}
	}
}

// buildBinaryFuse16 builds a filter containing keys. It takes ownership of
// keys, which it sorts and deduplicates in place, to avoid copying what may
// be a very large slice.
func buildBinaryFuse16(keys []uint64) (*binaryFuse16, error) {
	if len(keys) == 0 {
		return &binaryFuse16{}, nil
	}
	uniq := sortUnique(keys)
	if uint64(len(uniq)) > maxFuseKeys {
		return nil, fmt.Errorf("fasta/index: %d distinct keys exceeds the binary fuse filter limit of %d", len(uniq), uint64(maxFuseKeys))
	}
	size := uint32(len(uniq))

	segLen := fuseSegmentLength(size)
	segMask := segLen - 1
	factor := fuseSizeFactor(size)
	capTarget := uint32(float64(size)*factor) + segLen - 1
	segCount := max(4, capTarget/segLen)

	bf := &binaryFuse16{
		segmentLength:     segLen,
		segmentLengthMask: segMask,
	}

	stackIdx := make([]uint8, size)
	stackHash := make([]uint64, size)

	for scale := range 8 {
		sc := segCount << scale
		if sc < segCount {
			break
		}
		if sc < 4 {
			sc = 4
		}
		if uint64(sc)*uint64(segLen) > math.MaxUint32 {
			break
		}
		bf.segmentCount = sc
		bf.segmentCountLength = (sc - 2) * segLen
		arrayLen := sc * segLen
		bf.fingerprints = make([]uint16, arrayLen)
		t2count := make([]uint8, arrayLen)
		t2hash := make([]uint64, arrayLen)
		alone := make([]uint32, arrayLen)
		if bf.tryPeel(uniq, 0x9e3779b97f4a7c15+uint64(scale)*64, t2count, t2hash, alone, stackHash, stackIdx) {
			return bf, nil
		}
	}
	return nil, fmt.Errorf("fasta/index: binary fuse filter construction failed for %d keys", len(uniq))
}

// maxFuseKeys is the largest number of distinct keys for which a filter's
// fingerprint array (about 1.125 entries per key) fits the uint32 geometry.
const maxFuseKeys = math.MaxUint32 / 9 * 8

func (bf *binaryFuse16) hashes(h uint64) (h0, h1, h2 uint32) {
	hi, _ := bits.Mul64(h, uint64(bf.segmentCountLength))
	h0 = uint32(hi)
	seg := h0 / bf.segmentLength
	h1 = (seg+1)*bf.segmentLength + ((uint32(h>>16) ^ h0) & bf.segmentLengthMask)
	h2 = (seg+2)*bf.segmentLength + ((uint32(h>>32) ^ h0) & bf.segmentLengthMask)
	return h0, h1, h2
}

func (bf *binaryFuse16) contains(key uint64) bool {
	if bf == nil || len(bf.fingerprints) == 0 {
		return false
	}
	h := mix64(key ^ bf.seed)
	h0, h1, h2 := bf.hashes(h)
	fp := uint16(h ^ (h >> 32))
	return (bf.fingerprints[h0] ^ bf.fingerprints[h1] ^ bf.fingerprints[h2]) == fp
}

func (bf *binaryFuse16) writeTo(w io.Writer) error {
	bw := &binWriter{w: w}
	bw.write(bf.seed)
	bw.write(bf.segmentLength)
	bw.write(bf.segmentCount)
	bw.write(uint64(len(bf.fingerprints)))
	bw.write(bf.fingerprints)
	return bw.err
}

func readBinaryFuse16(r io.Reader) (*binaryFuse16, error) {
	bf := &binaryFuse16{}
	br := &binReader{r: r}
	br.read(&bf.seed)
	br.read(&bf.segmentLength)
	br.read(&bf.segmentCount)
	var n uint64
	br.read(&n)
	if br.err != nil {
		return nil, br.err
	}
	if n > 0 {
		if bf.segmentLength == 0 || bf.segmentLength&(bf.segmentLength-1) != 0 ||
			bf.segmentCount < 4 || n > math.MaxUint32 || n != uint64(bf.segmentCount)*uint64(bf.segmentLength) {
			return nil, fmt.Errorf("fasta/index: invalid binary fuse filter geometry (segLen=%d segCount=%d len=%d)",
				bf.segmentLength, bf.segmentCount, n)
		}
		bf.segmentLengthMask = bf.segmentLength - 1
		bf.segmentCountLength = (bf.segmentCount - 2) * bf.segmentLength
		bf.fingerprints = readLittleEndianSlice[uint16](br, n)
		if br.err != nil {
			return nil, br.err
		}
	}
	return bf, nil
}

// ntHash rolling canonical k-mer hasher (Mohamadi et al., Bioinformatics 2016).
var (
	ntBaseHash [256]uint64
	ntCompHash [256]uint64
	ntValid    [256]bool
)

func init() {
	const (
		hA = 0x3c8bfbb395c60474
		hC = 0x3193c18562a02b4c
		hG = 0x20323ed082572324
		hT = 0x295549f54be24456
	)
	for _, b := range []byte{'A', 'a'} {
		ntBaseHash[b], ntCompHash[b], ntValid[b] = hA, hT, true
	}
	for _, b := range []byte{'C', 'c'} {
		ntBaseHash[b], ntCompHash[b], ntValid[b] = hC, hG, true
	}
	for _, b := range []byte{'G', 'g'} {
		ntBaseHash[b], ntCompHash[b], ntValid[b] = hG, hC, true
	}
	for _, b := range []byte{'T', 't', 'U', 'u'} {
		ntBaseHash[b], ntCompHash[b], ntValid[b] = hT, hA, true
	}
}

// hashKmers calls emit with a strand-canonical 64-bit rolling hash of each
// k-mer of seq that consists solely of A, C, G, T or U, in either case and with
// U treated as T. k-mers containing any other byte, such as N, an IUPAC
// ambiguity code or a gap, are skipped.
func hashKmers(seq []byte, k int, emit func(uint64)) {
	if k <= 0 {
		return
	}
	for i := 0; i <= len(seq)-k; {
		end := i
		for end < len(seq) && ntValid[seq[end]] {
			end++
		}
		if end-i >= k {
			rollNTHash(seq[i:end], k, emit)
		}
		// Resume after the invalid byte, since no k-mer can contain it.
		i = end + 1
	}
}

func rollNTHash(run []byte, k int, emit func(uint64)) {
	// Polynomial rolling hash over Z/2^64Z with P ≡ 5 (mod 8) avoids the
	// period-64 XOR cancellation of cyclic-shift ntHash for k >= 65 (e.g.
	// homopolymers at k=128) while remaining O(1) per k-mer and strand-canonical.
	const (
		rollP    uint64 = 0x9e3779b185ebca85
		rollInvP uint64 = 0x2286eb05579e9e4d // rollP * rollInvP == 1 mod 2^64
	)
	var fh, rh, pPowKMinus1 uint64
	pow := uint64(1)
	for j := range k {
		b := run[j]
		fh = fh*rollP + ntBaseHash[b]
		rh += ntCompHash[b] * pow
		pPowKMinus1 = pow
		pow *= rollP
	}
	emit(min(mix64(fh), mix64(rh)))

	for j := k; j < len(run); j++ {
		outB := run[j-k]
		inB := run[j]
		fh = (fh-ntBaseHash[outB]*pPowKMinus1)*rollP + ntBaseHash[inB]
		rh = (rh-ntCompHash[outB])*rollInvP + ntCompHash[inB]*pPowKMinus1
		emit(min(mix64(fh), mix64(rh)))
	}
}

func hashSeq64[S ~[]byte | ~string](s S) uint64 {
	const offset64 = 14695981039346656037
	const prime64 = 1099511628211
	h := uint64(offset64)
	for i := range len(s) {
		h ^= uint64(s[i])
		h *= prime64
	}
	return mix64(h)
}
