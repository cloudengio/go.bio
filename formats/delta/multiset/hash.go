// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package multiset

import (
	"bytes"
	"encoding/binary"
	"errors"

	"github.com/zeebo/blake3"
)

var errInvalidRecord = errors.New("invalid delta record framing")

func hashBytes256(b []byte) [4]uint64 {
	sum := blake3.Sum256(b)
	return [4]uint64{
		binary.LittleEndian.Uint64(sum[0:8]),
		binary.LittleEndian.Uint64(sum[8:16]),
		binary.LittleEndian.Uint64(sum[16:24]),
		binary.LittleEndian.Uint64(sum[24:32]),
	}
}

// hashRecordCanonical hashes a >ref qry record in a way that is invariant to
// the ordering of alignment blocks inside the record:
//
//	h_hdr = BLAKE3_256(header_line)
//	S_a   = sum_j BLAKE3_256(alignment_block_j) mod 2^64 per lane
//	h     = BLAKE3_256(h_hdr || uint64(m) || S_a)
//
// A line consisting of "0" (or "0\r" when CRLF line endings have not been
// normalized) terminates an alignment block.
func hashRecordCanonical(rec []byte) [4]uint64 {
	nl := bytes.IndexByte(rec, '\n')
	if nl < 0 {
		return hashBytes256(rec)
	}
	hdrLine := rec[:nl+1]
	hHdr := blake3.Sum256(hdrLine)

	var sumAlign [4]uint64
	var m uint64
	body := rec[nl+1:]
	pos := 0
	for pos < len(body) {
		blockStart := pos
		foundZero := false
		for pos < len(body) {
			lineEnd := bytes.IndexByte(body[pos:], '\n')
			var line []byte
			if lineEnd < 0 {
				line = body[pos:]
				pos = len(body)
			} else {
				line = body[pos : pos+lineEnd]
				pos += lineEnd + 1
			}
			if isBlockTerminator(line) {
				foundZero = true
				break
			}
		}
		if !foundZero && blockStart == pos {
			break
		}
		hb := hashBytes256(body[blockStart:pos])
		sumAlign[0] += hb[0]
		sumAlign[1] += hb[1]
		sumAlign[2] += hb[2]
		sumAlign[3] += hb[3]
		m++
	}

	var buf [72]byte
	copy(buf[0:32], hHdr[:])
	binary.LittleEndian.PutUint64(buf[32:40], m)
	for i := range 4 {
		binary.LittleEndian.PutUint64(buf[40+i*8:], sumAlign[i])
	}
	return hashBytes256(buf[:])
}

func isBlockTerminator(line []byte) bool {
	switch len(line) {
	case 1:
		return line[0] == '0'
	case 2:
		return line[0] == '0' && line[1] == '\r'
	}
	return false
}

// extractRefQueryAndBucket parses <ref_id> and <qry_id> from the first line of
// rec (><ref_id> <qry_id> ...) without allocating, and returns the bucket index
// in [0, numBuckets).
func extractRefQueryAndBucket(rec []byte, numBuckets int) (refID, qryID []byte, bucket int, err error) {
	if len(rec) == 0 || rec[0] != '>' {
		return nil, nil, 0, errInvalidRecord
	}
	firstLine := rec[1:]
	if nl := bytes.IndexByte(firstLine, '\n'); nl >= 0 {
		firstLine = firstLine[:nl]
	}
	refID, rest, ok := cutSpaceField(firstLine)
	if !ok || len(refID) == 0 {
		return nil, nil, 0, errInvalidRecord
	}
	qryID, _, _ = cutSpaceField(rest)
	if len(qryID) == 0 {
		return nil, nil, 0, errInvalidRecord
	}
	h := fnv64aPair(refID, qryID)
	return refID, qryID, int(h & uint64(numBuckets-1)), nil // #nosec G115 -- numBuckets is validated power of 2
}

func cutSpaceField(b []byte) (field, rest []byte, ok bool) {
	i := 0
	for i < len(b) && (b[i] == ' ' || b[i] == '\t') {
		i++
	}
	if i >= len(b) {
		return nil, nil, false
	}
	start := i
	for i < len(b) && b[i] != ' ' && b[i] != '\t' {
		i++
	}
	if i >= len(b) {
		return b[start:i], nil, false
	}
	return b[start:i], b[i+1:], true
}

const (
	fnvOffset64 = 14695981039346656037
	fnvPrime64  = 1099511628211
)

func fnv64aAppend(h uint64, b []byte) uint64 {
	for _, c := range b {
		h ^= uint64(c)
		h *= fnvPrime64
	}
	return h
}

func fnv64aPair(refID, qryID []byte) uint64 {
	h := fnv64aAppend(fnvOffset64, refID)
	h *= fnvPrime64 // separator: h ^= 0; h *= prime
	return fnv64aAppend(h, qryID)
}

// queryHash is the hash used to select the deterministic subset of query
// contigs tracked when the per-query summary is capped (see [WithMaxContigs]).
// It is seeded differently from the bucket hash so that the sampled subset is
// independent of bucket assignment.
func queryHash(qryID []byte) uint64 {
	return fnv64aAppend(fnvOffset64^0x9e3779b97f4a7c15, qryID)
}

// keepQuery reports whether a query with hash h is retained at the given
// sampling level: level 0 keeps every query and each increment halves the
// retained hash space.
func keepQuery(h uint64, level int) bool {
	return level == 0 || h>>(64-level) == 0
}

// normalizeCRLFBytes strips '\r' immediately preceding '\n' in rec, reusing dst.
func normalizeCRLFBytes(rec, dst []byte) []byte {
	if bytes.IndexByte(rec, '\r') < 0 {
		return rec
	}
	dst = dst[:0]
	for i := 0; i < len(rec); i++ {
		if rec[i] == '\r' && i+1 < len(rec) && rec[i+1] == '\n' {
			continue
		}
		dst = append(dst, rec[i])
	}
	return dst
}
