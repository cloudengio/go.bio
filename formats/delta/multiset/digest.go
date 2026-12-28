// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package multiset

import (
	"encoding/base64"
	"encoding/binary"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"

	"cloudeng.io/bio/formats/delta"
)

const (
	// DigestVersion is the schema version written to .digest.json files.
	DigestVersion = 1
	// HashAlgorithm identifies the 256-bit additive multiset hash.
	HashAlgorithm = "blake3-256-lthash4x64"
	bucketAccSize = 48
	// maxPerQueryLevel bounds the per-query sampling level.
	maxPerQueryLevel = 63
)

// BucketAcc accumulates count, byte size, and 4x64-bit wrapping sums for a
// sub-bucket of .delta records.
type BucketAcc struct {
	Count uint64
	Bytes uint64
	Sum   [4]uint64
}

func (b *BucketAcc) add(recBytes uint64, h [4]uint64) {
	b.Count++
	b.Bytes += recBytes
	b.Sum[0] += h[0]
	b.Sum[1] += h[1]
	b.Sum[2] += h[2]
	b.Sum[3] += h[3]
}

func (b *BucketAcc) merge(o BucketAcc) {
	b.Count += o.Count
	b.Bytes += o.Bytes
	b.Sum[0] += o.Sum[0]
	b.Sum[1] += o.Sum[1]
	b.Sum[2] += o.Sum[2]
	b.Sum[3] += o.Sum[3]
}

// ContigSummary tracks per-query-contig multiplicity and 64-bit additive hash
// in Pass 1.
type ContigSummary struct {
	Count uint64 `json:"count"`
	Bytes uint64 `json:"bytes"`
	Sum64 uint64 `json:"sum64"`
}

func (c *ContigSummary) add(recBytes, h0 uint64) {
	c.Count++
	c.Bytes += recBytes
	c.Sum64 += h0
}

func (c *ContigSummary) merge(o ContigSummary) {
	c.Count += o.Count
	c.Bytes += o.Bytes
	c.Sum64 += o.Sum64
}

// InputInfo records an input .delta file path and byte size in a [Digest].
type InputInfo struct {
	Path string `json:"path"`
	Size int64  `json:"size"`
}

// Digest holds the serialized multiset hash and bucket accumulators for a
// .delta dataset.
type Digest struct {
	Version             int                      `json:"version"`
	Program             delta.Program            `json:"program"`
	Hash                string                   `json:"hash"`
	CanonicalAlignments bool                     `json:"canonical_alignments"`
	NormalizeCRLF       bool                     `json:"normalize_crlf,omitempty"`
	Inputs              []InputInfo              `json:"inputs"`
	TotalRecords        uint64                   `json:"total_records"`
	TotalBytes          uint64                   `json:"total_bytes"`
	SumHex              string                   `json:"sum_hex"`
	XorHex              string                   `json:"xor_hex"`
	NumBuckets          int                      `json:"num_buckets"`
	BucketsB64          string                   `json:"buckets_b64"`
	PerQuery            map[string]ContigSummary `json:"per_query,omitempty"`
	// PerQueryLevel is the sampling level of PerQuery when it was capped by
	// [WithMaxContigs]: only queries whose hash falls in the lowest
	// 1/2^PerQueryLevel of the hash space are present, each with complete
	// counts. Zero means every query is present.
	PerQueryLevel int `json:"per_query_level,omitempty"`

	sum     [4]uint64
	xor     [4]uint64
	buckets []BucketAcc
}

// Buckets returns a copy of the decoded bucket accumulators.
func (d *Digest) Buckets() []BucketAcc {
	out := make([]BucketAcc, len(d.buckets))
	copy(out, d.buckets)
	return out
}

// Equal reports whether d and o represent the exact same multiset of .delta
// records (matching program, total records/bytes, global sum/xor, and every
// sub-bucket).
func (d *Digest) Equal(o *Digest) bool {
	if d == nil || o == nil {
		return d == o
	}
	if d.Program != o.Program ||
		d.CanonicalAlignments != o.CanonicalAlignments ||
		d.NormalizeCRLF != o.NormalizeCRLF ||
		d.TotalRecords != o.TotalRecords ||
		d.TotalBytes != o.TotalBytes ||
		d.SumHex != o.SumHex ||
		d.XorHex != o.XorHex ||
		d.NumBuckets != o.NumBuckets ||
		len(d.buckets) != len(o.buckets) {
		return false
	}
	for i := range d.buckets {
		if d.buckets[i] != o.buckets[i] {
			return false
		}
	}
	return true
}

// DigestSummary is the compact description of one side of a comparison
// reported by [CompareResult].
type DigestSummary struct {
	Program             delta.Program `json:"program"`
	CanonicalAlignments bool          `json:"canonical_alignments"`
	NormalizeCRLF       bool          `json:"normalize_crlf,omitempty"`
	Inputs              []InputInfo   `json:"inputs"`
	TotalRecords        uint64        `json:"total_records"`
	TotalBytes          uint64        `json:"total_bytes"`
	SumHex              string        `json:"sum_hex"`
	NumBuckets          int           `json:"num_buckets"`
	PerQueryContigs     int           `json:"per_query_contigs,omitempty"`
	PerQueryLevel       int           `json:"per_query_level,omitempty"`
}

// Summary returns the compact description of d.
func (d *Digest) Summary() DigestSummary {
	return DigestSummary{
		Program:             d.Program,
		CanonicalAlignments: d.CanonicalAlignments,
		NormalizeCRLF:       d.NormalizeCRLF,
		Inputs:              d.Inputs,
		TotalRecords:        d.TotalRecords,
		TotalBytes:          d.TotalBytes,
		SumHex:              d.SumHex,
		NumBuckets:          d.NumBuckets,
		PerQueryContigs:     len(d.PerQuery),
		PerQueryLevel:       d.PerQueryLevel,
	}
}

func (d *Digest) finalizeEncoding() {
	d.SumHex = format4x64Hex(d.sum)
	d.XorHex = format4x64Hex(d.xor)
	d.BucketsB64 = encodeBucketsB64(d.buckets)
}

func format4x64Hex(v [4]uint64) string {
	var b [32]byte
	for i := range 4 {
		binary.LittleEndian.PutUint64(b[i*8:], v[i])
	}
	return hex.EncodeToString(b[:])
}

func parse4x64Hex(s string) ([4]uint64, error) {
	var out [4]uint64
	raw, err := hex.DecodeString(s)
	if err != nil {
		return out, err
	}
	if len(raw) != 32 {
		return out, fmt.Errorf("expected 32 hex bytes, got %d", len(raw))
	}
	for i := range 4 {
		out[i] = binary.LittleEndian.Uint64(raw[i*8:])
	}
	return out, nil
}

func encodeBucketsB64(buckets []BucketAcc) string {
	raw := make([]byte, len(buckets)*bucketAccSize)
	for i, b := range buckets {
		off := i * bucketAccSize
		binary.LittleEndian.PutUint64(raw[off:], b.Count)
		binary.LittleEndian.PutUint64(raw[off+8:], b.Bytes)
		binary.LittleEndian.PutUint64(raw[off+16:], b.Sum[0])
		binary.LittleEndian.PutUint64(raw[off+24:], b.Sum[1])
		binary.LittleEndian.PutUint64(raw[off+32:], b.Sum[2])
		binary.LittleEndian.PutUint64(raw[off+40:], b.Sum[3])
	}
	return base64.StdEncoding.EncodeToString(raw)
}

func decodeBucketsB64(b64 string, numBuckets int) ([]BucketAcc, error) {
	raw, err := base64.StdEncoding.DecodeString(b64)
	if err != nil {
		return nil, err
	}
	if len(raw) != numBuckets*bucketAccSize {
		return nil, fmt.Errorf("buckets_b64 length %d != %d*%d", len(raw), numBuckets, bucketAccSize)
	}
	out := make([]BucketAcc, numBuckets)
	for i := range out {
		off := i * bucketAccSize
		out[i] = BucketAcc{
			Count: binary.LittleEndian.Uint64(raw[off:]),
			Bytes: binary.LittleEndian.Uint64(raw[off+8:]),
			Sum: [4]uint64{
				binary.LittleEndian.Uint64(raw[off+16:]),
				binary.LittleEndian.Uint64(raw[off+24:]),
				binary.LittleEndian.Uint64(raw[off+32:]),
				binary.LittleEndian.Uint64(raw[off+40:]),
			},
		}
	}
	return out, nil
}

// WriteDigest writes d as formatted JSON to w.
func WriteDigest(w io.Writer, d *Digest) error {
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	return enc.Encode(d)
}

// ReadDigest decodes and validates a [Digest] from r.
func ReadDigest(r io.Reader) (*Digest, error) {
	var d Digest
	if err := json.NewDecoder(r).Decode(&d); err != nil {
		return nil, err
	}
	if d.Version != DigestVersion {
		return nil, fmt.Errorf("unsupported digest version %d (want %d)", d.Version, DigestVersion)
	}
	if d.Hash != HashAlgorithm {
		return nil, fmt.Errorf("unsupported digest hash %q", d.Hash)
	}
	if d.NumBuckets <= 0 || d.NumBuckets&(d.NumBuckets-1) != 0 {
		return nil, fmt.Errorf("invalid num_buckets %d (must be power of 2)", d.NumBuckets)
	}
	if d.PerQueryLevel < 0 || d.PerQueryLevel > maxPerQueryLevel {
		return nil, fmt.Errorf("invalid per_query_level %d (must be 0..%d)", d.PerQueryLevel, maxPerQueryLevel)
	}
	var err error
	if d.sum, err = parse4x64Hex(d.SumHex); err != nil {
		return nil, fmt.Errorf("invalid sum_hex: %w", err)
	}
	if d.xor, err = parse4x64Hex(d.XorHex); err != nil {
		return nil, fmt.Errorf("invalid xor_hex: %w", err)
	}
	if d.buckets, err = decodeBucketsB64(d.BucketsB64, d.NumBuckets); err != nil {
		return nil, fmt.Errorf("invalid buckets_b64: %w", err)
	}
	return &d, nil
}

// OpenDigest reads a [Digest] from path.
func OpenDigest(path string) (d *Digest, err error) {
	f, err := os.Open(path) // #nosec G304 -- user-supplied digest path
	if err != nil {
		return nil, err
	}
	defer func() { err = errors.Join(err, f.Close()) }()
	return ReadDigest(f)
}
