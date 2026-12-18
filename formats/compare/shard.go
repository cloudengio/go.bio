// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package compare

import (
	"bufio"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
)

const (
	// DefaultShards is the default number of hash-partitioned temporary shard
	// buckets used when comparing large datasets.
	DefaultShards = 64
	maxShards     = 512
	shardBufSize  = 64 * 1024
)

type pairKey struct {
	ref string
	qry string
}

func hashPair(ref, qry string) uint64 {
	const (
		offset64 = 14695981039346656037
		prime64  = 1099511628211
	)
	var h uint64 = offset64
	for i := range len(ref) {
		h ^= uint64(ref[i])
		h *= prime64
	}
	h ^= 0xff
	h *= prime64
	for i := range len(qry) {
		h ^= uint64(qry[i])
		h *= prime64
	}
	return h
}

func normalizeShards(n int) int {
	if n <= 0 {
		return DefaultShards
	}
	return min(n, maxShards)
}

type shardWriterSet struct {
	files []*os.File
	bws   []*bufio.Writer
	buf   []byte
}

func openShardWriters(dir, prefix string, n int) (*shardWriterSet, error) {
	sw := &shardWriterSet{
		files: make([]*os.File, n),
		bws:   make([]*bufio.Writer, n),
		buf:   make([]byte, 0, 512),
	}
	for i := range n {
		path := filepath.Join(dir, fmt.Sprintf("%s-%04d.bin", prefix, i))
		f, err := os.OpenFile(path, os.O_CREATE|os.O_WRONLY|os.O_TRUNC, 0o600) // #nosec G304 -- internal temp shard path
		if err != nil {
			_ = sw.closeAll()
			return nil, err
		}
		sw.files[i] = f
		sw.bws[i] = bufio.NewWriterSize(f, shardBufSize)
	}
	return sw, nil
}

func (sw *shardWriterSet) writeRecord(shard int, build func([]byte) []byte) error {
	sw.buf = build(sw.buf[:0])
	_, err := sw.bws[shard].Write(sw.buf)
	return err
}

func (sw *shardWriterSet) closeAll() error {
	var firstErr error
	for i, bw := range sw.bws {
		if bw != nil {
			if err := bw.Flush(); err != nil && firstErr == nil {
				firstErr = err
			}
			sw.bws[i] = nil
		}
		if sw.files[i] != nil {
			if err := sw.files[i].Close(); err != nil && firstErr == nil {
				firstErr = err
			}
			sw.files[i] = nil
		}
	}
	return firstErr
}

func appendStr(b []byte, s string) []byte {
	b = binary.AppendUvarint(b, uint64(len(s)))
	return append(b, s...)
}

func appendVarint(b []byte, v int64) []byte {
	return binary.AppendVarint(b, v)
}

func appendFloat64(b []byte, v float64) []byte {
	return binary.LittleEndian.AppendUint64(b, math.Float64bits(v))
}

type shardReader struct {
	br  *bufio.Reader
	buf []byte
}

func newShardReader(r io.Reader) *shardReader {
	return &shardReader{
		br:  bufio.NewReaderSize(r, shardBufSize),
		buf: make([]byte, 0, 256),
	}
}

func (sr *shardReader) readString() (string, error) {
	n, err := binary.ReadUvarint(sr.br)
	if err != nil {
		return "", err
	}
	if n > 1<<20 {
		return "", fmt.Errorf("shard record string too large: %d", n)
	}
	ni := int(n)
	if cap(sr.buf) < ni {
		sr.buf = make([]byte, ni)
	} else {
		sr.buf = sr.buf[:ni]
	}
	if _, err := io.ReadFull(sr.br, sr.buf); err != nil {
		return "", err
	}
	return string(sr.buf), nil
}

func (sr *shardReader) readVarint() (int64, error) {
	return binary.ReadVarint(sr.br)
}

func (sr *shardReader) readFloat64() (float64, error) {
	var b [8]byte
	if _, err := io.ReadFull(sr.br, b[:]); err != nil {
		return 0, err
	}
	return math.Float64frombits(binary.LittleEndian.Uint64(b[:])), nil
}

func readShardStream(path string, fn func(*shardReader) error) error {
	f, err := os.Open(path) // #nosec G304 -- internal temp shard path
	if err != nil {
		return err
	}
	sr := newShardReader(f)
	for {
		err := fn(sr)
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			_ = f.Close()
			return err
		}
	}
	return f.Close()
}
