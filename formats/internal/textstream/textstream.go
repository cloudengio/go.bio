// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package textstream provides shared line-reading and string-interning helpers
// for streaming bioinformatics format parsers.
package textstream

import (
	"bufio"
	"errors"
	"io"
)

// Interner caches distinct byte slices as Go strings up to a fixed capacity
// to avoid repeated heap allocations for recurring identifiers.
type Interner struct {
	m   map[string]string
	cap int
}

// NewInterner returns a new Interner with the given maximum capacity, or nil
// if capacity <= 0.
func NewInterner(capacity int) *Interner {
	if capacity <= 0 {
		return nil
	}
	return &Interner{
		m:   make(map[string]string, min(capacity, 256)),
		cap: capacity,
	}
}

// Get returns an interned string equal to b, or allocates string(b).
// It is safe to call on a nil receiver.
func (in *Interner) Get(b []byte) string {
	if in == nil {
		return string(b)
	}
	if s, ok := in.m[string(b)]; ok {
		return s
	}
	s := string(b)
	if len(in.m) < in.cap {
		in.m[s] = s
	}
	return s
}

// GetString returns an interned string equal to s. It is safe to call on a
// nil receiver.
func (in *Interner) GetString(s string) string {
	if in == nil {
		return s
	}
	if existing, ok := in.m[s]; ok {
		return existing
	}
	if len(in.m) < in.cap {
		in.m[s] = s
	}
	return s
}

// TrimLineEnding strips a trailing \n and optional preceding \r from line.
func TrimLineEnding(line []byte) []byte {
	if len(line) > 0 && line[len(line)-1] == '\n' {
		line = line[:len(line)-1]
	}
	if len(line) > 0 && line[len(line)-1] == '\r' {
		line = line[:len(line)-1]
	}
	return line
}

// ReadLine reads the next line from br using lineBuf as fallback storage when a
// line exceeds br's buffer size, incrementing *lineNum on each line read.
func ReadLine(br *bufio.Reader, lineBuf *[]byte, lineNum *int) (line []byte, eof bool, err error) {
	raw, err := br.ReadSlice('\n')
	if err == nil {
		*lineNum++
		return TrimLineEnding(raw), false, nil
	}
	if errors.Is(err, io.EOF) {
		if len(raw) > 0 {
			*lineNum++
			return TrimLineEnding(raw), true, nil
		}
		return nil, true, nil
	}
	if !errors.Is(err, bufio.ErrBufferFull) {
		return nil, true, err
	}
	*lineBuf = append((*lineBuf)[:0], raw...)
	for {
		raw, err = br.ReadSlice('\n')
		*lineBuf = append(*lineBuf, raw...)
		if err == nil {
			*lineNum++
			return TrimLineEnding(*lineBuf), false, nil
		}
		if errors.Is(err, io.EOF) {
			*lineNum++
			return TrimLineEnding(*lineBuf), true, nil
		}
		if !errors.Is(err, bufio.ErrBufferFull) {
			return nil, true, err
		}
	}
}
