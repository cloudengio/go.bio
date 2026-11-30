// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"iter"

	"cloudeng.io/algo/container/stream"
)

const (
	// DefaultBatchSize is the default number of PAF records parsed per stream
	// batch.
	DefaultBatchSize = 1024
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
	// DefaultInternCapacity is the default maximum number of distinct sequence
	// names and tag keys cached by a Reader to avoid repeated allocations.
	DefaultInternCapacity = 4096
)

type options struct {
	batchSize      int
	bufferSize     int
	internCapacity int
	skipTags       bool
	streamOpts     []stream.Option
}

func defaultOptions() options {
	return options{
		batchSize:      DefaultBatchSize,
		bufferSize:     DefaultBufferSize,
		internCapacity: DefaultInternCapacity,
	}
}

// Option configures a PAF Reader, Scanner, or Iter.
type Option func(*options)

// WithBatchSize sets the number of PAF records parsed per stream batch.
// Values less than 1 use DefaultBatchSize.
func WithBatchSize(n int) Option {
	return func(o *options) {
		if n >= 1 {
			o.batchSize = n
		} else {
			o.batchSize = DefaultBatchSize
		}
	}
}

// WithPrefetch sets the number of batches prefetched ahead of consumption.
// Zero disables prefetching.
func WithPrefetch(n int) Option {
	return func(o *options) {
		o.streamOpts = append(o.streamOpts, stream.WithPrefetch(n))
	}
}

// WithStreamOptions appends additional stream.Option values to the underlying
// stream.Scanner or stream.Iter.
func WithStreamOptions(opts ...stream.Option) Option {
	return func(o *options) {
		o.streamOpts = append(o.streamOpts, opts...)
	}
}

// WithBufferSize sets the size in bytes of the internal bufio.Reader buffer.
// Values less than 1 use DefaultBufferSize.
func WithBufferSize(n int) Option {
	return func(o *options) {
		if n >= 1 {
			o.bufferSize = n
		} else {
			o.bufferSize = DefaultBufferSize
		}
	}
}

// WithSkipTags disables parsing of optional SAM-style tags when only the 12
// mandatory PAF fields are needed.
func WithSkipTags(skip bool) Option {
	return func(o *options) {
		o.skipTags = skip
	}
}

// WithInternCapacity sets the maximum number of distinct sequence names and
// tag keys retained in the Reader's string interning table. Zero disables
// interning.
func WithInternCapacity(n int) Option {
	return func(o *options) {
		o.internCapacity = max(n, 0)
	}
}

type interner struct {
	m   map[string]string
	cap int
}

func newInterner(capacity int) *interner {
	if capacity <= 0 {
		return nil
	}
	return &interner{
		m:   make(map[string]string, min(capacity, 256)),
		cap: capacity,
	}
}

func (in *interner) get(b []byte) string {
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

// Reader reads and parses PAF records from an io.Reader in batches suitable
// for [cloudeng.io/algo/container/stream]. A Reader is not safe for concurrent
// use.
type Reader struct {
	br       *bufio.Reader
	lineBuf  []byte
	intern   *interner
	skipTags bool
	lineNum  int
	eof      bool
}

// NewReader returns a new Reader that reads PAF records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	return newReader(r, resolveOptions(opts))
}

func newReader(r io.Reader, o options) *Reader {
	return &Reader{
		br:       bufio.NewReaderSize(r, o.bufferSize),
		intern:   newInterner(o.internCapacity),
		skipTags: o.skipTags,
	}
}

func resolveOptions(opts []Option) options {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	return o
}

// PopN implements [stream.PopN] by parsing up to len(items) PAF records from
// the underlying reader.
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error) {
	if err := ctx.Err(); err != nil {
		return 0, true, err
	}
	if len(items) == 0 {
		return 0, true, errors.New("paf: PopN called with empty items slice")
	}
	if r.eof {
		return 0, true, nil
	}
	n := 0
	for n < len(items) {
		line, eof, err := r.readLine()
		if err != nil {
			return n, true, err
		}
		if len(line) == 0 {
			if eof {
				r.eof = true
				return n, true, nil
			}
			continue
		}
		rec, err := parseLine(line, r.intern, r.skipTags)
		if err != nil {
			return n, true, fmt.Errorf("paf: line %d: %w", r.lineNum, err)
		}
		items[n] = rec
		n++
		if eof {
			r.eof = true
			return n, true, nil
		}
	}
	return n, false, nil
}

func (r *Reader) readLine() (line []byte, eof bool, err error) {
	raw, err := r.br.ReadSlice('\n')
	if err == nil {
		r.lineNum++
		return trimLineEnding(raw), false, nil
	}
	if errors.Is(err, io.EOF) {
		if len(raw) > 0 {
			r.lineNum++
			return trimLineEnding(raw), true, nil
		}
		return nil, true, nil
	}
	if !errors.Is(err, bufio.ErrBufferFull) {
		return nil, true, err
	}
	r.lineBuf = append(r.lineBuf[:0], raw...)
	for {
		raw, err = r.br.ReadSlice('\n')
		r.lineBuf = append(r.lineBuf, raw...)
		if err == nil {
			r.lineNum++
			return trimLineEnding(r.lineBuf), false, nil
		}
		if errors.Is(err, io.EOF) {
			r.lineNum++
			return trimLineEnding(r.lineBuf), true, nil
		}
		if !errors.Is(err, bufio.ErrBufferFull) {
			return nil, true, err
		}
	}
}

func streamOptions(o options) []stream.Option {
	streamOpts := make([]stream.Option, 0, 1+len(o.streamOpts))
	streamOpts = append(streamOpts, stream.WithBatchSize(o.batchSize))
	return append(streamOpts, o.streamOpts...)
}

// NewScanner returns a [stream.Scanner] that streams parsed PAF records from r.
// Callers must call Close on the returned Scanner when done.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	o := resolveOptions(opts)
	return stream.NewScanner(newReader(r, o).PopN, streamOptions(o)...)
}

// Iter returns an iterator over the PAF records read from r. If an error
// occurs, it is yielded with a zero T as the final element. The iterator is
// single-use: since it consumes r, ranging over it a second time continues
// from wherever the previous range stopped rather than restarting.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	o := resolveOptions(opts)
	return stream.Iter(ctx, newReader(r, o).PopN, streamOptions(o)...)
}
