// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package paf

import (
	"bufio"
	"context"
	"fmt"
	"io"
	"iter"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/bio/formats/internal/textstream"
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
	streamutil.ReaderOptions
	internCapacity int
	skipTags       bool
	filterTags     bool
	tagKeys        [][2]byte
}

func defaultOptions() options {
	return options{
		ReaderOptions: streamutil.ReaderOptions{
			BatchSize:  DefaultBatchSize,
			BufferSize: DefaultBufferSize,
		},
		internCapacity: DefaultInternCapacity,
	}
}

// Option configures a PAF Reader, Scanner, or Iter.
type Option func(*options)

// WithBatchSize sets the number of PAF records parsed per stream batch.
// Values less than 1 use DefaultBatchSize.
func WithBatchSize(n int) Option {
	return func(o *options) {
		o.SetBatchSize(n, DefaultBatchSize)
	}
}

// WithPrefetch sets the number of batches prefetched ahead of consumption.
// Zero disables prefetching.
func WithPrefetch(n int) Option {
	return func(o *options) {
		o.AddStreamOptions(stream.WithPrefetch(n))
	}
}

// WithStreamOptions appends additional stream.Option values to the underlying
// stream.Scanner or stream.Iter.
func WithStreamOptions(opts ...stream.Option) Option {
	return func(o *options) {
		o.AddStreamOptions(opts...)
	}
}

// WithBufferSize sets the size in bytes of the internal bufio.Reader buffer.
// Values less than 1 use DefaultBufferSize.
func WithBufferSize(n int) Option {
	return func(o *options) {
		o.SetBufferSize(n, DefaultBufferSize)
	}
}

// WithSkipTags disables parsing of optional SAM-style tags when only the 12
// mandatory PAF fields are needed.
func WithSkipTags(skip bool) Option {
	return func(o *options) {
		o.skipTags = skip
	}
}

// WithTagKeys restricts retained optional SAM-style tags to the specified
// 2-character tag keys (e.g. "de", "dv"), avoiding allocations for unretained
// tags on large PAF files. Calling WithTagKeys with no keys discards all tags.
func WithTagKeys(keys ...string) Option {
	return func(o *options) {
		o.filterTags = true
		o.tagKeys = o.tagKeys[:0]
		for _, k := range keys {
			if len(k) == 2 {
				o.tagKeys = append(o.tagKeys, [2]byte{k[0], k[1]})
			}
		}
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

// Reader reads and parses PAF records from an io.Reader in batches suitable
// for [cloudeng.io/algo/container/stream]. A Reader is not safe for concurrent
// use.
type Reader struct {
	br         *bufio.Reader
	lineBuf    []byte
	intern     *textstream.Interner
	skipTags   bool
	filterTags bool
	tagKeys    [][2]byte
	lineNum    int
	eof        bool
}

// NewReader returns a new Reader that reads PAF records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	return newReader(r, resolveOptions(opts))
}

func newReader(r io.Reader, o options) *Reader {
	return &Reader{
		br:         bufio.NewReaderSize(r, o.BufferSize),
		intern:     textstream.NewInterner(o.internCapacity),
		skipTags:   o.skipTags,
		filterTags: o.filterTags,
		tagKeys:    o.tagKeys,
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
		return 0, true, streamutil.ErrEmptyItems
	}
	if r.eof {
		return 0, true, nil
	}
	n := 0
	for n < len(items) {
		if err := ctx.Err(); err != nil {
			return n, true, err
		}
		line, eof, err := textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum)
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
		rec, err := parseLine(line, r.intern, r.skipTags, r.filterTags, r.tagKeys)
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

// NewScanner returns a [stream.Scanner] that streams parsed PAF records from r.
// Callers must call Close on the returned Scanner when done.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	o := resolveOptions(opts)
	return stream.NewScanner(newReader(r, o).PopN, o.StreamOptions()...)
}

// Iter returns an iterator over the PAF records read from r. If an error
// occurs, it is yielded with a zero T as the final element. The iterator is
// single-use: since it consumes r, ranging over it a second time continues
// from wherever the previous range stopped rather than restarting.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	o := resolveOptions(opts)
	return stream.Iter(ctx, newReader(r, o).PopN, o.StreamOptions()...)
}
