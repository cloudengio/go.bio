// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"
	"iter"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/textstream"
)

const (
	// DefaultBatchSize is the default number of ANI records parsed per stream
	// batch.
	DefaultBatchSize = 1024
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
	// DefaultInternCapacity is the default maximum number of distinct genome
	// names cached by a Reader to avoid repeated allocations.
	DefaultInternCapacity = 4096
)

type options struct {
	format         Format
	batchSize      int
	bufferSize     int
	internCapacity int
	streamOpts     []stream.Option
}

func defaultOptions() options {
	return options{
		format:         FormatAuto,
		batchSize:      DefaultBatchSize,
		bufferSize:     DefaultBufferSize,
		internCapacity: DefaultInternCapacity,
	}
}

func resolveOptions(opts []Option) options {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	return o
}

// Option configures an ANI Reader, Scanner, or Iter.
type Option func(*options)

// WithFormat sets the input ANI format. The default is [FormatAuto].
func WithFormat(f Format) Option {
	return func(o *options) {
		if f == "" {
			f = FormatAuto
		}
		o.format = f
	}
}

// WithBatchSize sets the number of ANI records parsed per stream batch.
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

// WithInternCapacity sets the maximum number of distinct query and reference
// names retained in the Reader's string interning table. Zero disables
// interning.
func WithInternCapacity(n int) Option {
	return func(o *options) {
		o.internCapacity = max(n, 0)
	}
}

// Reader reads and parses ANI records from an io.Reader in batches suitable
// for [cloudeng.io/algo/container/stream]. A Reader is not safe for concurrent
// use.
type Reader struct {
	br          *bufio.Reader
	lineBuf     []byte
	parser      *lineParser
	initialized bool
	lineNum     int
	eof         bool
}

// NewReader returns a new Reader that reads ANI records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	return newReader(r, resolveOptions(opts))
}

func newReader(r io.Reader, o options) *Reader {
	return &Reader{
		br:     bufio.NewReaderSize(r, o.bufferSize),
		parser: newLineParser(o.format, textstream.NewInterner(o.internCapacity)),
	}
}

// PopN implements [stream.PopN] by parsing up to len(items) ANI records from
// the underlying reader.
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error) {
	if err := ctx.Err(); err != nil {
		return 0, true, err
	}
	if len(items) == 0 {
		return 0, true, errors.New("ani: PopN called with empty items slice")
	}
	if r.eof {
		return 0, true, nil
	}
	n := 0
	for n < len(items) {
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
		if !r.initialized {
			r.initialized = true
			isHeader, err := r.parser.initFromFirstLine(line)
			if err != nil {
				return n, true, fmt.Errorf("ani: line %d: %w", r.lineNum, err)
			}
			if isHeader {
				if eof {
					r.eof = true
					return n, true, nil
				}
				continue
			}
		}
		rec, err := r.parser.parseDataLine(line)
		if err != nil {
			return n, true, fmt.Errorf("ani: line %d: %w", r.lineNum, err)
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

func streamOptions(o options) []stream.Option {
	streamOpts := make([]stream.Option, 0, 1+len(o.streamOpts))
	streamOpts = append(streamOpts, stream.WithBatchSize(o.batchSize))
	return append(streamOpts, o.streamOpts...)
}

// NewScanner returns a [stream.Scanner] that streams parsed ANI records from r.
// Callers must call Close on the returned Scanner when done.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	o := resolveOptions(opts)
	return stream.NewScanner(newReader(r, o).PopN, streamOptions(o)...)
}

// Iter returns an iterator over the ANI records read from r. If an error
// occurs, it is yielded with a zero T as the final element.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	o := resolveOptions(opts)
	return stream.Iter(ctx, newReader(r, o).PopN, streamOptions(o)...)
}
