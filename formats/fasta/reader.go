// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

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
	// DefaultBatchSize is the default number of FASTA records parsed per
	// stream batch.
	DefaultBatchSize = 64
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
)

type options struct {
	batchSize  int
	bufferSize int
	alpha      Alphabet
	uppercase  bool
	streamOpts []stream.Option
}

func defaultOptions() options {
	return options{
		batchSize:  DefaultBatchSize,
		bufferSize: DefaultBufferSize,
		alpha:      AlphabetAny,
	}
}

func resolveOptions(opts []Option) options {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	return o
}

// Option configures a FASTA Reader, Scanner, or Iter.
type Option func(*options)

// WithBatchSize sets the number of FASTA records parsed per stream batch.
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

// WithAlphabet configures sequence symbol validation while parsing.
// The default is [AlphabetAny].
func WithAlphabet(alpha Alphabet) Option {
	return func(o *options) {
		o.alpha = alpha
	}
}

// WithUppercase normalizes all sequence letters to uppercase while parsing.
// By default, case is preserved (e.g., for soft-masked genomes).
func WithUppercase(uppercase bool) Option {
	return func(o *options) {
		o.uppercase = uppercase
	}
}

// Reader reads and parses FASTA records from an io.Reader in batches suitable
// for [cloudeng.io/algo/container/stream]. A Reader is not safe for concurrent
// use.
type Reader struct {
	br        *bufio.Reader
	lineBuf   []byte
	alpha     Alphabet
	uppercase bool
	lineNum   int
	cur       T
	hasCur    bool
	eof       bool
}

// NewReader returns a new Reader that reads FASTA records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	return newReader(r, resolveOptions(opts))
}

func newReader(r io.Reader, o options) *Reader {
	return &Reader{
		br:        bufio.NewReaderSize(r, o.bufferSize),
		alpha:     o.alpha,
		uppercase: o.uppercase,
	}
}

// PopN implements [stream.PopN] by parsing up to len(items) FASTA records from
// the underlying reader.
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error) {
	if err := ctx.Err(); err != nil {
		return 0, true, err
	}
	if len(items) == 0 {
		return 0, true, errors.New("fasta: PopN called with empty items slice")
	}
	if r.eof {
		return r.flushPending(items)
	}
	n := 0
	for n < len(items) {
		line, eof, err := textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum)
		if err != nil {
			return n, true, err
		}
		if eof {
			r.eof = true
		}
		emitted, err := r.processLine(line, items, &n)
		if err != nil {
			return n, true, err
		}
		if emitted && n == len(items) {
			break
		}
		if eof {
			break
		}
	}
	if r.eof {
		return r.flushAtEOF(items, n)
	}
	return n, false, nil
}

func (r *Reader) flushPending(items []T) (int, bool, error) {
	if !r.hasCur {
		return 0, true, nil
	}
	items[0] = r.cur
	r.cur = T{}
	r.hasCur = false
	return 1, true, nil
}

func (r *Reader) flushAtEOF(items []T, n int) (int, bool, error) {
	if r.hasCur {
		if n < len(items) {
			items[n] = r.cur
			n++
			r.cur = T{}
			r.hasCur = false
			return n, true, nil
		}
		return n, false, nil
	}
	return n, true, nil
}

func (r *Reader) processLine(line []byte, items []T, n *int) (bool, error) {
	if len(line) == 0 {
		return false, nil
	}
	if line[0] == '>' {
		id, desc, err := parseHeaderLine(line)
		if err != nil {
			return false, fmt.Errorf("fasta: line %d: %w", r.lineNum, err)
		}
		emitted := false
		if r.hasCur {
			items[*n] = r.cur
			*n++
			emitted = true
		}
		r.cur = T{ID: id, Description: desc}
		r.hasCur = true
		return emitted, nil
	}
	if !r.hasCur {
		if line[0] == ';' || line[0] == '#' {
			return false, nil
		}
		return false, fmt.Errorf("fasta: line %d: %w", r.lineNum, ErrUnexpectedSequence)
	}
	if line[0] == ';' {
		return false, nil
	}
	var err error
	r.cur.Seq, err = appendSeqLine(r.cur.Seq, line, r.alpha, r.uppercase)
	if err != nil {
		return false, fmt.Errorf("fasta: line %d: %w", r.lineNum, err)
	}
	return false, nil
}

func streamOptions(o options) []stream.Option {
	streamOpts := make([]stream.Option, 0, 1+len(o.streamOpts))
	streamOpts = append(streamOpts, stream.WithBatchSize(o.batchSize))
	return append(streamOpts, o.streamOpts...)
}

// NewScanner returns a [stream.Scanner] that streams parsed FASTA records from
// r. Callers must call Close on the returned Scanner when done.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	o := resolveOptions(opts)
	return stream.NewScanner(newReader(r, o).PopN, streamOptions(o)...)
}

// Iter returns an iterator over the FASTA records read from r. If an error
// occurs, it is yielded with a zero T as the final element.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	o := resolveOptions(opts)
	return stream.Iter(ctx, newReader(r, o).PopN, streamOptions(o)...)
}
