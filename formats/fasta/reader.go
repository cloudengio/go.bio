// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fasta

import (
	"bufio"
	"context"
	"fmt"
	"io"
	"iter"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/formats/internal/fastaparse"
	"cloudeng.io/bio/formats/internal/streamutil"
	"cloudeng.io/bio/formats/internal/textstream"
)

const (
	// DefaultBatchSize is the default maximum number of FASTA records parsed
	// per stream batch; see also DefaultBatchBytes.
	DefaultBatchSize = 1024
	// DefaultBatchBytes is the default limit on the sequence storage, in
	// bytes, of the records in a stream batch. A batch ends with the record
	// that reaches the limit, so a batch always holds at least one record.
	DefaultBatchBytes = 64 << 20
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
)

type options struct {
	streamutil.ReaderOptions
	batchBytes int
	alpha      Alphabet
	uppercase  bool
}

func defaultOptions() options {
	return options{
		ReaderOptions: streamutil.ReaderOptions{
			BatchSize:  DefaultBatchSize,
			BufferSize: DefaultBufferSize,
		},
		batchBytes: DefaultBatchBytes,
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

// WithBatchSize sets the maximum number of FASTA records parsed per stream
// batch. Values less than 1 use DefaultBatchSize.
func WithBatchSize(n int) Option {
	return func(o *options) {
		o.SetBatchSize(n, DefaultBatchSize)
	}
}

// WithBatchBytes sets the limit on the sequence storage, in bytes, of the
// records in a stream batch. Values less than 1 use DefaultBatchBytes.
func WithBatchBytes(n int) Option {
	return func(o *options) {
		o.batchBytes = n
		if n < 1 {
			o.batchBytes = DefaultBatchBytes
		}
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
// for [cloudeng.io/algo/container/stream]. Empty lines, and lines starting
// with ';' or '#', are skipped wherever they occur. A Reader is not safe for
// concurrent use.
//
// FASTA records can be very large (a whole chromosome), so a batch is
// limited both by record count (WithBatchSize) and by the sequence storage
// of its records (WithBatchBytes). The records held by a Scanner or Iter
// therefore occupy at most about (prefetch+1) batches of WithBatchBytes,
// plus the record being parsed and the size of any single larger record.
type Reader struct {
	br         *bufio.Reader
	lineBuf    []byte
	alpha      Alphabet
	uppercase  bool
	batchBytes int
	lineNum    int
	cur        T
	hasCur     bool
	eof        bool
}

// NewReader returns a new Reader that reads FASTA records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	return newReader(r, resolveOptions(opts))
}

func newReader(r io.Reader, o options) *Reader {
	return &Reader{
		br:         bufio.NewReaderSize(r, o.BufferSize),
		alpha:      o.alpha,
		uppercase:  o.uppercase,
		batchBytes: o.batchBytes,
	}
}

// PopN implements [stream.PopN] by parsing up to len(items) FASTA records from
// the underlying reader. It returns early once the records returned hold
// the Reader's batch-bytes limit of sequence storage.
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error) {
	if err := ctx.Err(); err != nil {
		return 0, true, err
	}
	if len(items) == 0 {
		return 0, true, streamutil.ErrEmptyItems
	}
	n, size := 0, 0
	for n < len(items) {
		if err := ctx.Err(); err != nil {
			return n, true, err
		}
		if r.eof {
			if r.hasCur {
				items[n] = r.takeCur()
				n++
			}
			return n, true, nil
		}
		line, eof, err := textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum)
		if err != nil {
			return n, true, err
		}
		r.eof = eof
		rec, emitted, err := r.processLine(line)
		if err != nil {
			return n, true, err
		}
		if !emitted {
			continue
		}
		items[n] = rec
		n++
		// Count capacity rather than length since that is the memory held.
		if size += cap(rec.Seq); size >= r.batchBytes {
			break
		}
	}
	return n, false, nil
}

func (r *Reader) takeCur() T {
	rec := r.cur
	r.cur, r.hasCur = T{}, false
	return rec
}

// processLine handles a single line, returning the previous record, if
// complete, when line is a header.
func (r *Reader) processLine(line []byte) (T, bool, error) {
	if len(line) == 0 || line[0] == ';' || line[0] == '#' {
		return T{}, false, nil
	}
	if line[0] == '>' {
		id, desc, err := fastaparse.ParseHeaderLine(line)
		if err != nil {
			return T{}, false, fmt.Errorf("line %d: %w", r.lineNum, err)
		}
		var prev T
		emitted := r.hasCur
		if emitted {
			prev = r.takeCur()
		}
		r.cur, r.hasCur = T{ID: id, Description: desc}, true
		return prev, emitted, nil
	}
	if !r.hasCur {
		return T{}, false, fmt.Errorf("line %d: %w", r.lineNum, ErrUnexpectedSequence)
	}
	var err error
	r.cur.Seq, err = fastaparse.AppendSeqLine(r.cur.Seq, line, r.alpha, r.uppercase)
	if err != nil {
		return T{}, false, fmt.Errorf("line %d: %w", r.lineNum, err)
	}
	return T{}, false, nil
}

// NewScanner returns a [stream.Scanner] that streams parsed FASTA records from
// r. Callers must call Close on the returned Scanner when done. See [Reader]
// for the memory used.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	o := resolveOptions(opts)
	return stream.NewScanner(newReader(r, o).PopN, o.StreamOptions()...)
}

// Iter returns an iterator over the FASTA records read from r. If an error
// occurs, it is yielded with a zero T as the final element. See [Reader] for
// the memory used.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	o := resolveOptions(opts)
	return stream.Iter(ctx, newReader(r, o).PopN, o.StreamOptions()...)
}
