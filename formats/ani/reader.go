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
	rawRecords     bool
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

// WithRawRecords controls whether each record's unparsed input is stored in
// T.Raw. It is off by default since it costs an allocation per record.
func WithRawRecords(raw bool) Option {
	return func(o *options) {
		o.rawRecords = raw
	}
}

// Reader reads and parses ANI records from an io.Reader in batches suitable
// for [cloudeng.io/algo/container/stream]. Empty lines and lines starting
// with '#' are skipped. A Reader is not safe for concurrent use.
type Reader struct {
	br         *bufio.Reader
	opts       options
	lineBuf    []byte
	recBuf     []byte
	header     []byte
	parser     *lineParser
	configured bool // the first non-comment line has been seen
	seenRecord bool // a data record has been parsed
	lineNum    int
	eof        bool
}

// NewReader returns a new Reader that reads ANI records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	o := resolveOptions(opts)
	return &Reader{
		br:     bufio.NewReaderSize(r, o.bufferSize),
		opts:   o,
		parser: newLineParser(o.format, textstream.NewInterner(o.internCapacity)),
	}
}

// Header returns the lines that preceded the first record: any '#' comment
// lines and the format's header line, each terminated by a newline. It is
// complete once PopN has returned the first record or reported the end of
// the input, and is not modified thereafter. Comment lines that follow the
// first record are not included.
func (r *Reader) Header() []byte {
	return r.header
}

// Format returns the input format, which for FormatAuto is the detected
// format once the first non-comment line has been read.
func (r *Reader) Format() Format {
	return r.parser.format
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
		rec, ok, eof, err := r.next()
		if err != nil {
			return n, true, fmt.Errorf("ani: line %d: %w", r.lineNum, err)
		}
		if ok {
			items[n] = rec
			n++
		}
		if eof {
			r.eof = true
			return n, true, nil
		}
	}
	return n, false, nil
}

// next reads and parses the next line, returning ok == false for comment,
// empty and header lines.
func (r *Reader) next() (rec T, ok, eof bool, err error) {
	line, eof, err := textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum)
	if err != nil {
		return T{}, false, true, err
	}
	if r.parser.delim == ',' && !csvQuotesBalanced(line) {
		if line, eof, err = r.readCSVContinuation(line, eof); err != nil {
			return T{}, false, true, err
		}
	}
	if len(line) == 0 || line[0] == '#' {
		r.appendHeader(line)
		return T{}, false, eof, nil
	}
	if !r.configured {
		r.configured = true
		isHeader, err := r.parser.initFromFirstLine(line)
		if err != nil {
			return T{}, false, true, err
		}
		if isHeader {
			r.appendHeader(line)
			return T{}, false, eof, nil
		}
	}
	rec, err = r.parser.parseDataLine(line)
	if err != nil {
		return T{}, false, true, err
	}
	if r.opts.rawRecords {
		rec.Raw = string(line)
	}
	r.seenRecord = true
	return rec, true, eof, nil
}

func (r *Reader) appendHeader(line []byte) {
	if r.seenRecord || len(line) == 0 {
		return
	}
	r.header = append(r.header, line...)
	r.header = append(r.header, '\n')
}

// readCSVContinuation appends subsequent lines to first until its quotes are
// balanced, for CSV records whose quoted fields contain newlines.
func (r *Reader) readCSVContinuation(first []byte, eof bool) ([]byte, bool, error) {
	r.recBuf = append(r.recBuf[:0], first...)
	for !csvQuotesBalanced(r.recBuf) {
		if eof {
			return nil, true, fmt.Errorf("%w: unterminated quoted field", ErrInvalidCSV)
		}
		var line []byte
		var err error
		if line, eof, err = textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum); err != nil {
			return nil, true, err
		}
		r.recBuf = append(r.recBuf, '\n')
		r.recBuf = append(r.recBuf, line...)
	}
	return r.recBuf, eof, nil
}

func streamOptions(o options) []stream.Option {
	streamOpts := make([]stream.Option, 0, 1+len(o.streamOpts))
	streamOpts = append(streamOpts, stream.WithBatchSize(o.batchSize))
	return append(streamOpts, o.streamOpts...)
}

// Scanner returns a [stream.Scanner] that streams the records read by r,
// configured with the batch size and stream options r was created with.
// Callers must call Close on the returned Scanner when done.
func (r *Reader) Scanner() *stream.Scanner[T] {
	return stream.NewScanner(r.PopN, streamOptions(r.opts)...)
}

// Iter returns a single-use iterator over the records read by r; see [Iter].
func (r *Reader) Iter(ctx context.Context) iter.Seq2[T, error] {
	return stream.Iter(ctx, r.PopN, streamOptions(r.opts)...)
}

// NewScanner returns a [stream.Scanner] that streams parsed ANI records from r.
// Callers must call Close on the returned Scanner when done.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	return NewReader(r, opts...).Scanner()
}

// Iter returns an iterator over the ANI records read from r. If an error
// occurs, it is yielded with a zero T as the final element. The iterator is
// single-use: since it consumes r, ranging over it a second time continues
// from wherever the previous range stopped rather than restarting.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	return NewReader(r, opts...).Iter(ctx)
}
