// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package delta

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
	// DefaultBatchSize is the default number of delta records parsed per stream
	// batch.
	DefaultBatchSize = 1024
	// DefaultBufferSize is the default I/O read buffer size in bytes.
	DefaultBufferSize = 256 * 1024
	// DefaultInternCapacity is the default maximum number of distinct sequence
	// names cached by a Reader to avoid repeated allocations.
	DefaultInternCapacity = 4096
)

type options struct {
	streamutil.ReaderOptions
	internCapacity int
	skipDeltas     bool
	strictDeltas   bool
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

func resolveOptions(opts []Option) options {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	return o
}

// Option configures a delta Reader, Scanner, or Iter.
type Option func(*options)

// WithBatchSize sets the number of delta records parsed per stream batch.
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

// WithSkipDeltas disables retaining the per-block Deltas slice in memory when
// only coordinates, strand, errors, alignment length, and identity are needed.
// The parser still tracks indel counts and preserves exact alignment block
// lengths.
func WithSkipDeltas(skip bool) Option {
	return func(o *options) {
		o.skipDeltas = skip
	}
}

// WithStrictDeltas enforces that cumulative delta steps in every NUCMER block
// match both reference and query coordinate spans (matching paftools.js
// delta2paf CIGAR validation). By default, mismatched trailing spans (which
// nucmer can occasionally emit at sequence boundaries) are accepted by the
// streaming parser and rejected only when building CIGARs via [T.AppendCIGAR]
// or [T.ToPAF](true).
func WithStrictDeltas(strict bool) Option {
	return func(o *options) {
		o.strictDeltas = strict
	}
}

// WithInternCapacity sets the maximum number of distinct sequence names
// retained in the Reader's string interning table. Zero disables interning.
func WithInternCapacity(n int) Option {
	return func(o *options) {
		o.internCapacity = max(n, 0)
	}
}

// Reader reads and parses MUMmer .delta alignment records from an io.Reader in
// batches suitable for [cloudeng.io/algo/container/stream]. A Reader is not
// safe for concurrent use.
type Reader struct {
	br           *bufio.Reader
	streamOpts   []stream.Option
	lineBuf      []byte
	scratch      [][]byte
	intern       *textstream.Interner
	skipDeltas   bool
	strictDeltas bool
	lineNum      int
	hdr          Header
	hdrDone      bool
	hasGroup     bool
	group        groupHeader
	inBlock      bool
	cur          T
	x            int64
	y            int64
	deltaScratch []int64
	eof          bool
}

// NewReader returns a new Reader that reads .delta records from r.
func NewReader(r io.Reader, opts ...Option) *Reader {
	return newReader(r, resolveOptions(opts))
}

func newReader(r io.Reader, o options) *Reader {
	return &Reader{
		br:           bufio.NewReaderSize(r, o.BufferSize),
		streamOpts:   o.StreamOptions(),
		intern:       textstream.NewInterner(o.internCapacity),
		skipDeltas:   o.skipDeltas,
		strictDeltas: o.strictDeltas,
	}
}

// ReadHeader parses the two-line .delta prologue if it has not yet been read
// and returns it. For empty streams (0 bytes), ReadHeader returns a zero
// Header and nil error. Calling ReadHeader before [Reader.Scanner] allows
// callers to inspect the header safely without racing against background
// prefetching.
func (r *Reader) ReadHeader() (Header, error) {
	if r.hdrDone {
		return r.hdr, nil
	}
	r.hdrDone = true
	line, eof, err := textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum)
	if err != nil {
		return Header{}, err
	}
	if len(line) == 0 && eof {
		r.eof = true
		return Header{}, nil
	}
	refFile, qryFile, scratch, err := parseHeaderFiles(line, r.scratch)
	r.scratch = scratch
	if err != nil {
		return Header{}, fmt.Errorf("delta: line %d: %w", r.lineNum, err)
	}
	if eof {
		return Header{}, fmt.Errorf("delta: line %d: %w: missing NUCMER/PROMER line", r.lineNum, ErrInvalidHeader)
	}
	line, eof, err = textstream.ReadLine(r.br, &r.lineBuf, &r.lineNum)
	if err != nil {
		return Header{}, err
	}
	if len(line) == 0 && eof {
		return Header{}, fmt.Errorf("delta: line %d: %w: missing NUCMER/PROMER line", r.lineNum, ErrInvalidHeader)
	}
	prog, err := parseProgramLine(line)
	if err != nil {
		return Header{}, fmt.Errorf("delta: line %d: %w", r.lineNum, err)
	}
	r.hdr = Header{
		RefFile:   refFile,
		QueryFile: qryFile,
		Program:   prog,
	}
	r.eof = eof
	return r.hdr, nil
}

// Header returns the file header parsed by [Reader.ReadHeader] or during
// scanning.
func (r *Reader) Header() Header {
	return r.hdr
}

// Scanner returns a [stream.Scanner] wrapping this Reader. Callers must call
// Close on the returned Scanner when done.
func (r *Reader) Scanner() *stream.Scanner[T] {
	return stream.NewScanner(r.PopN, r.streamOpts...)
}

// PopN implements [stream.PopN] by parsing up to len(items) delta records from
// the underlying reader.
func (r *Reader) PopN(ctx context.Context, items []T) (int, bool, error) {
	if err := ctx.Err(); err != nil {
		return 0, true, err
	}
	if len(items) == 0 {
		return 0, true, streamutil.ErrEmptyItems
	}
	if !r.hdrDone {
		if _, err := r.ReadHeader(); err != nil {
			return 0, true, err
		}
	}
	if r.eof {
		if r.inBlock {
			return 0, true, fmt.Errorf("delta: line %d: %w", r.lineNum, ErrUnterminatedBlock)
		}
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
		rec, emitted, err := r.processLine(line)
		if err != nil {
			return n, true, fmt.Errorf("delta: line %d: %w", r.lineNum, err)
		}
		if emitted {
			items[n] = rec
			n++
		}
		if eof {
			r.eof = true
			if r.inBlock {
				return n, true, fmt.Errorf("delta: line %d: %w", r.lineNum, ErrUnterminatedBlock)
			}
			return n, true, nil
		}
	}
	return n, false, nil
}

func (r *Reader) processLine(line []byte) (T, bool, error) {
	if len(line) == 0 {
		return T{}, false, nil
	}
	if r.inBlock {
		return r.processDeltaStep(line)
	}
	if line[0] == '>' {
		g, scratch, err := parseGroupHeader(line, r.scratch, r.intern)
		r.scratch = scratch
		if err != nil {
			return T{}, false, err
		}
		r.group = g
		r.hasGroup = true
		return T{}, false, nil
	}
	if !r.hasGroup {
		return T{}, false, fmt.Errorf("%w: alignment line before '>' header", ErrInvalidGroup)
	}
	rec, scratch, err := parseBlockHeader(line, r.group, r.hdr.Program, r.scratch)
	r.scratch = scratch
	if err != nil {
		return T{}, false, err
	}
	r.cur = rec
	r.x, r.y = 0, 0
	if !r.skipDeltas {
		r.deltaScratch = r.deltaScratch[:0]
	}
	r.inBlock = true
	return T{}, false, nil
}

func (r *Reader) processDeltaStep(line []byte) (T, bool, error) {
	d, err := parseSignedInt64(line)
	if err != nil {
		return T{}, false, fmt.Errorf("delta step: %w", err)
	}
	if d == 0 {
		if !r.skipDeltas && len(r.deltaScratch) > 0 {
			r.cur.Deltas = r.deltaScratch
		}
		if err := finalizeBlockDeltas(&r.cur, r.x, r.y, r.strictDeltas); err != nil {
			return T{}, false, err
		}
		rec := r.cur
		r.cur = T{}
		r.inBlock = false
		return rec, true, nil
	}
	if d > 0 {
		r.x += d
		r.y += d - 1
		r.cur.rDeletions++
	} else {
		r.x += -d - 1
		r.y += -d
		r.cur.qInsertions++
	}
	if !r.skipDeltas {
		r.deltaScratch = append(r.deltaScratch, d)
	}
	return T{}, false, nil
}

// NewScanner returns a [stream.Scanner] that streams parsed delta records from
// r. Callers must call Close on the returned Scanner when done.
func NewScanner(r io.Reader, opts ...Option) *stream.Scanner[T] {
	return NewReader(r, opts...).Scanner()
}

// Iter returns an iterator over the delta records read from r. If an error
// occurs, it is yielded with a zero T as the final element. The iterator is
// single-use.
func Iter(ctx context.Context, r io.Reader, opts ...Option) iter.Seq2[T, error] {
	o := resolveOptions(opts)
	return stream.Iter(ctx, newReader(r, o).PopN, o.StreamOptions()...)
}
