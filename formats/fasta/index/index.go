// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"bufio"
	"bytes"
	"context"
	"encoding/binary"
	"errors"
	"fmt"
	"hash/crc32"
	"io"
	"iter"
	"math"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strings"

	"cloudeng.io/bio/formats/internal/fastaparse"
)

// DefaultKmerSize is the default k-mer length used in [ModeKmer].
const DefaultKmerSize = 31

// Mode selects the indexing data structure built from a FASTA dataset.
type Mode uint8

const (
	// ModeFMIndex builds an exact FM-Index (SA-IS + bit-sliced BWT + sampled SA)
	// along with the sequence ID index.
	ModeFMIndex Mode = iota
	// ModeKmer builds a 16-bit Binary Fuse Filter over canonical ntHash k-mers
	// along with the sequence ID index. Only k-mers made up entirely of
	// A, C, G, T or U (in either case, with U treated as T) are indexed;
	// k-mers containing N, IUPAC ambiguity codes, gaps or any other byte are
	// skipped, both when building and when querying.
	ModeKmer
	// ModeIDOnly builds only the sequence ID index and metadata table.
	ModeIDOnly
)

var modeNames = [...]string{
	ModeFMIndex: "fm",
	ModeKmer:    "kmer",
	ModeIDOnly:  "id",
}

// Modes returns all supported indexing modes in a fixed order.
func Modes() []Mode {
	return []Mode{ModeFMIndex, ModeKmer, ModeIDOnly}
}

// String returns the mode name ("fm", "kmer", or "id").
func (m Mode) String() string {
	if int(m) < len(modeNames) {
		return modeNames[m]
	}
	return fmt.Sprintf("Mode(%d)", m)
}

// ParseMode parses an indexing mode name ("fm", "fmindex", "kmer", or "id").
func ParseMode(s string) (Mode, error) {
	switch strings.ToLower(strings.TrimSpace(s)) {
	case "", "fm", "fmindex", "fm-index":
		return ModeFMIndex, nil
	case "kmer", "k-mer":
		return ModeKmer, nil
	case "id", "id-only":
		return ModeIDOnly, nil
	default:
		return 0, fmt.Errorf("fasta/index: unknown mode %q", s)
	}
}

// Entry records metadata for a single indexed FASTA sequence.
type Entry struct {
	ID          string
	Description string
	Offset      uint64
	Length      uint64
}

// Match identifies an occurrence of a query sequence inside an indexed record.
type Match struct {
	ID                string
	Offset            uint64
	ReverseComplement bool
}

type options struct {
	mode         Mode
	kmerSize     int
	saSampleRate int
	uppercase    bool
	alpha        fastaparse.Alphabet
	bufferSize   int
}

func defaultOptions() options {
	return options{
		mode:         ModeFMIndex,
		kmerSize:     DefaultKmerSize,
		saSampleRate: DefaultSASampleRate,
		uppercase:    true,
		alpha:        fastaparse.AlphabetAny,
		bufferSize:   256 * 1024,
	}
}

// Option configures [Build].
type Option func(*options)

// WithMode selects the indexing mode (default [ModeFMIndex]).
func WithMode(m Mode) Option {
	return func(o *options) { o.mode = m }
}

// WithKmerSize sets the k-mer length for [ModeKmer] (default [DefaultKmerSize]).
// Values less than 1 fail validation in [Build] when [ModeKmer] is selected.
func WithKmerSize(k int) Option {
	return func(o *options) { o.kmerSize = k }
}

// WithSASampleRate sets the suffix-array sampling rate for coordinate locating
// in [ModeFMIndex]. Must be 0 (disable Locate) or a power of 2 (default 32).
func WithSASampleRate(rate int) Option {
	return func(o *options) { o.saSampleRate = rate }
}

// WithUppercase controls whether sequences are uppercased before indexing
// (default true, enabling case-insensitive lookups across soft-masked FASTA).
// [ModeKmer] is always case-insensitive since it only indexes A/C/G/T/U.
func WithUppercase(uppercase bool) Option {
	return func(o *options) { o.uppercase = uppercase }
}

// WithAlphabet configures sequence validation during [Build].
func WithAlphabet(alpha fastaparse.Alphabet) Option {
	return func(o *options) { o.alpha = alpha }
}

// WithBufferSize sets the read buffer size used during [Build].
func WithBufferSize(n int) Option {
	return func(o *options) {
		if n > 0 {
			o.bufferSize = n
		}
	}
}

// T is an in-memory sequence and ID index built from a FASTA dataset.
// T is safe for concurrent read/lookup calls once built or loaded.
type T struct {
	mode       Mode
	kmerSize   int
	uppercase  bool
	totalBases uint64
	entries    []Entry
	idFilter   *binaryFuse16
	idMap      map[string]uint32
	fm         *fmIndex
	kmers      *binaryFuse16
}

// Build reads FASTA records from r and constructs a FASTA index.
func Build(ctx context.Context, r io.Reader, opts ...Option) (*T, error) {
	o := defaultOptions()
	for _, fn := range opts {
		fn(&o)
	}
	if o.mode == ModeKmer && o.kmerSize < 1 {
		return nil, fmt.Errorf("fasta/index: k-mer size must be >= 1, got %d", o.kmerSize)
	}

	idx := &T{
		mode:      o.mode,
		kmerSize:  o.kmerSize,
		uppercase: o.uppercase,
		idMap:     make(map[string]uint32),
	}

	var text []byte
	var idKeys []uint64
	var kmers kmerAccumulator

	err := fastaparse.Stream(ctx, r, o.alpha, o.uppercase, o.bufferSize, func(id, desc string, seq []byte) error {
		if _, dup := idx.idMap[id]; !dup {
			idx.idMap[id] = uint32(len(idx.entries))
			idKeys = append(idKeys, hashSeq64(id))
		}
		off := uint64(len(text))
		switch o.mode {
		case ModeFMIndex:
			if len(text) > 0 {
				text = append(text, 0x01) // inter-sequence separator
				off = uint64(len(text))
			}
			text = append(text, seq...)
		case ModeKmer:
			hashKmers(seq, o.kmerSize, kmers.add)
		}
		idx.entries = append(idx.entries, Entry{
			ID:          id,
			Description: desc,
			Offset:      off,
			Length:      uint64(len(seq)),
		})
		idx.totalBases += uint64(len(seq))
		return nil
	})
	if err != nil {
		return nil, err
	}
	if err := idx.finalize(o.saSampleRate, text, idKeys, kmers.keys); err != nil {
		return nil, err
	}
	return idx, nil
}

// kmerCompactThreshold is the minimum number of k-mer hashes accumulated
// before they are sorted and deduplicated, bounding the memory used by
// highly repetitive inputs.
const kmerCompactThreshold = 1 << 26

// kmerAccumulator collects k-mer hashes, periodically removing duplicates.
type kmerAccumulator struct {
	keys      []uint64
	compactAt int
}

func (a *kmerAccumulator) add(h uint64) {
	a.keys = append(a.keys, h)
	if len(a.keys) < max(a.compactAt, kmerCompactThreshold) {
		return
	}
	a.keys = sortUnique(a.keys)
	// Compact again only once the slice has doubled, so that inputs with
	// mostly distinct k-mers are not sorted repeatedly.
	a.compactAt = 2 * len(a.keys)
}

// sortUnique sorts keys in place and removes duplicates.
func sortUnique(keys []uint64) []uint64 {
	slices.Sort(keys)
	return slices.Compact(keys)
}

func (t *T) finalize(saRate int, text []byte, idKeys, kmerKeys []uint64) error {
	var err error
	if t.idFilter, err = buildBinaryFuse16(idKeys); err != nil {
		return err
	}
	switch t.mode {
	case ModeFMIndex:
		if len(text) > 0 {
			text = append(text, 0x00) // unique smallest sentinel
			t.fm, err = buildFMIndex(text, saRate)
			return err
		}
		return nil
	case ModeKmer:
		t.kmers, err = buildBinaryFuse16(kmerKeys)
		return err
	case ModeIDOnly:
		return nil
	default:
		return fmt.Errorf("fasta/index: unsupported mode %d", t.mode)
	}
}

// Mode returns the indexing mode used to build t.
func (t *T) Mode() Mode {
	if t == nil {
		return ModeFMIndex
	}
	return t.mode
}

// KmerSize returns the configured k-mer size (for [ModeKmer]).
func (t *T) KmerSize() int {
	if t == nil {
		return 0
	}
	return t.kmerSize
}

// SASampleRate returns the suffix-array sample rate of a [ModeFMIndex] index,
// or 0 if it has none, in which case [T.Locate] and [T.LocateRC] return nil.
func (t *T) SASampleRate() int {
	if t == nil || t.fm == nil {
		return 0
	}
	return int(t.fm.saRate)
}

// NumSeqs returns the number of indexed FASTA records.
func (t *T) NumSeqs() int {
	if t == nil {
		return 0
	}
	return len(t.entries)
}

// TotalBases returns the total sequence length across all indexed records.
func (t *T) TotalBases() int64 {
	if t == nil {
		return 0
	}
	return int64(t.totalBases)
}

// Entries returns an iterator over all indexed sequence entries in input order.
func (t *T) Entries() iter.Seq[Entry] {
	return func(yield func(Entry) bool) {
		if t == nil {
			return
		}
		for _, e := range t.entries {
			if !yield(e) {
				return
			}
		}
	}
}

// HasID reports whether id is present in the indexed FASTA dataset.
func (t *T) HasID(id string) bool {
	if t == nil || len(t.entries) == 0 {
		return false
	}
	if !t.idFilter.contains(hashSeq64(id)) {
		return false
	}
	_, ok := t.idMap[id]
	return ok
}

// Info returns metadata for the first indexed record with the given ID.
func (t *T) Info(id string) (Entry, bool) {
	if t == nil || len(t.entries) == 0 {
		return Entry{}, false
	}
	if !t.idFilter.contains(hashSeq64(id)) {
		return Entry{}, false
	}
	i, ok := t.idMap[id]
	if !ok {
		return Entry{}, false
	}
	return t.entries[i], true
}

// normalizeQuery returns seq, uppercased if t was built with uppercasing, or
// nil if seq is empty or contains a byte that cannot occur in an indexed
// sequence (anything outside 0x21..0x7e). Rejecting such bytes ensures that
// a query cannot match across the inter-record separator or the sentinel.
func (t *T) normalizeQuery(seq []byte, stack *[256]byte) []byte {
	if len(seq) == 0 {
		return nil
	}
	needsUpper := false
	for _, b := range seq {
		if b < 0x21 || b > 0x7e {
			return nil
		}
		if b >= 'a' && b <= 'z' {
			needsUpper = true
		}
	}
	if !t.uppercase || !needsUpper {
		return seq
	}
	var dst []byte
	if len(seq) <= len(stack) {
		dst = stack[:len(seq)]
	} else {
		dst = make([]byte, len(seq))
	}
	for i, b := range seq {
		if b >= 'a' && b <= 'z' {
			b -= 'a' - 'A'
		}
		dst[i] = b
	}
	return dst
}

// Contains reports whether seq exists in the index. In [ModeFMIndex], this is
// exact subsequence existence; in [ModeKmer], it checks whether all of the
// indexed (A/C/G/T/U-only) k-mers of seq are present in the Binary Fuse
// Filter. Always returns false in [ModeIDOnly], for empty queries, and for
// queries containing bytes outside 0x21..0x7e.
func (t *T) Contains(seq []byte) bool {
	if t == nil {
		return false
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	return q != nil && t.contains(q)
}

func (t *T) contains(q []byte) bool {
	switch t.mode {
	case ModeFMIndex:
		return t.fm != nil && t.fm.contains(q)
	case ModeKmer:
		if t.kmers == nil || len(q) < t.kmerSize {
			return false
		}
		allFound := true
		total := 0
		hashKmers(q, t.kmerSize, func(h uint64) {
			total++
			if allFound && !t.kmers.contains(h) {
				allFound = false
			}
		})
		return total > 0 && allFound
	default:
		return false
	}
}

// ContainsRC reports whether seq or its reverse complement exists in the index.
func (t *T) ContainsRC(seq []byte) bool {
	if t == nil {
		return false
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	if q == nil {
		return false
	}
	if t.contains(q) {
		return true
	}
	if t.mode != ModeFMIndex || t.fm == nil {
		// Canonical ntHash k-mers already represent both strands.
		return false
	}
	var rcStack [256]byte
	return t.fm.contains(reverseComplementInto(q, &rcStack))
}

// ContainsKmers evaluates k-mer containment of seq against the index on the
// forward strand, returning the matching k-mer count, total k-mers tested, and
// whether hits/total >= minFraction. In [ModeKmer], the index's own k-mer size
// is always used, only A/C/G/T/U-only k-mers are tested, and both strands are
// matched via canonical hashing. In [ModeFMIndex], k defaults to
// [DefaultKmerSize] unless k > 0 is passed.
func (t *T) ContainsKmers(seq []byte, k int, minFraction float64) (hits, total int, ok bool) {
	return t.containsKmers(seq, k, minFraction, false)
}

// ContainsKmersRC behaves like [T.ContainsKmers], except that in
// [ModeFMIndex] a k-mer counts as a hit if either it or its reverse complement
// appears in the index.
func (t *T) ContainsKmersRC(seq []byte, k int, minFraction float64) (hits, total int, ok bool) {
	return t.containsKmers(seq, k, minFraction, true)
}

func (t *T) containsKmers(seq []byte, k int, minFraction float64, rc bool) (hits, total int, ok bool) {
	if t == nil {
		return 0, 0, false
	}
	if t.mode == ModeKmer {
		k = t.kmerSize
	} else if k <= 0 {
		k = DefaultKmerSize
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	if len(q) < k {
		return 0, 0, false
	}
	switch t.mode {
	case ModeKmer:
		if t.kmers == nil {
			return 0, 0, false
		}
		hashKmers(q, k, func(h uint64) {
			total++
			if t.kmers.contains(h) {
				hits++
			}
		})
	case ModeFMIndex:
		if t.fm == nil {
			return 0, 0, false
		}
		var rcStack [256]byte
		for i := 0; i <= len(q)-k; i++ {
			total++
			sub := q[i : i+k]
			if t.fm.contains(sub) || (rc && t.fm.contains(reverseComplementInto(sub, &rcStack))) {
				hits++
			}
		}
	default:
		return 0, 0, false
	}
	if total == 0 {
		return 0, 0, false
	}
	return hits, total, float64(hits)/float64(total) >= minFraction
}

// Count returns the exact number of occurrences of seq in [ModeFMIndex] (or
// 0/1 in [ModeKmer]).
func (t *T) Count(seq []byte) int64 {
	if t == nil {
		return 0
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	if q == nil {
		return 0
	}
	switch t.mode {
	case ModeFMIndex:
		if t.fm == nil {
			return 0
		}
		return t.fm.count(q)
	case ModeKmer:
		if t.contains(q) {
			return 1
		}
		return 0
	default:
		return 0
	}
}

// CountRC returns the total occurrences of seq and its reverse complement (avoiding
// double-counting palindromic sequences).
func (t *T) CountRC(seq []byte) int64 {
	if t == nil {
		return 0
	}
	if t.mode != ModeFMIndex {
		return t.Count(seq)
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	if q == nil || t.fm == nil {
		return 0
	}
	cnt := t.fm.count(q)
	var rcStack [256]byte
	rc := reverseComplementInto(q, &rcStack)
	if !bytes.Equal(q, rc) {
		cnt += t.fm.count(rc)
	}
	return cnt
}

// Locate returns up to limit exact hit locations (or all hits if limit <= 0)
// for seq in [ModeFMIndex]. Returns nil if SA sampling was disabled or mode is
// not [ModeFMIndex]. Note that a short query can occur a very large number of
// times, so callers should normally pass a limit.
func (t *T) Locate(seq []byte, limit int) []Match {
	if t == nil || t.mode != ModeFMIndex || t.fm == nil {
		return nil
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	if q == nil {
		return nil
	}
	return t.positionsToMatches(t.fm.locate(q, limit), false)
}

// LocateRC returns up to limit exact hit locations (or all hits if limit <= 0)
// on both forward and reverse complement strands in [ModeFMIndex].
func (t *T) LocateRC(seq []byte, limit int) []Match {
	if t == nil || t.mode != ModeFMIndex || t.fm == nil {
		return nil
	}
	var stack [256]byte
	q := t.normalizeQuery(seq, &stack)
	if q == nil {
		return nil
	}
	fwd := t.positionsToMatches(t.fm.locate(q, limit), false)
	if limit > 0 && len(fwd) >= limit {
		return fwd
	}
	var rcStack [256]byte
	rc := reverseComplementInto(q, &rcStack)
	if bytes.Equal(q, rc) {
		return fwd
	}
	rem := 0
	if limit > 0 {
		rem = limit - len(fwd)
	}
	rev := t.positionsToMatches(t.fm.locate(rc, rem), true)
	return append(fwd, rev...)
}

func (t *T) positionsToMatches(positions []uint64, rc bool) []Match {
	if len(positions) == 0 {
		return nil
	}
	matches := make([]Match, 0, len(positions))
	for _, pos := range positions {
		idx := sort.Search(len(t.entries), func(i int) bool {
			return t.entries[i].Offset > pos
		}) - 1
		if idx < 0 {
			continue
		}
		e := t.entries[idx]
		if pos < e.Offset || pos >= e.Offset+e.Length {
			continue
		}
		matches = append(matches, Match{
			ID:                e.ID,
			Offset:            pos - e.Offset,
			ReverseComplement: rc,
		})
	}
	return matches
}

var rcTable [256]byte

func init() {
	for i := range rcTable {
		rcTable[i] = byte(i)
	}
	pairs := [][2]byte{
		{'A', 'T'}, {'C', 'G'},
		{'R', 'Y'}, {'K', 'M'}, {'B', 'V'}, {'D', 'H'},
	}
	for _, p := range pairs {
		a, b := p[0], p[1]
		rcTable[a], rcTable[b] = b, a
		rcTable[a+'a'-'A'], rcTable[b+'a'-'A'] = b+'a'-'A', a+'a'-'A'
	}
	rcTable['U'], rcTable['u'] = 'A', 'a'
}

// ReverseComplement returns the reverse complement of seq.
func ReverseComplement(seq []byte) []byte {
	return reverseComplementInto(seq, nil)
}

func reverseComplementInto(seq []byte, stack *[256]byte) []byte {
	var out []byte
	if stack != nil && len(seq) <= len(stack) {
		out = stack[:len(seq)]
	} else {
		out = make([]byte, len(seq))
	}
	for i, b := range seq {
		out[len(seq)-1-i] = rcTable[b]
	}
	return out
}

// fileMagic identifies an index file and its format version (the fifth
// byte). Version 2 added the CRC-32C trailer.
var fileMagic = [8]byte{'F', 'I', 'D', 'X', 2, 0, 0, 0}

var crcTable = crc32.MakeTable(crc32.Castagnoli)

// IsIndex reports whether br starts with an index file, as written by
// [T.WriteTo], rather than, for example, FASTA text, without consuming any of
// it. It checks only the file signature, not the format version, so that
// [Read] can report an unsupported version rather than the caller treating
// the index as FASTA.
func IsIndex(br *bufio.Reader) (bool, error) {
	magic, err := br.Peek(4)
	if err != nil && !errors.Is(err, io.EOF) {
		return false, err
	}
	return bytes.Equal(magic, fileMagic[:4]), nil
}

type countingWriter struct {
	w io.Writer
	n int64
}

func (c *countingWriter) Write(p []byte) (int, error) {
	n, err := c.w.Write(p)
	c.n += int64(n)
	return n, err
}

// WriteTo serializes the index in a compact binary format to w. The data is
// followed by a CRC-32C (Castagnoli) checksum of everything before it.
func (t *T) WriteTo(w io.Writer) (int64, error) {
	bwBuf := bufio.NewWriterSize(w, 64*1024)
	crc := crc32.New(crcTable)
	cw := &countingWriter{w: io.MultiWriter(bwBuf, crc)}
	bw := &binWriter{w: cw}

	bw.writeBytes(fileMagic[:])
	bw.write(uint8(t.mode))
	bw.write(uint32(t.kmerSize))
	var upper uint8
	if t.uppercase {
		upper = 1
	}
	bw.write(upper)
	bw.write(t.totalBases)
	bw.write(uint32(len(t.entries)))
	for _, e := range t.entries {
		bw.writeStr(e.ID)
		bw.writeStr(e.Description)
		bw.write(e.Offset)
		bw.write(e.Length)
	}
	if bw.err != nil {
		return cw.n, bw.err
	}
	if err := t.idFilter.writeTo(cw); err != nil {
		return cw.n, err
	}
	if err := t.writePayload(cw); err != nil {
		return cw.n, err
	}
	// The checksum itself is written directly to the buffer so that it is
	// not included in the checksum.
	if err := binary.Write(bwBuf, binary.LittleEndian, crc.Sum32()); err != nil {
		return cw.n, err
	}
	if err := bwBuf.Flush(); err != nil {
		return cw.n, err
	}
	return cw.n + 4, nil
}

func (t *T) writePayload(w io.Writer) error {
	switch t.mode {
	case ModeFMIndex:
		var hasFM uint8
		if t.fm != nil {
			hasFM = 1
		}
		if err := binary.Write(w, binary.LittleEndian, hasFM); err != nil {
			return err
		}
		if hasFM == 1 {
			return t.fm.writeTo(w)
		}
	case ModeKmer:
		return t.kmers.writeTo(w)
	}
	return nil
}

// ErrChecksum is returned by [Read] when an index's contents do not match
// its checksum.
var ErrChecksum = errors.New("fasta/index: index file checksum mismatch")

// Read deserializes an index written by [T.WriteTo] from r. It verifies the
// index's checksum and structure, returning an error rather than an index
// that could misbehave when queried.
func Read(r io.Reader) (*T, error) {
	buf := bufio.NewReaderSize(r, 64*1024)
	crc := crc32.New(crcTable)
	tr := io.TeeReader(buf, crc)
	t, err := readIndex(tr)
	if err != nil {
		return nil, err
	}
	var want uint32
	if err := binary.Read(buf, binary.LittleEndian, &want); err != nil {
		return nil, fmt.Errorf("fasta/index: reading checksum: %w", err)
	}
	if want != crc.Sum32() {
		return nil, ErrChecksum
	}
	return t, nil
}

func readIndex(r io.Reader) (*T, error) {
	br := &binReader{r: r}
	var magic [8]byte
	br.readFull(magic[:])
	if br.err != nil {
		return nil, br.err
	}
	if magic != fileMagic {
		return nil, errors.New("fasta/index: invalid index file header or unsupported version")
	}
	var modeByte, upper uint8
	var kmerSize, numEntries uint32
	var totalBases uint64
	br.read(&modeByte)
	br.read(&kmerSize)
	br.read(&upper)
	br.read(&totalBases)
	br.read(&numEntries)
	if br.err != nil {
		return nil, br.err
	}

	if Mode(modeByte) > ModeIDOnly {
		return nil, fmt.Errorf("fasta/index: unsupported mode %d", modeByte)
	}
	if Mode(modeByte) == ModeKmer && (kmerSize < 1 || kmerSize > math.MaxInt32) {
		return nil, fmt.Errorf("fasta/index: invalid k-mer size %d", kmerSize)
	}

	prealloc := int(min(numEntries, 65536))
	t := &T{
		mode:       Mode(modeByte),
		kmerSize:   int(kmerSize),
		uppercase:  upper != 0,
		totalBases: totalBases,
		entries:    make([]Entry, 0, prealloc),
		idMap:      make(map[string]uint32, prealloc),
	}
	for i := range numEntries {
		e := Entry{
			ID:          br.readStr(),
			Description: br.readStr(),
		}
		br.read(&e.Offset)
		br.read(&e.Length)
		if br.err != nil {
			return nil, br.err
		}
		t.entries = append(t.entries, e)
		if _, dup := t.idMap[e.ID]; !dup {
			t.idMap[e.ID] = i
		}
	}
	var err error
	if t.idFilter, err = readBinaryFuse16(r); err != nil {
		return nil, err
	}
	if err := t.readPayload(r); err != nil {
		return nil, err
	}
	if err := t.validateEntries(); err != nil {
		return nil, err
	}
	return t, nil
}

// validateEntries checks that, for an FM-index, the entries are in text
// order and lie within the indexed text, as required by positionsToMatches.
func (t *T) validateEntries() error {
	if t.mode != ModeFMIndex {
		return nil
	}
	var textLen, next uint64
	if t.fm != nil {
		textLen = t.fm.n
	}
	for _, e := range t.entries {
		end := e.Offset + e.Length
		if e.Offset < next || end < e.Offset || (e.Length > 0 && end > textLen) {
			return fmt.Errorf("fasta/index: invalid entry for %q", e.ID)
		}
		next = end
	}
	return nil
}

func (t *T) readPayload(r io.Reader) error {
	var err error
	switch t.mode {
	case ModeFMIndex:
		var hasFM uint8
		if err := binary.Read(r, binary.LittleEndian, &hasFM); err != nil {
			return err
		}
		if hasFM == 1 {
			t.fm, err = readFMIndex(r)
			return err
		}
		return nil
	case ModeKmer:
		t.kmers, err = readBinaryFuse16(r)
		return err
	case ModeIDOnly:
		return nil
	default:
		return fmt.Errorf("fasta/index: unsupported mode %d", t.mode)
	}
}

// Save writes the index atomically to path. The file is created with mode
// 0644 and synced to stable storage before being renamed into place.
func (t *T) Save(path string) error {
	f, err := os.CreateTemp(filepath.Dir(path), "."+filepath.Base(path)+".tmp-*")
	if err != nil {
		return err
	}
	tmp := f.Name()
	if err := t.writeSynced(f); err != nil {
		_ = f.Close()
		_ = os.Remove(tmp)
		return err
	}
	if err := f.Close(); err != nil {
		_ = os.Remove(tmp)
		return err
	}
	if err := os.Rename(tmp, path); err != nil {
		_ = os.Remove(tmp)
		return err
	}
	return nil
}

func (t *T) writeSynced(f *os.File) error {
	// os.CreateTemp uses mode 0600, which is unexpectedly restrictive for a
	// shared reference index.
	if err := f.Chmod(0o644); err != nil { // #nosec G302 -- index files are not secret
		return err
	}
	if _, err := t.WriteTo(f); err != nil {
		return err
	}
	return f.Sync()
}

// Open reads an index from path.
func Open(path string) (*T, error) {
	f, err := os.Open(path) // #nosec G304 -- user-supplied index path
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	return Read(f)
}
