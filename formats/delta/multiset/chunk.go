// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package multiset

import (
	"bytes"
	"context"
	"errors"
	"fmt"
	"io"
	"os"
	"sync/atomic"

	"cloudeng.io/bio/formats/delta"
)

const (
	// DefaultChunkSize is the default byte-range chunk size (64 MiB) used to
	// split large .delta files across worker goroutines.
	DefaultChunkSize = 64 << 20
	// DefaultReadBufferSize is the default per-worker pread buffer size (4 MiB).
	DefaultReadBufferSize = 4 << 20
	maxHeaderBytes        = 64 * 1024
)

type inputFile struct {
	path   string
	file   *os.File
	size   int64
	prog   delta.Program
	hdrEnd int64
}

func openInputFiles(paths []string) ([]inputFile, delta.Program, error) {
	if len(paths) == 0 {
		return nil, "", errors.New("multiset: at least one input .delta file is required")
	}
	files := make([]inputFile, 0, len(paths))
	var prog delta.Program
	for _, p := range paths {
		f, err := os.Open(p) // #nosec G304 -- user-supplied .delta path
		if err != nil {
			closeInputFiles(files)
			return nil, "", err
		}
		adviseSequential(f)
		info, err := f.Stat()
		if err != nil {
			_ = f.Close()
			closeInputFiles(files)
			return nil, "", err
		}
		pType, hdrEnd, err := parseDeltaPrologue(f, info.Size())
		if err != nil {
			_ = f.Close()
			closeInputFiles(files)
			return nil, "", fmt.Errorf("%s: %w", p, err)
		}
		if prog == "" {
			prog = pType
		} else if prog != pType {
			_ = f.Close()
			closeInputFiles(files)
			return nil, "", fmt.Errorf("%s: program %s does not match earlier input %s", p, pType, prog)
		}
		files = append(files, inputFile{
			path:   p,
			file:   f,
			size:   info.Size(),
			prog:   pType,
			hdrEnd: hdrEnd,
		})
	}
	return files, prog, nil
}

func closeInputFiles(files []inputFile) {
	for _, inf := range files {
		if inf.file != nil {
			_ = inf.file.Close()
		}
	}
}

func parseDeltaPrologue(ra io.ReaderAt, size int64) (delta.Program, int64, error) {
	if size == 0 {
		return "", 0, fmt.Errorf("%w: empty file", delta.ErrInvalidHeader)
	}
	n := int(min(size, maxHeaderBytes))
	buf := make([]byte, n)
	if _, err := readAtFull(ra, buf, 0); err != nil && !errors.Is(err, io.EOF) {
		return "", 0, err
	}
	nl1 := bytes.IndexByte(buf, '\n')
	if nl1 < 0 {
		return "", 0, fmt.Errorf("%w: missing line 1 newline", delta.ErrInvalidHeader)
	}
	line1 := bytes.TrimSuffix(buf[:nl1], []byte{'\r'})
	if len(line1) == 0 || line1[0] == '>' || len(bytes.Fields(line1)) != 2 {
		return "", 0, fmt.Errorf("%w: expected 2 file paths on line 1", delta.ErrInvalidHeader)
	}
	rest := buf[nl1+1:]
	nl2 := bytes.IndexByte(rest, '\n')
	var line2 []byte
	var hdrEnd int64
	if nl2 < 0 {
		if int64(n) < size {
			return "", 0, fmt.Errorf("%w: header exceeds %d bytes", delta.ErrInvalidHeader, maxHeaderBytes)
		}
		line2 = rest
		hdrEnd = size
	} else {
		line2 = rest[:nl2]
		hdrEnd = int64(nl1 + 1 + nl2 + 1)
	}
	prog := delta.Program(bytes.TrimSpace(line2))
	if prog != delta.ProgramNUCMER && prog != delta.ProgramPROMER {
		return "", 0, fmt.Errorf("%w: expected NUCMER or PROMER on line 2, got %q", delta.ErrInvalidHeader, prog)
	}
	return prog, hdrEnd, nil
}

func readAtFull(ra io.ReaderAt, dst []byte, off int64) (int, error) {
	total := 0
	for total < len(dst) {
		n, err := ra.ReadAt(dst[total:], off+int64(total))
		total += n
		if err != nil {
			return total, err
		}
		if n == 0 {
			return total, io.EOF
		}
	}
	return total, nil
}

type chunkTask struct {
	fileIdx int
	start   int64
	end     int64
}

func buildChunkTasks(files []inputFile, chunkSize int64) []chunkTask {
	var tasks []chunkTask
	for idx, inf := range files {
		if inf.hdrEnd >= inf.size {
			continue
		}
		for start := inf.hdrEnd; start < inf.size; start += chunkSize {
			end := min(start+chunkSize, inf.size)
			tasks = append(tasks, chunkTask{fileIdx: idx, start: start, end: end})
		}
	}
	return tasks
}

type rangeReader struct {
	ra        io.ReaderAt
	size      int64
	buf       []byte
	bufOff    int64
	bufLen    int
	bytesRead *atomic.Int64
}

func newRangeReader(ra io.ReaderAt, size, bufSize int64, bytesRead *atomic.Int64) *rangeReader {
	return &rangeReader{
		ra:        ra,
		size:      size,
		buf:       make([]byte, max(bufSize, 64)),
		bytesRead: bytesRead,
	}
}

func (rr *rangeReader) fillAt(off int64) error {
	toRead := min(int64(len(rr.buf)), rr.size-off)
	if toRead <= 0 {
		rr.bufOff = off
		rr.bufLen = 0
		return io.EOF
	}
	n, err := readAtFull(rr.ra, rr.buf[:toRead], off)
	rr.bufOff = off
	rr.bufLen = n
	if rr.bytesRead != nil && n > 0 {
		rr.bytesRead.Add(int64(n))
	}
	if n > 0 && errors.Is(err, io.EOF) {
		return nil
	}
	return err
}

func (rr *rangeReader) sliceFrom(off int64) ([]byte, error) {
	if off >= rr.size {
		return nil, io.EOF
	}
	if off < rr.bufOff || off >= rr.bufOff+int64(rr.bufLen) {
		if err := rr.fillAt(off); err != nil {
			return nil, err
		}
		if rr.bufLen == 0 {
			return nil, io.EOF
		}
	}
	return rr.buf[off-rr.bufOff : rr.bufLen], nil
}

func (rr *rangeReader) byteAt(off int64) (byte, error) {
	s, err := rr.sliceFrom(off)
	if err != nil {
		return 0, err
	}
	return s[0], nil
}

// findFirstRecord finds the offset >= start of the first '>' starting a line,
// stopping if no record begins before end.
func (rr *rangeReader) findFirstRecord(hdrEnd, start, end int64) (int64, bool, error) {
	if start == hdrEnd {
		b, err := rr.byteAt(hdrEnd)
		if err != nil {
			if errors.Is(err, io.EOF) {
				return 0, false, nil
			}
			return 0, false, err
		}
		if b != '>' {
			return 0, false, fmt.Errorf("byte %d: %w: expected '>' after file header, got %q", hdrEnd, errInvalidRecord, b)
		}
		return hdrEnd, true, nil
	}

	// Scan from start-1 so a '>' at start preceded by '\n' at start-1 is found.
	cur := start - 1
	prevNL := false
	for cur < end && cur < rr.size {
		win, err := rr.sliceFrom(cur)
		if err != nil {
			if errors.Is(err, io.EOF) {
				return 0, false, nil
			}
			return 0, false, err
		}
		if prevNL && win[0] == '>' {
			if cur < end {
				return cur, true, nil
			}
			return 0, false, nil
		}
		if idx := bytes.Index(win, []byte("\n>")); idx >= 0 {
			recOff := cur + int64(idx) + 1
			if recOff < end {
				return recOff, true, nil
			}
			return 0, false, nil
		}
		prevNL = win[len(win)-1] == '\n'
		cur += int64(len(win))
	}
	return 0, false, nil
}

// readRecord reads a complete '>' record starting at pos through the newline
// immediately preceding the next '>' (or EOF).
func (rr *rangeReader) readRecord(pos int64, dst []byte) ([]byte, int64, error) {
	win, err := rr.sliceFrom(pos)
	if err != nil {
		return nil, pos, err
	}
	if win[0] != '>' {
		return nil, pos, fmt.Errorf("byte %d: %w: expected '>'", pos, errInvalidRecord)
	}
	dst = append(dst, '>')
	cur := pos + 1
	for cur < rr.size {
		win, err = rr.sliceFrom(cur)
		if err != nil {
			if errors.Is(err, io.EOF) {
				return dst, rr.size, nil
			}
			return nil, cur, err
		}
		nl := bytes.IndexByte(win, '\n')
		if nl < 0 {
			dst = append(dst, win...)
			cur += int64(len(win))
			continue
		}
		dst = append(dst, win[:nl+1]...)
		cur += int64(nl) + 1
		if cur >= rr.size {
			return dst, rr.size, nil
		}
		nextB, err := rr.byteAt(cur)
		if err != nil {
			if errors.Is(err, io.EOF) {
				return dst, rr.size, nil
			}
			return nil, cur, err
		}
		if nextB == '>' {
			return dst, cur, nil
		}
	}
	return dst, rr.size, nil
}

func scanChunk(ctx context.Context, inf inputFile, start, end, readBufSize int64, bytesRead *atomic.Int64, fn func([]byte) error) error {
	rr := newRangeReader(inf.file, inf.size, readBufSize, bytesRead)
	pos, ok, err := rr.findFirstRecord(inf.hdrEnd, start, end)
	if err != nil || !ok {
		return err
	}
	recBuf := make([]byte, 0, 64*1024)
	for pos < end && pos < inf.size {
		if err := ctx.Err(); err != nil {
			return err
		}
		rec, nextPos, err := rr.readRecord(pos, recBuf[:0])
		if err != nil {
			return err
		}
		if err := fn(rec); err != nil {
			return err
		}
		recBuf = rec[:0]
		pos = nextPos
	}
	return nil
}
