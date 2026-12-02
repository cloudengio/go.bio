// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"fmt"
	"os"
	"path/filepath"
	"runtime"
	"sync"
	"weak"

	"cloudeng.io/bio/formats/internal/filterutil"
	"cloudeng.io/cmdutil/boolexpr"
)

type cacheKey struct {
	path    string
	size    int64
	modTime int64
}

type cacheCleanupArg struct {
	key cacheKey
	wp  weak.Pointer[T]
}

var (
	indexCacheMu sync.Mutex
	indexCache   = make(map[cacheKey]weak.Pointer[T])
)

// OpenCached loads the index at path, sharing the in-memory *T across callers
// (such as multiple operands in the same boolexpr) via weak pointers until GC.
func OpenCached(path string) (*T, error) {
	abs, err := filepath.Abs(path)
	if err != nil {
		abs = path
	}
	// Open the file before taking the cache key from it, so that the key
	// describes the contents read even if path is replaced concurrently.
	f, err := os.Open(abs) // #nosec G304 -- user-supplied index path
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	info, err := f.Stat()
	if err != nil {
		return nil, err
	}
	key := cacheKey{
		path:    abs,
		size:    info.Size(),
		modTime: info.ModTime().UnixNano(),
	}

	indexCacheMu.Lock()
	if wp, ok := indexCache[key]; ok {
		if idx := wp.Value(); idx != nil {
			indexCacheMu.Unlock()
			return idx, nil
		}
		delete(indexCache, key)
	}
	indexCacheMu.Unlock()

	idx, err := Read(f)
	if err != nil {
		return nil, err
	}

	indexCacheMu.Lock()
	// Re-check in case another goroutine finished concurrently.
	if wp, ok := indexCache[key]; ok {
		if existing := wp.Value(); existing != nil {
			indexCacheMu.Unlock()
			return existing, nil
		}
	}
	wp := weak.Make(idx)
	indexCache[key] = wp
	indexCacheMu.Unlock()
	runtime.AddCleanup(idx, func(arg cacheCleanupArg) {
		indexCacheMu.Lock()
		if cur, ok := indexCache[arg.key]; ok && cur == arg.wp {
			delete(indexCache, arg.key)
		}
		indexCacheMu.Unlock()
	}, cacheCleanupArg{key: key, wp: wp})
	return idx, nil
}

// ClearCache clears the weak-pointer cache used by [OpenCached].
func ClearCache() {
	indexCacheMu.Lock()
	clear(indexCache)
	indexCacheMu.Unlock()
}

type idOperand[R any] struct {
	filterutil.BaseOperand[R]
	field func(*R) string
	idx   *T
}

// NewIDOperand returns a [boolexpr.Parser] factory for an operand of the form
// <name>=<index-path> that returns true when field(rec) exists as a sequence
// ID in the FASTA index at <index-path>.
func NewIDOperand[R any](desc string, field func(*R) string) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return idOperand[R]{
			BaseOperand: filterutil.BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  operandDoc(name, desc, ""),
			},
			field: field,
		}
	}
}

func operandDoc(name, desc, suffix string) string {
	return name + "=<index> matches records whose " + desc + " exists in the FASTA index" + suffix
}

func seqOperandDoc(name, desc string, rc bool) string {
	if rc {
		return operandDoc(name, desc, " (including reverse complement)")
	}
	return operandDoc(name, desc, "")
}

// NewIDOperandWithIndex returns a [boolexpr.Operand] bound directly to an
// already-loaded index *T for use in programmatic [boolexpr.New] expressions.
func NewIDOperandWithIndex[R any](name, desc string, idx *T, field func(*R) string) boolexpr.Operand {
	return idOperand[R]{
		BaseOperand: filterutil.BaseOperand[R]{
			Name: name,
			Val:  "<in-memory>",
			Doc:  operandDoc(name, desc, ""),
		},
		field: field,
		idx:   idx,
	}
}

func openOperandIndex(name, val string, idx *T) (*T, error) {
	if idx != nil {
		return idx, nil
	}
	if val == "" {
		return nil, fmt.Errorf("%s: empty index path", name)
	}
	loaded, err := OpenCached(val)
	if err != nil {
		return nil, fmt.Errorf("%s: %w", name, err)
	}
	return loaded, nil
}

func (op idOperand[R]) Prepare() (boolexpr.Operand, error) {
	idx, err := openOperandIndex(op.Name, op.Val, op.idx)
	if err != nil {
		return nil, err
	}
	op.idx = idx
	return op, nil
}

func (op idOperand[R]) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[R](v)
	if !ok || op.idx == nil {
		return false
	}
	return op.idx.HasID(op.field(rec))
}

type seqOperand[R any] struct {
	filterutil.BaseOperand[R]
	field func(*R) []byte
	rc    bool
	idx   *T
}

// NewSeqOperand returns a [boolexpr.Parser] factory for an operand of the form
// <name>=<index-path> that returns true when field(rec) exists in the FASTA
// index at <index-path> (checking reverse complement as well when rc is true).
func NewSeqOperand[R any](desc string, field func(*R) []byte, rc bool) func(name, val string) boolexpr.Operand {
	return func(name, val string) boolexpr.Operand {
		return seqOperand[R]{
			BaseOperand: filterutil.BaseOperand[R]{
				Name: name,
				Val:  val,
				Doc:  seqOperandDoc(name, desc, rc),
			},
			field: field,
			rc:    rc,
		}
	}
}

// NewSeqOperandWithIndex returns a [boolexpr.Operand] bound directly to an
// already-loaded index *T for use in programmatic [boolexpr.New] expressions.
func NewSeqOperandWithIndex[R any](name, desc string, idx *T, field func(*R) []byte, rc bool) boolexpr.Operand {
	return seqOperand[R]{
		BaseOperand: filterutil.BaseOperand[R]{
			Name: name,
			Val:  "<in-memory>",
			Doc:  seqOperandDoc(name, desc, rc),
		},
		field: field,
		rc:    rc,
		idx:   idx,
	}
}

func (op seqOperand[R]) Prepare() (boolexpr.Operand, error) {
	idx, err := openOperandIndex(op.Name, op.Val, op.idx)
	if err != nil {
		return nil, err
	}
	if idx.Mode() == ModeIDOnly {
		return nil, fmt.Errorf("%s: index %s has no sequence data (it was built in %q mode)", op.Name, op.Val, ModeIDOnly)
	}
	op.idx = idx
	return op, nil
}

func (op seqOperand[R]) Eval(v any) bool {
	rec, ok := filterutil.ExtractRecord[R](v)
	if !ok || op.idx == nil {
		return false
	}
	seq := op.field(rec)
	if op.rc {
		return op.idx.ContainsRC(seq)
	}
	return op.idx.Contains(seq)
}
