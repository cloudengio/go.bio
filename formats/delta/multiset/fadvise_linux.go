// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

//go:build linux

package multiset

import (
	"os"

	"golang.org/x/sys/unix"
)

// adviseSequential enables aggressive readahead: although several workers
// read the file concurrently, each reads its own chunk sequentially.
func adviseSequential(f *os.File) {
	_ = unix.Fadvise(int(f.Fd()), 0, 0, unix.POSIX_FADV_SEQUENTIAL)
}

// adviseDontNeed drops a scanned chunk from the page cache so that very large
// inputs do not evict other data; it is skipped when Pass 2 will re-read the
// files.
func adviseDontNeed(f *os.File, offset, length int64) {
	if length > 0 {
		_ = unix.Fadvise(int(f.Fd()), offset, length, unix.POSIX_FADV_DONTNEED)
	}
}
