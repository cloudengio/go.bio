// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

//go:build linux

package multiset

import (
	"os"

	"golang.org/x/sys/unix"
)

func adviseSequential(f *os.File) {
	_ = unix.Fadvise(int(f.Fd()), 0, 0, unix.POSIX_FADV_SEQUENTIAL)
}

func adviseDontNeed(f *os.File, offset, length int64) {
	if length > 0 {
		_ = unix.Fadvise(int(f.Fd()), offset, length, unix.POSIX_FADV_DONTNEED)
	}
}
