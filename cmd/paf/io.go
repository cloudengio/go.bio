// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"os"
	"path/filepath"
)

// inputPath returns the input file named by args, or "" for stdin.
func inputPath(args []string) string {
	if len(args) == 0 || args[0] == "-" {
		return ""
	}
	return args[0]
}

// isStdio reports whether path refers to stdin or stdout.
func isStdio(path string) bool {
	return path == "" || path == "-"
}

// withIO opens the input named by args (stdin if none) and the output named
// by outPath (defaultOut if empty), calls fn and then closes both. Gzip input
// is detected from its magic number. A file output is written to a temporary
// file that is renamed into place only if fn succeeds, so that a failure
// never leaves a partial or truncated output.
func withIO(defaultIn io.Reader, defaultOut io.Writer, args []string, outPath string, fn func(in io.Reader, out io.Writer) error) (err error) {
	inPath := inputPath(args)
	if err := checkDistinct(inPath, outPath); err != nil {
		return err
	}
	in, closeIn, err := openInput(defaultIn, inPath)
	if err != nil {
		return err
	}
	defer func() { err = errors.Join(err, closeIn()) }()

	if isStdio(outPath) {
		return fn(in, defaultOut)
	}
	out, commit, err := createOutput(outPath)
	if err != nil {
		return err
	}
	err = fn(in, out)
	return commit(err)
}

// checkDistinct returns an error if outPath names the same file as inPath,
// since writing the output would otherwise destroy the input.
func checkDistinct(inPath, outPath string) error {
	if inPath == "" || isStdio(outPath) {
		return nil
	}
	oi, err := os.Stat(outPath)
	if err != nil {
		return nil //nolint:nilerr // the output does not exist yet.
	}
	ii, err := os.Stat(inPath)
	if err != nil {
		return nil //nolint:nilerr // reported when the input is opened.
	}
	if os.SameFile(ii, oi) {
		return fmt.Errorf("output %q is the same file as the input %q", outPath, inPath)
	}
	return nil
}

func openInput(defaultIn io.Reader, path string) (io.Reader, func() error, error) {
	r := defaultIn
	closeFn := func() error { return nil }
	if path != "" {
		f, err := os.Open(path) // #nosec G304 -- CLI input file path
		if err != nil {
			return nil, nil, err
		}
		r, closeFn = f, f.Close
	}
	br := bufio.NewReader(r)
	if magic, err := br.Peek(2); err != nil || magic[0] != 0x1f || magic[1] != 0x8b {
		return br, closeFn, nil
	}
	gz, err := gzip.NewReader(br)
	if err != nil {
		_ = closeFn()
		return nil, nil, fmt.Errorf("%s: %w", displayName(path), err)
	}
	return gz, func() error { return errors.Join(gz.Close(), closeFn()) }, nil
}

func displayName(path string) string {
	if path == "" {
		return "stdin"
	}
	return path
}

// createOutput creates a temporary file alongside path. The returned commit
// function must be called with the result of writing the output: on success
// it closes the file and renames it to path, otherwise it removes it.
func createOutput(path string) (io.Writer, func(error) error, error) {
	mode := fs.FileMode(0o644)
	if fi, err := os.Stat(path); err == nil {
		mode = fi.Mode().Perm()
	}
	f, err := os.CreateTemp(filepath.Dir(path), "."+filepath.Base(path)+".*.tmp")
	if err != nil {
		return nil, nil, err
	}
	commit := func(werr error) error {
		err := errors.Join(werr, f.Chmod(mode), f.Close())
		if err == nil {
			err = os.Rename(f.Name(), path)
		}
		if err != nil {
			_ = os.Remove(f.Name())
		}
		return err
	}
	return f, commit, nil
}
