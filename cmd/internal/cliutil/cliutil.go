// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package cliutil provides shared I/O, gzip detection, atomic output, and
// signal-handling helpers for cmd/paf and cmd/ani.
package cliutil

import (
	"bufio"
	"compress/gzip"
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"io/fs"
	"os"
	"os/signal"
	"path/filepath"
	"strings"
	"syscall"

	"cloudeng.io/cmdutil/subcmd"
)

// Main runs the CLI built by createCLI with signal handling and exit codes:
// 0 on success or --help, 130 on SIGINT/SIGTERM, and 1 on error.
func Main(cmdName string, create func(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML) {
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	cli := create(os.Stdin, os.Stdout, os.Stderr)
	err := cli.Dispatch(ctx)
	interrupted := ctx.Err() != nil
	stop()
	if err == nil || errors.Is(err, flag.ErrHelp) {
		return
	}
	if interrupted || errors.Is(err, context.Canceled) {
		os.Exit(130)
	}
	fmt.Fprintln(os.Stderr, ErrorMessage(cmdName, err))
	os.Exit(1)
}

// ErrorMessage prefixes err with cmdName unless it already carries that prefix.
func ErrorMessage(cmdName string, err error) string {
	msg := err.Error()
	prefix := cmdName + ": "
	if strings.HasPrefix(msg, prefix) {
		return msg
	}
	return prefix + msg
}

// InputPath returns the input file named by args, or "" for stdin.
func InputPath(args []string) string {
	if len(args) == 0 || args[0] == "-" {
		return ""
	}
	return args[0]
}

// IsStdio reports whether path refers to stdin or stdout.
func IsStdio(path string) bool {
	return path == "" || path == "-"
}

// WithIO opens the input named by args (stdin if none) and the output named
// by outPath (defaultOut if empty), calls fn and then closes both. Gzip input
// is detected from its magic number. A file output is written to a temporary
// file that is renamed into place only if fn succeeds, so that a failure
// never leaves a partial or truncated output.
func WithIO(defaultIn io.Reader, defaultOut io.Writer, args []string, outPath string, fn func(in io.Reader, out io.Writer) error) (err error) {
	inPath := InputPath(args)
	if err := CheckDistinct(inPath, outPath); err != nil {
		return err
	}
	in, closeIn, err := OpenInput(defaultIn, inPath)
	if err != nil {
		return err
	}
	defer func() { err = errors.Join(err, closeIn()) }()

	if IsStdio(outPath) {
		return fn(in, defaultOut)
	}
	out, commit, err := CreateOutput(outPath)
	if err != nil {
		return err
	}
	err = fn(in, out)
	return commit(err)
}

// CheckDistinct returns an error if outPath names the same file as inPath.
func CheckDistinct(inPath, outPath string) error {
	if inPath == "" || IsStdio(outPath) {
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

// OpenInput opens path (or defaultIn when path == "") and transparently wraps
// gzip-compressed streams detected via magic bytes.
func OpenInput(defaultIn io.Reader, path string) (io.Reader, func() error, error) {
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

// CreateOutput opens a temporary file in the same directory as path and
// returns a commit callback that renames it into place on nil error.
func CreateOutput(path string) (io.Writer, func(error) error, error) {
	dir := filepath.Dir(path)
	f, err := os.CreateTemp(dir, "."+filepath.Base(path)+".tmp-*")
	if err != nil {
		return nil, nil, err
	}
	tmpPath := f.Name()
	if info, err := os.Stat(path); err == nil && info.Mode().IsRegular() {
		_ = f.Chmod(info.Mode().Perm())
	} else {
		_ = f.Chmod(fs.FileMode(0o666) &^ umask())
	}
	commit := func(fnErr error) error {
		if fnErr != nil {
			_ = f.Close()
			_ = os.Remove(tmpPath)
			return fnErr
		}
		if err := f.Close(); err != nil {
			_ = os.Remove(tmpPath)
			return err
		}
		if err := os.Rename(tmpPath, path); err != nil {
			_ = os.Remove(tmpPath)
			return err
		}
		return nil
	}
	return f, commit, nil
}
