// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

// Package cliutil provides shared I/O, gzip detection, atomic output,
// signal-handling, filtering and output-format helpers for cmd/paf and
// cmd/ani.
package cliutil

import (
	"bufio"
	"compress/gzip"
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"io/fs"
	"math/rand/v2"
	"os"
	"os/signal"
	"path/filepath"
	"strings"
	"syscall"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/cmdutil/boolexpr"
	"cloudeng.io/cmdutil/subcmd"
)

// Main runs the CLI built by createCLI with signal handling and exit codes:
// 0 on success or --help, 130 on SIGINT/SIGTERM, the requested code for an
// [*ExitError], and 1 on any other error.
func Main(cmdName string, create func(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML) {
	MainWithErrorCode(cmdName, create, nil)
}

// ExitError requests a specific process exit code from [Main]. If Err is nil
// no message is printed, which suits outcomes such as "inputs differ" that
// are reported on stdout rather than being failures.
type ExitError struct {
	Code int
	Err  error
}

func (e *ExitError) Error() string {
	if e.Err == nil {
		return fmt.Sprintf("exit status %d", e.Code)
	}
	return e.Err.Error()
}

func (e *ExitError) Unwrap() error { return e.Err }

// MainWithErrorCode is like [Main], except that errorCode, if non-nil, chooses
// the exit code for errors (including flag-parsing errors) that are not an
// [*ExitError], given the command-line arguments that follow the program
// name. This lets a subcommand with its own exit-code contract, such as
// 0=match, 1=differ, 2=error, report usage errors consistently.
func MainWithErrorCode(cmdName string, create func(in io.Reader, out, errOut io.Writer) *subcmd.CommandSetYAML, errorCode func(args []string) int) {
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	cli := create(os.Stdin, os.Stdout, os.Stderr)
	err := cli.Dispatch(ctx)
	interrupted := ctx.Err() != nil
	stop()
	os.Exit(exitCode(os.Stderr, cmdName, err, interrupted, os.Args[1:], errorCode))
}

// exitCode reports err on errOut, if appropriate, and returns the process
// exit code for it.
func exitCode(errOut io.Writer, cmdName string, err error, interrupted bool, args []string, errorCode func([]string) int) int {
	if err == nil || errors.Is(err, flag.ErrHelp) {
		return 0
	}
	if interrupted || errors.Is(err, context.Canceled) {
		return 130
	}
	if ee, ok := errors.AsType[*ExitError](err); ok {
		if ee.Err != nil {
			fmt.Fprintln(errOut, ErrorMessage(cmdName, ee.Err))
		}
		return ee.Code
	}
	fmt.Fprintln(errOut, ErrorMessage(cmdName, err))
	if errorCode != nil {
		return errorCode(args)
	}
	return 1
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
// gzip-compressed streams detected via magic bytes. For owned regular files it
// uses [stream.NewReader] to overlap I/O, gzip decompression, and downstream
// parsing; caller-owned inputs (defaultIn) and non-regular files are not
// prefetched because a stalled producer cannot safely be interrupted on early
// close.
func OpenInput(defaultIn io.Reader, path string) (io.Reader, func() error, error) {
	if path == "" {
		return openInputStream(defaultIn, path, nil, false)
	}
	f, err := os.Open(path) // #nosec G304 -- CLI input file path
	if err != nil {
		return nil, nil, err
	}
	info, err := f.Stat()
	if err != nil {
		_ = f.Close()
		return nil, nil, err
	}
	return openInputStream(f, path, f.Close, info.Mode().IsRegular())
}

func openInputStream(r io.Reader, path string, ownedClose func() error, prefetch bool) (io.Reader, func() error, error) {
	closeFn := ownedClose
	if closeFn == nil {
		closeFn = func() error { return nil }
	}
	br := bufio.NewReader(r)
	if magic, err := br.Peek(2); err != nil || magic[0] != 0x1f || magic[1] != 0x8b {
		return br, closeFn, nil
	}
	if !prefetch || ownedClose == nil {
		gz, err := gzip.NewReader(br)
		if err != nil {
			_ = closeFn()
			return nil, nil, fmt.Errorf("%s: %w", displayName(path), err)
		}
		return gz, func() error { return errors.Join(gz.Close(), closeFn()) }, nil
	}
	src := stream.NewReader(br)
	gz, err := gzip.NewReader(src)
	if err != nil {
		// Unblock any stalled read on the owned source before waiting for src's
		// prefetch worker to exit.
		_ = ownedClose()
		_ = src.Close()
		return nil, nil, fmt.Errorf("%s: %w", displayName(path), err)
	}
	rd := stream.NewReader(gz)
	return rd, func() error {
		// Close the owned source first so blocked reads inside src/rd unblock
		// before waiting for the prefetch workers. Close rd before src so src
		// is never closed concurrently with rd's worker reading from gz -> src.
		closeErr := ownedClose()
		rdErr := rd.Close()
		gzErr := gz.Close()
		if errors.Is(gzErr, fs.ErrClosed) {
			gzErr = nil
		}
		srcErr := src.Close()
		return errors.Join(closeErr, rdErr, gzErr, srcErr)
	}, nil
}

func displayName(path string) string {
	if path == "" {
		return "stdin"
	}
	return path
}

// CreateOutput returns a writer for path and a commit callback that must be
// called with the error, if any, from writing the output.
//
// For a regular file, or a path that does not exist, the output is written
// to a temporary file in the same directory that commit renames into place
// only on a nil error, so that a failure never leaves a partial or truncated
// output. The temporary file is created with mode 0666, which the operating
// system restricts with the process umask, or with the mode of the file
// being replaced. If path is a symbolic link, the file it refers to is
// replaced, not the link. Any other existing file, such as a named pipe,
// and any existing path under /dev, such as /dev/stdout, is opened and
// written directly.
func CreateOutput(path string) (io.Writer, func(error) error, error) {
	info, statErr := os.Stat(path) // follows symbolic links
	if statErr == nil && (!info.Mode().IsRegular() || strings.HasPrefix(filepath.ToSlash(path), "/dev/")) {
		f, err := os.OpenFile(path, os.O_WRONLY, 0) // #nosec G304 -- CLI output path
		if err != nil {
			return nil, nil, err
		}
		return f, func(fnErr error) error { return errors.Join(fnErr, f.Close()) }, nil
	}
	target, perm, preserve := path, fs.FileMode(0o666), false
	if statErr == nil {
		resolved, err := filepath.EvalSymlinks(path)
		if err != nil {
			return nil, nil, err
		}
		target, perm, preserve = resolved, info.Mode().Perm(), true
	}
	f, err := createTemp(target, perm, preserve)
	if err != nil {
		return nil, nil, err
	}
	tmpPath := f.Name()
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
		if err := os.Rename(tmpPath, target); err != nil {
			_ = os.Remove(tmpPath)
			return err
		}
		return nil
	}
	return f, commit, nil
}

// createTemp creates a new, uniquely named file alongside path. A newly
// created file's mode is perm restricted by the umask; when preserve is set,
// as when replacing an existing file, its mode is then set to exactly perm.
func createTemp(path string, perm fs.FileMode, preserve bool) (*os.File, error) {
	dir, base := filepath.Split(path)
	for range 100 {
		name := filepath.Join(dir, fmt.Sprintf(".%s.tmp-%d", base, rand.Uint32())) // #nosec G404 -- not security sensitive
		f, err := os.OpenFile(name, os.O_RDWR|os.O_CREATE|os.O_EXCL, perm)         // #nosec G304 -- CLI output path
		if errors.Is(err, fs.ErrExist) {
			continue
		}
		if err != nil {
			return nil, err
		}
		if preserve {
			if err := f.Chmod(perm); err != nil {
				_ = f.Close()
				_ = os.Remove(name)
				return nil, err
			}
		}
		return f, nil
	}
	return nil, fmt.Errorf("%s: failed to create a unique temporary file", path)
}

// OutputFormat selects how a command writes its results; it is intended for
// use with flags.Enum.
type OutputFormat string

const (
	// OutputText selects human-readable text output.
	OutputText OutputFormat = "text"
	// OutputJSON selects indented JSON output.
	OutputJSON OutputFormat = "json"
)

// EnumValues implements flags.Enum.
func (OutputFormat) EnumValues() map[string]OutputFormat {
	return map[string]OutputFormat{
		string(OutputText): OutputText,
		string(OutputJSON): OutputJSON,
	}
}

// WriteJSON writes v to out as indented JSON.
func WriteJSON(out io.Writer, v any) error {
	enc := json.NewEncoder(out)
	enc.SetIndent("", "  ")
	return enc.Encode(v)
}

// ListOperands writes the documentation for each of p's operands to out, one
// per line.
func ListOperands(out io.Writer, p *boolexpr.Parser) error {
	for _, op := range p.ListOperands() {
		if _, err := fmt.Fprintln(out, op.Document()); err != nil {
			return err
		}
	}
	return nil
}

// Filter writes the records of type R that match an expression.
type Filter[R any] struct {
	// Expr is the expression that records must match.
	Expr boolexpr.T
	// CountOnly writes only the number of matching records.
	CountOnly bool
	// AppendRecord appends the output form of rec, without a trailing
	// newline, to b.
	AppendRecord func(b []byte, rec *R) []byte
	// AppendRecordErr, if non-nil, is used in preference to AppendRecord
	// and may return an error to abort filtering.
	AppendRecordErr func(b []byte, rec *R) ([]byte, error)
	// Header, if not nil, is called once, after the first record has been
	// scanned or the input has been exhausted, and its result is written
	// before any records.
	Header func() []byte
}

// Run scans sc and writes the matching records, or their count, to out. It
// returns the scanner's error in preference to any write error.
func (f Filter[R]) Run(ctx context.Context, sc *stream.Scanner[R], out io.Writer) error {
	matched, err := f.write(ctx, sc, out)
	if scErr := sc.Err(); scErr != nil {
		return scErr
	}
	if err != nil {
		return err
	}
	if f.CountOnly {
		_, err = fmt.Fprintf(out, "%d\n", matched)
	}
	return err
}

func (f Filter[R]) write(ctx context.Context, sc *stream.Scanner[R], out io.Writer) (int64, error) {
	var bw *bufio.Writer
	var buf []byte
	if !f.CountOnly {
		bw = bufio.NewWriterSize(out, 64*1024)
		buf = make([]byte, 0, 512)
	}
	headerDone := f.CountOnly || f.Header == nil
	writeHeader := func() error {
		headerDone = true
		_, err := bw.Write(f.Header())
		return err
	}

	var matched int64
	// rec is declared outside the loop so that passing &rec to Eval
	// allocates once rather than once per record.
	var rec R
	for sc.Scan(ctx) {
		if !headerDone {
			if err := writeHeader(); err != nil {
				return matched, err
			}
		}
		rec = sc.Data()
		if !f.Expr.Eval(&rec) {
			continue
		}
		matched++
		if f.CountOnly {
			continue
		}
		if f.AppendRecordErr != nil {
			var err error
			buf, err = f.AppendRecordErr(buf[:0], &rec)
			if err != nil {
				return matched, err
			}
		} else {
			buf = f.AppendRecord(buf[:0], &rec)
		}
		buf = append(buf, '\n')
		if _, err := bw.Write(buf); err != nil {
			return matched, err
		}
	}
	if bw == nil {
		return matched, nil
	}
	if !headerDone && sc.Err() == nil {
		if err := writeHeader(); err != nil {
			return matched, err
		}
	}
	return matched, bw.Flush()
}
