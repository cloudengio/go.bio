// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package cliutil_test

import (
	"bytes"
	"compress/gzip"
	"context"
	"errors"
	"io"
	"os"
	"path/filepath"
	"reflect"
	"runtime"
	"strconv"
	"strings"
	"testing"
	"time"

	"cloudeng.io/algo/container/stream"
	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/cmdutil/boolexpr"
)

func TestErrorMessageAndPaths(t *testing.T) {
	if got := cliutil.ErrorMessage("ani", errors.New("boom")); got != "ani: boom" {
		t.Errorf("got %q", got)
	}
	if got := cliutil.ErrorMessage("ani", errors.New("ani: boom")); got != "ani: boom" {
		t.Errorf("got %q", got)
	}
	if cliutil.InputPath(nil) != "" || cliutil.InputPath([]string{"-"}) != "" || cliutil.InputPath([]string{"f"}) != "f" {
		t.Error("InputPath")
	}
	if !cliutil.IsStdio("") || !cliutil.IsStdio("-") || cliutil.IsStdio("f") {
		t.Error("IsStdio")
	}
}

func TestCheckDistinct(t *testing.T) {
	dir := t.TempDir()
	a := filepath.Join(dir, "a")
	b := filepath.Join(dir, "b")
	for _, p := range []string{a, b} {
		if err := os.WriteFile(p, nil, 0o600); err != nil {
			t.Fatal(err)
		}
	}
	link := filepath.Join(dir, "link")
	if err := os.Symlink(a, link); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		in, out string
		wantErr bool
	}{
		{"", a, false},
		{a, "", false},
		{a, "-", false},
		{a, b, false},
		{a, filepath.Join(dir, "new"), false},
		{filepath.Join(dir, "missing"), a, false},
		{a, a, true},
		{a, link, true},
	} {
		if err := cliutil.CheckDistinct(tc.in, tc.out); (err != nil) != tc.wantErr {
			t.Errorf("CheckDistinct(%q, %q) = %v", tc.in, tc.out, err)
		}
	}
}

func gzipData(t *testing.T, s string) []byte {
	t.Helper()
	var buf bytes.Buffer
	gw := gzip.NewWriter(&buf)
	if _, err := gw.Write([]byte(s)); err != nil {
		t.Fatal(err)
	}
	if err := gw.Close(); err != nil {
		t.Fatal(err)
	}
	return buf.Bytes()
}

func TestOpenInput(t *testing.T) {
	dir := t.TempDir()
	plain := filepath.Join(dir, "plain")
	gz := filepath.Join(dir, "gz")
	corrupt := filepath.Join(dir, "corrupt")
	if err := os.WriteFile(plain, []byte("hello"), 0o600); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(gz, gzipData(t, "hello"), 0o600); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(corrupt, []byte{0x1f, 0x8b, 0, 0}, 0o600); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		name string
		def  io.Reader
		path string
	}{
		{"file", nil, plain},
		{"gzip file", nil, gz},
		{"stdin", strings.NewReader("hello"), ""},
		{"gzip stdin", bytes.NewReader(gzipData(t, "hello")), ""},
		{"short stdin", strings.NewReader("h"), ""},
	} {
		r, closeFn, err := cliutil.OpenInput(tc.def, tc.path)
		if err != nil {
			t.Fatalf("%s: %v", tc.name, err)
		}
		got, err := io.ReadAll(r)
		if err != nil || (string(got) != "hello" && string(got) != "h") {
			t.Errorf("%s: got %q, %v", tc.name, got, err)
		}
		if err := closeFn(); err != nil {
			t.Errorf("%s: close: %v", tc.name, err)
		}
	}
	if _, _, err := cliutil.OpenInput(nil, corrupt); err == nil || !strings.Contains(err.Error(), corrupt) {
		t.Errorf("corrupt gzip: got %v", err)
	}
	if _, _, err := cliutil.OpenInput(nil, filepath.Join(dir, "missing")); !errors.Is(err, os.ErrNotExist) {
		t.Errorf("missing file: got %v", err)
	}
}

func listTemps(t *testing.T, dir string) []string {
	t.Helper()
	m, err := filepath.Glob(filepath.Join(dir, ".*.tmp-*"))
	if err != nil {
		t.Fatal(err)
	}
	return m
}

func writeOutput(t *testing.T, path, content string, fnErr error) error {
	t.Helper()
	w, commit, err := cliutil.CreateOutput(path)
	if err != nil {
		t.Fatal(err)
	}
	if _, err := io.WriteString(w, content); err != nil {
		t.Fatal(err)
	}
	return commit(fnErr)
}

func TestCreateOutput(t *testing.T) {
	dir := t.TempDir()
	out := filepath.Join(dir, "out")

	// New file: mode 0666 restricted by the umask, never more permissive.
	if err := writeOutput(t, out, "one", nil); err != nil {
		t.Fatal(err)
	}
	info, err := os.Stat(out)
	if err != nil {
		t.Fatal(err)
	}
	if runtime.GOOS != "windows" && info.Mode().Perm()&^0o666 != 0 {
		t.Errorf("new file mode %v", info.Mode().Perm())
	}

}

func TestCreateOutputExisting(t *testing.T) {
	dir := t.TempDir()
	out := filepath.Join(dir, "out")
	if err := writeOutput(t, out, "one", nil); err != nil {
		t.Fatal(err)
	}

	// Existing file: its mode is preserved.
	if runtime.GOOS != "windows" {
		if err := os.Chmod(out, 0o640); err != nil {
			t.Fatal(err)
		}
	}
	if err := writeOutput(t, out, "two", nil); err != nil {
		t.Fatal(err)
	}
	info, err := os.Stat(out)
	if err != nil {
		t.Fatal(err)
	}
	if runtime.GOOS != "windows" && info.Mode().Perm() != 0o640 {
		t.Errorf("existing file mode = %v, want 0640", info.Mode().Perm())
	}

	// A failure leaves the existing output untouched and no temp file.
	boom := errors.New("boom")
	if err := writeOutput(t, out, "three", boom); !errors.Is(err, boom) {
		t.Fatalf("got %v, want %v", err, boom)
	}
	if got, _ := os.ReadFile(out); string(got) != "two" {
		t.Errorf("output after failure = %q", got)
	}
	if tmps := listTemps(t, dir); len(tmps) != 0 {
		t.Errorf("temporary files left behind: %v", tmps)
	}

}

func TestCreateOutputSpecial(t *testing.T) {
	dir := t.TempDir()
	out := filepath.Join(dir, "out")
	if err := writeOutput(t, out, "one", nil); err != nil {
		t.Fatal(err)
	}

	// A symlink's target is replaced, and the link kept.
	link := filepath.Join(dir, "link")
	if err := os.Symlink(out, link); err != nil {
		t.Fatal(err)
	}
	if err := writeOutput(t, link, "four", nil); err != nil {
		t.Fatal(err)
	}
	if fi, err := os.Lstat(link); err != nil || fi.Mode()&os.ModeSymlink == 0 {
		t.Errorf("link was replaced: %v, %v", fi, err)
	}
	if got, _ := os.ReadFile(out); string(got) != "four" {
		t.Errorf("link target = %q", got)
	}

	// A missing directory fails.
	if _, _, err := cliutil.CreateOutput(filepath.Join(dir, "missing", "out")); err == nil {
		t.Error("expected error for missing directory")
	}

	// A non-regular file, such as /dev/null, is written directly.
	if _, err := os.Stat(os.DevNull); err == nil && runtime.GOOS != "windows" {
		if err := writeOutput(t, os.DevNull, "five", nil); err != nil {
			t.Errorf("writing to %s: %v", os.DevNull, err)
		}
	}
}

func TestWithIO(t *testing.T) {
	dir := t.TempDir()
	in := filepath.Join(dir, "in")
	out := filepath.Join(dir, "out")
	if err := os.WriteFile(in, gzipData(t, "data"), 0o600); err != nil {
		t.Fatal(err)
	}
	copyFn := func(r io.Reader, w io.Writer) error {
		_, err := io.Copy(w, r)
		return err
	}
	if err := cliutil.WithIO(nil, nil, []string{in}, out, copyFn); err != nil {
		t.Fatal(err)
	}
	if got, _ := os.ReadFile(out); string(got) != "data" {
		t.Errorf("got %q", got)
	}
	var stdout bytes.Buffer
	if err := cliutil.WithIO(strings.NewReader("stdin"), &stdout, nil, "", copyFn); err != nil || stdout.String() != "stdin" {
		t.Errorf("stdio: %q, %v", stdout.String(), err)
	}
	if err := cliutil.WithIO(nil, nil, []string{in}, in, copyFn); err == nil {
		t.Error("expected error for same input and output")
	}
	if err := cliutil.WithIO(nil, nil, []string{filepath.Join(dir, "missing")}, out, copyFn); err == nil {
		t.Error("expected error for missing input")
	}
}

func TestWithIOGzipIntegrityErrors(t *testing.T) {
	dir := t.TempDir()
	out := filepath.Join(dir, "out")
	if err := os.WriteFile(out, []byte("existing-output"), 0o600); err != nil {
		t.Fatal(err)
	}

	valid := gzipData(t, strings.Repeat("ACGT\n", 100))
	if len(valid) < 20 {
		t.Fatalf("unexpectedly short gzip fixture: %d bytes", len(valid))
	}

	// Truncated gzip body: keep header + first few compressed bytes, drop rest.
	truncBody := valid[:16]
	// Truncated gzip trailer: drop the final 4 bytes of the 8-byte trailer.
	truncTrailer := valid[:len(valid)-4]
	// Bad CRC32 checksum: flip a bit in the 4-byte CRC32 at len-8..len-5.
	badChecksum := append([]byte(nil), valid...)
	badChecksum[len(badChecksum)-6] ^= 0xff

	copyFn := func(r io.Reader, w io.Writer) error {
		_, err := io.Copy(w, r)
		return err
	}

	for _, tc := range []struct {
		name    string
		payload []byte
		wantErr error
	}{
		{"truncated body", truncBody, io.ErrUnexpectedEOF},
		{"truncated trailer", truncTrailer, io.ErrUnexpectedEOF},
		{"bad checksum", badChecksum, gzip.ErrChecksum},
	} {
		inPath := filepath.Join(dir, strings.ReplaceAll(tc.name, " ", "_")+".gz")
		if err := os.WriteFile(inPath, tc.payload, 0o600); err != nil {
			t.Fatal(err)
		}
		err := cliutil.WithIO(nil, nil, []string{inPath}, out, copyFn)
		if !errors.Is(err, tc.wantErr) {
			t.Errorf("%s: got err %v, want %v", tc.name, err, tc.wantErr)
		}
		got, readErr := os.ReadFile(out)
		if readErr != nil || string(got) != "existing-output" {
			t.Errorf("%s: existing output was modified: %q (%v)", tc.name, got, readErr)
		}
		if tmps := listTemps(t, dir); len(tmps) != 0 {
			t.Errorf("%s: temporary files left behind: %v", tc.name, tmps)
		}
	}
}

type num struct{ v int64 }

func scanner(n int64, failAt int64) *stream.Scanner[num] {
	var i int64
	return stream.NewScanner(func(_ context.Context, items []num) (int, bool, error) {
		c := 0
		for c < len(items) && i < n {
			if i == failAt {
				return c, true, errors.New("scan failed")
			}
			items[c] = num{i}
			c++
			i++
		}
		return c, i >= n, nil
	}, stream.WithBatchSize(3))
}

func TestFilter(t *testing.T) {
	ctx := context.Background()
	p := boolexpr.NewParser()
	p.RegisterOperand("even", func(name, val string) boolexpr.Operand { return evenOperand{name: name, val: val} })
	expr, err := p.Parse("even=true")
	if err != nil {
		t.Fatal(err)
	}
	appendNum := func(b []byte, r *num) []byte { return strconv.AppendInt(b, r.v, 10) }
	header := func() []byte { return []byte("# hdr\n") }

	for _, tc := range []struct {
		name   string
		f      cliutil.Filter[num]
		n      int64
		failAt int64
		want   string
		err    bool
	}{
		{"records", cliutil.Filter[num]{Expr: expr, AppendRecord: appendNum}, 5, -1, "0\n2\n4\n", false},
		{"header", cliutil.Filter[num]{Expr: expr, AppendRecord: appendNum, Header: header}, 5, -1, "# hdr\n0\n2\n4\n", false},
		{"header no records", cliutil.Filter[num]{Expr: expr, AppendRecord: appendNum, Header: header}, 0, -1, "# hdr\n", false},
		{"count", cliutil.Filter[num]{Expr: expr, CountOnly: true, Header: header}, 7, -1, "4\n", false},
		{"scan error", cliutil.Filter[num]{Expr: expr, AppendRecord: appendNum, Header: header}, 7, 4, "", true},
	} {
		var out bytes.Buffer
		sc := scanner(tc.n, tc.failAt)
		err := tc.f.Run(ctx, sc, &out)
		_ = sc.Close()
		if (err != nil) != tc.err {
			t.Errorf("%s: err = %v", tc.name, err)
		}
		if !tc.err && out.String() != tc.want {
			t.Errorf("%s: got %q, want %q", tc.name, out.String(), tc.want)
		}
	}

	var out bytes.Buffer
	if err := cliutil.ListOperands(&out, p); err != nil || out.String() != "even=<bool>\n" {
		t.Errorf("ListOperands: %q, %v", out.String(), err)
	}
}

type evenOperand struct{ name, val string }

func (o evenOperand) Prepare() (boolexpr.Operand, error) { return o, nil }
func (o evenOperand) Eval(v any) bool {
	r, ok := v.(*num)
	return ok && r.v%2 == 0
}
func (o evenOperand) Needs(_ reflect.Type) bool { return true }
func (o evenOperand) Document() string          { return o.name + "=<bool>" }
func (o evenOperand) String() string            { return o.name + "=" + o.val }

func TestOutputFormat(t *testing.T) {
	vals := cliutil.OutputFormat("").EnumValues()
	if len(vals) != 2 || vals["text"] != cliutil.OutputText || vals["json"] != cliutil.OutputJSON {
		t.Errorf("EnumValues = %v", vals)
	}
	var out bytes.Buffer
	if err := cliutil.WriteJSON(&out, map[string]int{"a": 1}); err != nil || out.String() != "{\n  \"a\": 1\n}\n" {
		t.Errorf("WriteJSON: %q, %v", out.String(), err)
	}
}

func closeWithTimeout(t *testing.T, closeFn func() error) {
	t.Helper()
	done := make(chan error, 1)
	go func() {
		done <- closeFn()
	}()
	select {
	case err := <-done:
		if err != nil {
			t.Fatalf("closeFn: %v", err)
		}
	case <-time.After(2 * time.Second):
		t.Fatal("closeFn hung")
	}
}

func TestOpenInputPipeStalledStdin(t *testing.T) {
	pr, pw, err := os.Pipe()
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() {
		_ = pw.Close()
		_ = pr.Close()
	})

	baseGoroutines := runtime.NumGoroutine()

	gw := gzip.NewWriter(pw)
	if _, err := io.WriteString(gw, "hello\n"); err != nil {
		t.Fatal(err)
	}
	if err := gw.Flush(); err != nil {
		t.Fatal(err)
	}

	r, closeFn, err := cliutil.OpenInput(pr, "")
	if err != nil {
		t.Fatalf("OpenInput: %v", err)
	}
	buf := make([]byte, 6)
	if _, err := io.ReadFull(r, buf); err != nil || string(buf) != "hello\n" {
		t.Fatalf("ReadFull: %q, %v", buf, err)
	}

	// Early cleanup while pw remains open (stalled producer) must finish promptly.
	closeWithTimeout(t, closeFn)

	// Caller-owned stdin must remain open after closeFn returns.
	if _, err := pw.Write([]byte{'X'}); err != nil {
		t.Fatalf("write sentinel to pipe: %v", err)
	}
	var one [1]byte
	if _, err := pr.Read(one[:]); err != nil || one[0] != 'X' {
		t.Fatalf("caller-owned stdin unreadable: %q, %v", one[0], err)
	}

	deadline := time.Now().Add(time.Second)
	for runtime.NumGoroutine() > baseGoroutines && time.Now().Before(deadline) {
		runtime.Gosched()
		time.Sleep(5 * time.Millisecond)
	}
	if got := runtime.NumGoroutine(); got > baseGoroutines {
		t.Fatalf("goroutine leak: got %d, baseline %d", got, baseGoroutines)
	}
}
