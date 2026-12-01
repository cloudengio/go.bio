// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package textstream_test

import (
	"bufio"
	"errors"
	"io"
	"strings"
	"testing"
	"testing/iotest"

	"cloudeng.io/bio/formats/internal/textstream"
)

func TestInterner(t *testing.T) {
	var nilIn *textstream.Interner
	if got := nilIn.Get([]byte("a")); got != "a" {
		t.Fatalf("nil Get = %q", got)
	}
	if textstream.NewInterner(0) != nil {
		t.Fatal("NewInterner(0) should return nil")
	}
	in := textstream.NewInterner(1)
	a1, a2 := in.Get([]byte("a")), in.Get([]byte("a"))
	if a1 != "a" || a2 != "a" || in.Get([]byte("b")) != "b" {
		t.Fatal("unexpected interned values")
	}
	if allocs := testing.AllocsPerRun(10, func() { _ = in.Get([]byte("a")) }); allocs != 0 {
		t.Errorf("Get of an interned value allocated %v times", allocs)
	}
}

func TestTrimLineEnding(t *testing.T) {
	for in, want := range map[string]string{
		"a\n": "a", "a\r\n": "a", "a": "a", "": "", "\n": "", "a\r": "a", "a\n\n": "a\n",
	} {
		if got := string(textstream.TrimLineEnding([]byte(in))); got != want {
			t.Errorf("TrimLineEnding(%q) = %q, want %q", in, got, want)
		}
	}
}

func readAll(t *testing.T, r io.Reader, bufSize int) ([]string, error) {
	t.Helper()
	br := bufio.NewReaderSize(r, bufSize)
	var buf []byte
	var lineNum int
	var lines []string
	for {
		line, eof, err := textstream.ReadLine(br, &buf, &lineNum)
		if err != nil {
			return lines, err
		}
		if !eof || len(line) > 0 {
			lines = append(lines, string(line))
		}
		if lineNum != len(lines) {
			t.Fatalf("lineNum = %d, want %d", lineNum, len(lines))
		}
		if eof {
			return lines, nil
		}
	}
}

func TestReadLine(t *testing.T) {
	long := strings.Repeat("x", 100)
	for _, tc := range []struct {
		name, in string
		want     []string
	}{
		{"empty", "", nil},
		{"lf", "a\nb\n", []string{"a", "b"}},
		{"crlf", "a\r\nb\r\n", []string{"a", "b"}},
		{"no final newline", "a\nb", []string{"a", "b"}},
		{"blank lines", "\n\na\n", []string{"", "", "a"}},
		{"long", "a\n" + long + "\nb\n", []string{"a", long, "b"}},
		{"long no final newline", "a\n" + long, []string{"a", long}},
		{"long crlf", long + "\r\n", []string{long}},
	} {
		got, err := readAll(t, strings.NewReader(tc.in), 16)
		if err != nil {
			t.Fatalf("%s: %v", tc.name, err)
		}
		if strings.Join(got, "|") != strings.Join(tc.want, "|") || len(got) != len(tc.want) {
			t.Errorf("%s: got %q, want %q", tc.name, got, tc.want)
		}
	}
}

func TestReadLineErrors(t *testing.T) {
	boom := errors.New("boom")
	for _, in := range []string{"short", strings.Repeat("y", 100)} {
		r := io.MultiReader(strings.NewReader(in), iotest.ErrReader(boom))
		if _, err := readAll(t, r, 16); !errors.Is(err, boom) {
			t.Errorf("%d bytes: got %v, want %v", len(in), err, boom)
		}
	}
}
