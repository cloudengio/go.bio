// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package fastaparse_test

import (
	"context"
	"errors"
	"fmt"
	"reflect"
	"strings"
	"testing"
	"testing/iotest"

	"cloudeng.io/bio/formats/internal/fastaparse"
)

func TestAlphabets(t *testing.T) {
	for _, a := range fastaparse.Alphabets() {
		got, err := fastaparse.ParseAlphabet(" " + strings.ToUpper(a.String()) + " ")
		if err != nil || got != a {
			t.Errorf("ParseAlphabet(%v) = %v, %v", a, got, err)
		}
	}
	if a, err := fastaparse.ParseAlphabet(""); err != nil || a != fastaparse.AlphabetAny {
		t.Errorf("ParseAlphabet(\"\") = %v, %v", a, err)
	}
	if _, err := fastaparse.ParseAlphabet("dan"); !errors.Is(err, fastaparse.ErrUnknownAlphabet) {
		t.Errorf("expected ErrUnknownAlphabet, got %v", err)
	}
	if got := fastaparse.Alphabet(9).String(); got != "Alphabet(9)" {
		t.Errorf("String() = %q", got)
	}
}

func TestValidSymbol(t *testing.T) {
	for _, tc := range []struct {
		alpha       fastaparse.Alphabet
		valid, nope string
	}{
		{fastaparse.AlphabetAny, "!~ACGTN#", " \t\x01\x7f"},
		{fastaparse.AlphabetDNA, "ACGTNacgtnRY-.", "UuE*"},
		{fastaparse.AlphabetRNA, "ACGUNacgun-.", "TtE*"},
		{fastaparse.AlphabetProtein, "ACDEFGHIKLMNPQRSTVWYBZXUO*-.wy", "J1"},
		{fastaparse.Alphabet(9), "", "A"},
	} {
		for _, b := range []byte(tc.valid) {
			if !fastaparse.ValidSymbol(tc.alpha, b) {
				t.Errorf("%v: %q should be valid", tc.alpha, b)
			}
		}
		for _, b := range []byte(tc.nope) {
			if fastaparse.ValidSymbol(tc.alpha, b) {
				t.Errorf("%v: %q should be invalid", tc.alpha, b)
			}
		}
	}
}

func TestParseHeaderLine(t *testing.T) {
	for _, tc := range []struct {
		line, id, desc string
		err            error
	}{
		{">id", "id", "", nil},
		{">id desc text ", "id", "desc text", nil},
		{"> \tid\tdesc", "id", "desc", nil},
		{">", "", "", fastaparse.ErrEmptyHeader},
		{">  \t", "", "", fastaparse.ErrEmptyHeader},
	} {
		id, desc, err := fastaparse.ParseHeaderLine([]byte(tc.line))
		if id != tc.id || desc != tc.desc || !errors.Is(err, tc.err) {
			t.Errorf("%q: got %q, %q, %v", tc.line, id, desc, err)
		}
	}
}

func TestAppendSeqLine(t *testing.T) {
	got, err := fastaparse.AppendSeqLine([]byte("AC"), []byte("gt n\tA"), fastaparse.AlphabetDNA, true)
	if err != nil || string(got) != "ACGTNA" {
		t.Fatalf("got %q, %v", got, err)
	}
	got, err = fastaparse.AppendSeqLine(nil, []byte("acgt"), fastaparse.AlphabetDNA, false)
	if err != nil || string(got) != "acgt" {
		t.Fatalf("got %q, %v", got, err)
	}
	got, err = fastaparse.AppendSeqLine([]byte("A"), []byte("CXG"), fastaparse.AlphabetDNA, false)
	if !errors.Is(err, fastaparse.ErrInvalidSymbol) || !strings.Contains(err.Error(), "'X'") || string(got) != "AC" {
		t.Fatalf("got %q, %v", got, err)
	}
}

type record struct{ ID, Desc, Seq string }

func stream(input string, alpha fastaparse.Alphabet, uppercase bool) ([]record, error) {
	var recs []record
	err := fastaparse.Stream(context.Background(), strings.NewReader(input), alpha, uppercase, 16,
		func(id, desc string, seq []byte) error {
			// seq is reused, so it must be copied.
			recs = append(recs, record{id, desc, string(seq)})
			return nil
		})
	return recs, err
}

func TestStream(t *testing.T) {
	long := strings.Repeat("ACGT", 20) // longer than the 16-byte buffer
	for _, tc := range []struct {
		name, input string
		want        []record
	}{
		{"empty", "", nil},
		{"comments only", "; c\n# c\n\n", nil},
		{"basic", ">a d\nAC\nGT\n>b\nTT", []record{{"a", "d", "ACGT"}, {"b", "", "TT"}}},
		{"crlf", ">a\r\nac\r\ngt\r\n", []record{{"a", "", "ACGT"}}},
		{"comments anywhere", "; top\n>a\nAC\n# mid\nGT\n;x\n>b\n", []record{{"a", "", "ACGT"}, {"b", "", ""}}},
		{"empty final record", ">a\nAC\n>b\n", []record{{"a", "", "AC"}, {"b", "", ""}}},
		{"long lines", ">" + long + "\n" + long + "\n", []record{{long, "", long}}},
		{"reused buffer", ">a\nACGTACGT\n>b\nTT\n", []record{{"a", "", "ACGTACGT"}, {"b", "", "TT"}}},
	} {
		got, err := stream(tc.input, fastaparse.AlphabetDNA, true)
		if err != nil || !reflect.DeepEqual(got, tc.want) {
			t.Errorf("%s: got %+v, %v; want %+v", tc.name, got, err, tc.want)
		}
	}
}

func TestStreamErrors(t *testing.T) {
	for _, tc := range []struct {
		input string
		err   error
		line  int
	}{
		{"ACGT\n", fastaparse.ErrUnexpectedSequence, 1},
		{">a\nAC\n>\n", fastaparse.ErrEmptyHeader, 3},
		{">a\nAC\n# c\nAXG\n", fastaparse.ErrInvalidSymbol, 4},
	} {
		_, err := stream(tc.input, fastaparse.AlphabetDNA, false)
		if !errors.Is(err, tc.err) || !strings.Contains(err.Error(), fmt.Sprintf("line %d:", tc.line)) {
			t.Errorf("%q: got %v, want %v at line %d", tc.input, err, tc.err, tc.line)
		}
	}

	// Errors from emit, the reader and the context are returned.
	errEmit := errors.New("emit")
	for _, input := range []string{">a\nA\n>b\nC\n", ">a\nA\n"} {
		err := fastaparse.Stream(context.Background(), strings.NewReader(input), fastaparse.AlphabetAny, false, 0,
			func(string, string, []byte) error { return errEmit })
		if !errors.Is(err, errEmit) {
			t.Errorf("%q: expected emit error, got %v", input, err)
		}
	}
	errRead := errors.New("read")
	err := fastaparse.Stream(context.Background(), iotest.ErrReader(errRead), fastaparse.AlphabetAny, false, 0,
		func(string, string, []byte) error { return nil })
	if !errors.Is(err, errRead) {
		t.Errorf("expected read error, got %v", err)
	}
	ctx, cancel := context.WithCancel(context.Background())
	cancel()
	err = fastaparse.Stream(ctx, strings.NewReader(">a\nA\n"), fastaparse.AlphabetAny, false, 0,
		func(string, string, []byte) error { return nil })
	if !errors.Is(err, context.Canceled) {
		t.Errorf("expected context.Canceled, got %v", err)
	}
}
