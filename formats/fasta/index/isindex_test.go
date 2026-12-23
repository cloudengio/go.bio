// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package index

import (
	"bufio"
	"bytes"
	"context"
	"io"
	"strings"
	"testing"
)

func TestIsIndex(t *testing.T) {
	idx, err := Build(context.Background(), strings.NewReader(">s1\nACGT\n"), WithMode(ModeIDOnly))
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	if _, err := idx.WriteTo(&buf); err != nil {
		t.Fatal(err)
	}
	// A later format version is still an index, so that Read reports that
	// its version is unsupported.
	future := bytes.Clone(buf.Bytes())
	future[4]++

	for _, tc := range []struct {
		name  string
		input []byte
		want  bool
	}{
		{"index", buf.Bytes(), true},
		{"future-version", future, true},
		{"fasta", []byte(">s1\nACGT\n"), false},
		{"short", []byte("FID"), false},
		{"empty", nil, false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			br := bufio.NewReader(bytes.NewReader(tc.input))
			got, err := IsIndex(br)
			if err != nil {
				t.Fatal(err)
			}
			if got != tc.want {
				t.Errorf("got %v, want %v", got, tc.want)
			}
			// IsIndex must not consume any input.
			rest, err := io.ReadAll(br)
			if err != nil || !bytes.Equal(rest, tc.input) {
				t.Errorf("input consumed: read back %q, %v", rest, err)
			}
		})
	}
}
