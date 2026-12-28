// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package cliutil

import (
	"bytes"
	"context"
	"errors"
	"flag"
	"fmt"
	"testing"
)

func TestExitCode(t *testing.T) {
	two := func([]string) int { return 2 }
	for _, tc := range []struct {
		name        string
		err         error
		interrupted bool
		errorCode   func([]string) int
		want        int
		wantMsg     string
	}{
		{"success", nil, false, two, 0, ""},
		{"help", flag.ErrHelp, false, two, 0, ""},
		{"interrupted", errors.New("x"), true, two, 130, ""},
		{"canceled", fmt.Errorf("wrapped: %w", context.Canceled), false, two, 130, ""},
		{"default", errors.New("boom"), false, nil, 1, "cmd: boom\n"},
		{"mapped", errors.New("boom"), false, two, 2, "cmd: boom\n"},
		{"exit_silent", &ExitError{Code: 1}, false, two, 1, ""},
		{"exit_wrapped", fmt.Errorf("ctx: %w", &ExitError{Code: 3, Err: errors.New("bad")}), false, two, 3, "cmd: bad\n"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var out bytes.Buffer
			if got := exitCode(&out, "cmd", tc.err, tc.interrupted, nil, tc.errorCode); got != tc.want {
				t.Errorf("exit code = %d, want %d", got, tc.want)
			}
			if got := out.String(); got != tc.wantMsg {
				t.Errorf("message = %q, want %q", got, tc.wantMsg)
			}
		})
	}
}
