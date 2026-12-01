// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package cliutil

import (
	"compress/gzip"
	"crypto/rand"
	"io"
	"os"
	"runtime"
	"sync"
	"testing"
	"time"
)

func waitGoroutines(t *testing.T, base int) {
	t.Helper()
	deadline := time.Now().Add(time.Second)
	for runtime.NumGoroutine() > base && time.Now().Before(deadline) {
		runtime.Gosched()
		time.Sleep(5 * time.Millisecond)
	}
	if got := runtime.NumGoroutine(); got > base {
		t.Fatalf("goroutine leak: got %d, baseline %d", got, base)
	}
}

func TestOpenInputStreamOwnedPipeEarlyCleanup(t *testing.T) {
	pr, pw, err := os.Pipe()
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() {
		_ = pw.Close()
		_ = pr.Close()
	})

	baseGoroutines := runtime.NumGoroutine()

	// Write >512KB of incompressible data so src fills two 256KB batches and
	// rd completes its first 256KB uncompressed batch, while subsequent
	// prefetch reads stall on the open pw.
	payload := make([]byte, 600*1024)
	if _, err := rand.Read(payload); err != nil {
		t.Fatal(err)
	}

	var writerWG sync.WaitGroup
	writerWG.Add(1)
	go func() {
		defer writerWG.Done()
		gw := gzip.NewWriter(pw)
		_, _ = gw.Write(payload)
		_ = gw.Flush()
	}()

	type openRes struct {
		r       io.Reader
		closeFn func() error
		err     error
	}
	openCh := make(chan openRes, 1)
	go func() {
		r, closeFn, err := openInputStream(pr, "owned.gz", pr.Close, true)
		openCh <- openRes{r, closeFn, err}
	}()

	var res openRes
	select {
	case res = <-openCh:
		if res.err != nil {
			t.Fatalf("openInputStream: %v", res.err)
		}
	case <-time.After(2 * time.Second):
		t.Fatal("openInputStream hung")
	}

	readCh := make(chan error, 1)
	go func() {
		head := make([]byte, 16)
		_, err := io.ReadFull(res.r, head)
		readCh <- err
	}()
	select {
	case err := <-readCh:
		if err != nil {
			t.Fatalf("ReadFull: %v", err)
		}
	case <-time.After(2 * time.Second):
		t.Fatal("ReadFull hung")
	}
	writerWG.Wait()

	done := make(chan error, 1)
	go func() {
		done <- res.closeFn()
	}()
	select {
	case err := <-done:
		if err != nil {
			t.Fatalf("closeFn: %v", err)
		}
	case <-time.After(2 * time.Second):
		t.Fatal("closeFn hung on stalled owned pipe")
	}

	waitGoroutines(t, baseGoroutines)
}

func TestOpenInputStreamOwnedPipeSetupFailure(t *testing.T) {
	pr, pw, err := os.Pipe()
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() {
		_ = pw.Close()
		_ = pr.Close()
	})

	baseGoroutines := runtime.NumGoroutine()

	// Write gzip magic + corrupt header bytes padded beyond DefaultChunkSize so
	// batch 0 fails gzip.NewReader while batch 1 stalls on pw.
	var writerWG sync.WaitGroup
	writerWG.Add(1)
	go func() {
		defer writerWG.Done()
		bad := make([]byte, 300*1024)
		bad[0] = 0x1f
		bad[1] = 0x8b
		bad[2] = 0xff // invalid compression method
		_, _ = pw.Write(bad)
	}()

	resCh := make(chan error, 1)
	go func() {
		_, _, err := openInputStream(pr, "corrupt.gz", pr.Close, true)
		resCh <- err
	}()

	select {
	case err := <-resCh:
		if err == nil {
			t.Fatal("expected gzip header error")
		}
	case <-time.After(2 * time.Second):
		t.Fatal("openInputStream hung during setup-failure cleanup")
	}

	writerWG.Wait()
	waitGoroutines(t, baseGoroutines)
}
