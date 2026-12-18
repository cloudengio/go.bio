// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package regression

import (
	"bytes"
	"compress/gzip"
	"context"
	"fmt"
	"io"
	"maps"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"slices"
	"strings"
	"sync"
	"testing"
	"time"
)

const (
	// envMode, when set to "require", makes a missing tool, or one whose
	// version differs from its pin in environment.yml, a test failure
	// rather than a reason to skip the test; "optional" makes it a reason
	// to skip. It defaults to "require" when envPrefix is set and to
	// "optional" otherwise.
	envMode = "BIO_REGRESSION"
	// envPrefix is the prefix of the conda environment providing the tools;
	// its bin directory is searched before PATH.
	envPrefix = "BIO_REGRESSION_PREFIX"
	// envAnyVersion, when set, accepts any version of the tools, for
	// example to review the differences made by upgrading one.
	envAnyVersion = "BIO_REGRESSION_ANY_VERSION"
)

func TestMain(m *testing.M) {
	if prefix := os.Getenv(envPrefix); prefix != "" {
		// Prepend to PATH, rather than only resolving the tools, since some,
		// such as paftools.js (#!/usr/bin/env k8), run others.
		bin := filepath.Join(prefix, "bin")
		if err := os.Setenv("PATH", bin+string(os.PathListSeparator)+os.Getenv("PATH")); err != nil {
			panic(err)
		}
	}
	code := m.Run()
	if aniData.dir != "" {
		_ = os.RemoveAll(aniData.dir)
	}
	os.Exit(code)
}

// toolSpec describes a reference tool: the conda package in
// environment.yml that provides it, and how to obtain its version.
type toolSpec struct {
	pkg   string                   // empty for tools that are not pinned, such as awk
	args  []string                 // arguments that print the version
	re    *regexp.Regexp           // extracts the version as its first group
	check func(path string) string // optional; describes why the tool at path cannot be used
}

var versionRE = regexp.MustCompile(`(\d+(?:\.\d+)+)`)

var toolSpecs = map[string]toolSpec{
	"seqkit":      {"seqkit", []string{"version"}, versionRE, nil},
	"samtools":    {"samtools", []string{"--version"}, versionRE, nil},
	"jellyfish":   {"kmer-jellyfish", []string{"--version"}, versionRE, nil},
	"minimap2":    {"minimap2", []string{"--version"}, versionRE, nil},
	"paftools.js": {"minimap2", []string{"version"}, versionRE, nil},
	"k8":          {"k8", []string{"-v"}, regexp.MustCompile(`k8: (\d+(?:\.\d+)+)`), nil},
	"fastANI":     {"fastani", []string{"--version"}, versionRE, nil},
	"skani":       {"skani", []string{"--version"}, versionRE, nil},
	"mash":        {"mash", []string{"--version"}, versionRE, nil},
	"sourmash":    {"sourmash", []string{"--version"}, versionRE, nil},
	"nucmer":      {"mummer4", []string{"--version"}, versionRE, nil},
	// delta-filter has no version option; it is part of mummer4, whose
	// version is checked by nucmer's entry, so tests require both.
	"delta-filter": {},
	// promer reports its own version, 3.07, rather than mummer4's, and
	// needs the install paths that fix-env.sh substitutes.
	"promer": {check: checkPromer},
	// show-coords has no version option; like delta-filter it is part of
	// mummer4.
	"show-coords": {},
	"awk":         {},
	"python3":     {"python", []string{"--version"}, regexp.MustCompile(`Python (\d+\.\d+)`), nil},
}

// pinnedVersions returns the package versions pinned in environment.yml.
var pinnedVersions = sync.OnceValues(func() (map[string]string, error) {
	data, err := os.ReadFile("environment.yml")
	if err != nil {
		return nil, err
	}
	pins := map[string]string{}
	re := regexp.MustCompile(`^\s*-\s*([A-Za-z0-9_.-]+)=([^\s=#]+)`)
	for line := range strings.SplitSeq(string(data), "\n") {
		if m := re.FindStringSubmatch(line); m != nil {
			pins[m[1]] = m[2]
		}
	}
	return pins, nil
})

// toolVersion runs name to obtain its version.
func toolVersion(name string, spec toolSpec) string {
	// Some tools exit with a non-zero status after printing their version.
	out, _ := exec.Command(name, spec.args...).CombinedOutput() // #nosec G204 -- fixed tool names and arguments
	if m := spec.re.FindSubmatch(out); m != nil {
		return string(m[1])
	}
	return ""
}

var toolChecks sync.Map // tool name -> problem string, empty if usable

// checkTool returns a description of why the named tool cannot be used,
// or the empty string if it can.
func checkTool(name string) string {
	if v, ok := toolChecks.Load(name); ok {
		return v.(string)
	}
	problem := func() string {
		path, err := exec.LookPath(name)
		if err != nil {
			return name + " not found"
		}
		spec, ok := toolSpecs[name]
		if !ok {
			return name + " has no entry in toolSpecs"
		}
		if spec.check != nil {
			if p := spec.check(path); p != "" {
				return p
			}
		}
		if spec.pkg == "" || os.Getenv(envAnyVersion) != "" {
			return ""
		}
		pins, err := pinnedVersions()
		if err != nil {
			return err.Error()
		}
		pin := pins[spec.pkg]
		if got := toolVersion(name, spec); got != pin {
			return fmt.Sprintf("%s is version %q, environment.yml pins %s=%s", name, got, spec.pkg, pin)
		}
		return ""
	}()
	toolChecks.Store(name, problem)
	return problem
}

// checkPromer reports whether the promer script at path still has the
// install path placeholders that bioconda's mummer4 4.0.1 package leaves in
// it, which make promer fail as soon as it runs.
func checkPromer(path string) string {
	script, err := os.ReadFile(path)
	if err != nil {
		return err.Error()
	}
	if bytes.Contains(script, []byte("'@BIN_DIR'")) || bytes.Contains(script, []byte("'@LIBEXEC_DIR'")) {
		return path + " has unsubstituted install paths; run regression/fix-env.sh <environment-prefix>"
	}
	return ""
}

// toolsRequired reports whether missing tools fail the tests rather than
// skip them: envMode decides if set, otherwise the tools are required
// whenever envPrefix names an environment to provide them, as on the CI
// runners whose images install it.
func toolsRequired() bool {
	switch os.Getenv(envMode) {
	case "require":
		return true
	case "":
		return os.Getenv(envPrefix) != ""
	}
	return false
}

// requireTools skips t, or fails it if toolsRequired, unless all of the
// named tools are available at their pinned versions.
func requireTools(t *testing.T, names ...string) {
	t.Helper()
	if testing.Short() {
		t.Skip("regression tests are skipped in -short mode")
	}
	var problems []string
	for _, name := range names {
		if p := checkTool(name); p != "" {
			problems = append(problems, p)
		}
	}
	if len(problems) == 0 {
		return
	}
	msg := "reference tools unavailable: " + strings.Join(problems, "; ") +
		" (create the conda environment in regression/environment.yml and set " + envPrefix +
		" or PATH, or set " + envAnyVersion + " to accept other versions)"
	if toolsRequired() {
		t.Fatal(msg)
	}
	t.Skip(msg)
}

// runTool runs name with args in dir, returning its standard output and
// failing t, with its standard error, if it fails.
func runTool(t *testing.T, dir, name string, args ...string) []byte {
	t.Helper()
	ctx, cancel := context.WithTimeout(t.Context(), 5*time.Minute)
	defer cancel()
	cmd := exec.CommandContext(ctx, name, args...) // #nosec G204 -- reference tools run by the tests
	cmd.Dir = dir
	var stdout, stderr bytes.Buffer
	cmd.Stdout, cmd.Stderr = &stdout, &stderr
	if err := cmd.Run(); err != nil {
		t.Fatalf("%s %s: %v\n%s", name, strings.Join(args, " "), err, stderr.String())
	}
	return stdout.Bytes()
}

// runToolTo runs name with args in dir, writing its standard output to the
// file out in dir.
func runToolTo(t *testing.T, dir, out, name string, args ...string) string {
	t.Helper()
	path := filepath.Join(dir, out)
	writeFile(t, path, runTool(t, dir, name, args...))
	return path
}

func writeFile(t *testing.T, path string, data []byte) {
	t.Helper()
	if err := os.WriteFile(path, data, 0o600); err != nil {
		t.Fatal(err)
	}
}

// openData returns the contents of path, decompressing it if its name
// ends in .gz.
func openData(t *testing.T, path string) io.Reader {
	t.Helper()
	data, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasSuffix(path, ".gz") {
		return bytes.NewReader(data)
	}
	zr, err := gzip.NewReader(bytes.NewReader(data))
	if err != nil {
		t.Fatal(err)
	}
	plain, err := io.ReadAll(zr)
	if err != nil {
		t.Fatal(err)
	}
	return bytes.NewReader(plain)
}

// tsvRows parses tab-separated output with a header line into one map per
// row, keyed by column name.
func tsvRows(t *testing.T, data []byte) []map[string]string {
	t.Helper()
	lines := strings.Split(strings.TrimRight(string(data), "\n"), "\n")
	if len(lines) == 0 || lines[0] == "" {
		t.Fatalf("no header in %q", data)
	}
	header := strings.Split(lines[0], "\t")
	rows := make([]map[string]string, 0, len(lines)-1)
	for _, line := range lines[1:] {
		fields := strings.Split(line, "\t")
		if len(fields) != len(header) {
			t.Fatalf("%d fields, want %d, in %q", len(fields), len(header), line)
		}
		row := make(map[string]string, len(header))
		for i, h := range header {
			row[h] = fields[i]
		}
		rows = append(rows, row)
	}
	return rows
}

// nonEmptyLines returns the lines of data, without empty ones.
func nonEmptyLines(data []byte) []string {
	var out []string
	for line := range strings.SplitSeq(string(data), "\n") {
		if line != "" {
			out = append(out, line)
		}
	}
	return out
}

// TestReferenceToolVersions logs the location and version of each tool.
func TestReferenceToolVersions(t *testing.T) {
	names := slices.Sorted(maps.Keys(toolSpecs))
	requireTools(t, names...)
	for _, name := range names {
		path, _ := exec.LookPath(name)
		version := "(not pinned)"
		if spec := toolSpecs[name]; spec.pkg != "" {
			version = toolVersion(name, spec)
		}
		t.Logf("%-12s %-10s %s", name, version, path)
	}
}
