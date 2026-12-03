// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"strings"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/cmdutil/flags"
)

type lookupFlags struct {
	Seq         flags.Repeating                  `subcmd:"seq,,query sequence(s) to look up interactively"`
	ID          flags.Repeating                  `subcmd:"id,,query sequence ID(s) to look up interactively"`
	Queries     string                           `subcmd:"queries,,file of query sequences or IDs (FASTA or one per line; supports gzip)"`
	IDs         bool                             `subcmd:"ids,false,treat file/stdin queries as sequence IDs rather than sequences"`
	RC          bool                             `subcmd:"rc,false,also check reverse complement for DNA sequences"`
	Count       bool                             `subcmd:"count,false,report occurrence counts"`
	Locate      bool                             `subcmd:"locate,false,'report hit coordinates (ID:offset:strand) for sequence queries; requires an fm index with suffix array samples'"`
	MaxHits     int                              `subcmd:"max-hits,1000,'maximum number of hit coordinates reported per query with --locate, 0 for unlimited'"`
	MinKmerFrac float64                          `subcmd:"min-kmer-frac,1.0,'minimum k-mer containment fraction in [0, 1]'"`
	KmerSize    int                              `subcmd:"k,0,'k-mer size when using --min-kmer-frac < 1.0 in fm mode (default 31); kmer indexes always use their own k-mer size'"`
	Format      flags.Enum[cliutil.OutputFormat] `subcmd:"format,text,output format: text or json"`
	Output      string                           `subcmd:"output,,output file path (defaults to stdout)"`
}

type lookupCommand struct {
	in  io.Reader
	out io.Writer
}

type lookupLocation struct {
	ID                string `json:"id"`
	Offset            uint64 `json:"offset"`
	ReverseComplement bool   `json:"reverse_complement,omitempty"`
}

type lookupResult struct {
	Query     string           `json:"query"`
	Kind      string           `json:"kind"`
	Found     bool             `json:"found"`
	Count     *int64           `json:"count,omitempty"`
	KmerHits  *int             `json:"kmer_hits,omitempty"`
	KmerTotal *int             `json:"kmer_total,omitempty"`
	Locations []lookupLocation `json:"locations,omitempty"`
	// Truncated is set when more than --max-hits locations exist.
	Truncated bool `json:"truncated,omitempty"`
}

func (c *lookupCommand) run(ctx context.Context, values any, args []string) error {
	lf := values.(*lookupFlags)
	if lf.MinKmerFrac < 0 || lf.MinKmerFrac > 1 {
		return fmt.Errorf("--min-kmer-frac must be in [0, 1], got %v", lf.MinKmerFrac)
	}
	if lf.KmerSize < 0 {
		return fmt.Errorf("--k must be >= 0, got %d", lf.KmerSize)
	}
	if lf.MaxHits < 0 {
		return fmt.Errorf("--max-hits must be >= 0, got %d", lf.MaxHits)
	}

	queryFiles, err := normalizeQueryFiles(args[0], args[1:], lf.Queries, lf.Output)
	if err != nil {
		return err
	}

	idx, err := index.Open(args[0])
	if err != nil {
		return err
	}
	if err := checkLookupIndex(idx, lf, hasSeqQueries(lf, queryFiles)); err != nil {
		return err
	}

	out, commit, err := openLookupOutput(c.out, lf.Output)
	if err != nil {
		return err
	}

	emit, finish := newLookupSink(out, lf.Format.Value)
	runErr := c.streamResults(ctx, idx, lf, queryFiles, emit)
	if runErr == nil {
		runErr = finish()
	}
	return commit(runErr)
}

func normalizeQueryFiles(idxPath string, posArgs []string, flagQueries, outPath string) ([]string, error) {
	if err := cliutil.CheckDistinct(idxPath, outPath); err != nil {
		return nil, err
	}
	total := len(posArgs)
	if flagQueries != "" {
		total++
	}
	files := make([]string, 0, total)
	for _, p := range posArgs {
		if p == "-" {
			p = ""
		}
		files = append(files, p)
	}
	if flagQueries != "" {
		if flagQueries == "-" {
			flagQueries = ""
		}
		files = append(files, flagQueries)
	}
	for _, p := range files {
		if err := cliutil.CheckDistinct(p, outPath); err != nil {
			return nil, err
		}
	}
	return files, nil
}

// hasSeqQueries reports whether any sequence (as opposed to ID) queries will
// be evaluated, mirroring the input selection in streamResults.
func hasSeqQueries(lf *lookupFlags, queryFiles []string) bool {
	if len(lf.Seq.Values) > 0 {
		return true
	}
	readsInput := len(queryFiles) > 0 || len(lf.ID.Values) == 0
	return readsInput && !lf.IDs
}

// checkLookupIndex reports the flag and index combinations that would
// otherwise silently produce no results.
func checkLookupIndex(idx *index.T, lf *lookupFlags, seqQueries bool) error {
	if !seqQueries {
		return nil
	}
	mode := idx.Mode()
	if mode == index.ModeIDOnly {
		return fmt.Errorf("index has no sequence data (it was built with --mode=%s); use --id or --ids for ID queries", mode)
	}
	if mode == index.ModeKmer && lf.KmerSize != 0 && lf.KmerSize != idx.KmerSize() {
		return fmt.Errorf("--k=%d differs from the index's k-mer size of %d", lf.KmerSize, idx.KmerSize())
	}
	if lf.Locate && (mode != index.ModeFMIndex || idx.SASampleRate() == 0) {
		return fmt.Errorf("--locate requires an fm index built with a non-zero --sa-sample-rate")
	}
	return nil
}

func newLookupSink(out io.Writer, format cliutil.OutputFormat) (emit func(lookupResult) error, finish func() error) {
	bw := bufio.NewWriterSize(out, 64*1024)
	if format == cliutil.OutputJSON {
		// Stream the elements of the JSON array, formatted as
		// cliutil.WriteJSON would, so that memory use does not grow with
		// the number of queries.
		n := 0
		return func(r lookupResult) error {
				sep := ",\n  "
				if n == 0 {
					sep = "[\n  "
				}
				n++
				buf, err := json.MarshalIndent(r, "  ", "  ")
				if err != nil {
					return err
				}
				if _, err := bw.WriteString(sep); err != nil {
					return err
				}
				_, err = bw.Write(buf)
				return err
			}, func() error {
				end := "\n]\n"
				if n == 0 {
					end = "[]\n"
				}
				if _, err := bw.WriteString(end); err != nil {
					return err
				}
				return bw.Flush()
			}
	}
	return func(r lookupResult) error {
			return writeLookupLine(bw, r)
		}, func() error {
			return bw.Flush()
		}
}

func openLookupOutput(defaultOut io.Writer, path string) (io.Writer, func(error) error, error) {
	if cliutil.IsStdio(path) {
		return defaultOut, func(err error) error { return err }, nil
	}
	return cliutil.CreateOutput(path)
}

func (c *lookupCommand) streamResults(ctx context.Context, idx *index.T, lf *lookupFlags, queryFiles []string, emit func(lookupResult) error) error {
	for _, seq := range lf.Seq.Values {
		if err := emit(evalSeqQuery(idx, seq, []byte(seq), lf)); err != nil {
			return err
		}
	}
	for _, id := range lf.ID.Values {
		if err := emit(evalIDQuery(idx, id, lf)); err != nil {
			return err
		}
	}
	for _, path := range queryFiles {
		if err := c.evalQueryFile(ctx, idx, path, lf, emit); err != nil {
			return err
		}
	}
	if len(lf.Seq.Values) == 0 && len(lf.ID.Values) == 0 && len(queryFiles) == 0 {
		return c.evalQueryFile(ctx, idx, "", lf, emit)
	}
	return nil
}

func (c *lookupCommand) evalQueryFile(ctx context.Context, idx *index.T, path string, lf *lookupFlags, emit func(lookupResult) error) (err error) {
	r, closeIn, err := cliutil.OpenInput(c.in, path)
	if err != nil {
		return err
	}
	defer func() { err = errors.Join(err, closeIn()) }()

	br := bufio.NewReaderSize(r, 64*1024)
	isFASTA, err := peekIsFASTA(br)
	if err != nil {
		return err
	}

	if isFASTA {
		return evalFASTAQueries(ctx, idx, br, lf, emit)
	}
	return evalLineQueries(ctx, idx, br, lf, emit)
}

func evalFASTAQueries(ctx context.Context, idx *index.T, br *bufio.Reader, lf *lookupFlags, emit func(lookupResult) error) error {
	sc := fasta.NewScanner(br)
	defer func() { _ = sc.Close() }()
	for sc.Scan(ctx) {
		rec := sc.Data()
		var res lookupResult
		if lf.IDs {
			res = evalIDQuery(idx, rec.ID, lf)
		} else {
			res = evalSeqQuery(idx, rec.ID, rec.Seq, lf)
		}
		if err := emit(res); err != nil {
			return err
		}
	}
	return sc.Err()
}

func evalLineQueries(ctx context.Context, idx *index.T, br *bufio.Reader, lf *lookupFlags, emit func(lookupResult) error) error {
	for {
		if err := ctx.Err(); err != nil {
			return err
		}
		line, err := br.ReadBytes('\n')
		trimmed := strings.TrimSpace(string(line))
		if trimmed != "" && !strings.HasPrefix(trimmed, "#") && !strings.HasPrefix(trimmed, ";") {
			var res lookupResult
			if lf.IDs {
				res = evalIDQuery(idx, trimmed, lf)
			} else {
				res = evalSeqQuery(idx, trimmed, []byte(trimmed), lf)
			}
			if emitErr := emit(res); emitErr != nil {
				return emitErr
			}
		}
		if err != nil {
			if errors.Is(err, io.EOF) {
				return nil
			}
			return err
		}
	}
}

func peekIsFASTA(br *bufio.Reader) (bool, error) {
	for {
		b, err := br.Peek(1)
		if err != nil {
			if errors.Is(err, io.EOF) {
				return false, nil
			}
			return false, err
		}
		switch b[0] {
		case ' ', '\t', '\r', '\n':
			_, _ = br.ReadByte()
		case ';', '#':
			if err := skipCommentLine(br); err != nil {
				if errors.Is(err, io.EOF) {
					return false, nil
				}
				return false, err
			}
		case '>':
			return true, nil
		default:
			return false, nil
		}
	}
}

func skipCommentLine(br *bufio.Reader) error {
	for {
		chunk, err := br.ReadSlice('\n')
		if err != nil && !errors.Is(err, bufio.ErrBufferFull) {
			return err
		}
		if len(chunk) > 0 && chunk[len(chunk)-1] == '\n' {
			return nil
		}
	}
}

func evalIDQuery(idx *index.T, id string, lf *lookupFlags) lookupResult {
	found := idx.HasID(id)
	res := lookupResult{
		Query: id,
		Kind:  "id",
		Found: found,
	}
	if lf.Count {
		var cnt int64
		if found {
			cnt = 1
		}
		res.Count = &cnt
	}
	return res
}

func evalSeqQuery(idx *index.T, label string, seq []byte, lf *lookupFlags) lookupResult {
	res := lookupResult{
		Query: label,
		Kind:  "seq",
	}
	if lf.MinKmerFrac < 1.0 || idx.Mode() == index.ModeKmer {
		var (
			hits, total int
			ok          bool
		)
		if lf.RC {
			hits, total, ok = idx.ContainsKmersRC(seq, lf.KmerSize, lf.MinKmerFrac)
		} else {
			hits, total, ok = idx.ContainsKmers(seq, lf.KmerSize, lf.MinKmerFrac)
		}
		res.Found = ok
		res.KmerHits = &hits
		res.KmerTotal = &total
		if lf.Count {
			var cnt int64
			if ok {
				cnt = 1
			}
			res.Count = &cnt
		}
		return res
	}

	if lf.RC {
		res.Found = idx.ContainsRC(seq)
	} else {
		res.Found = idx.Contains(seq)
	}
	if lf.Count {
		var cnt int64
		if lf.RC {
			cnt = idx.CountRC(seq)
		} else {
			cnt = idx.Count(seq)
		}
		res.Count = &cnt
	}
	if lf.Locate && res.Found {
		res.Locations, res.Truncated = locateHits(idx, seq, lf)
	}
	return res
}

// locateHits returns up to --max-hits locations of seq, and whether there
// were more.
func locateHits(idx *index.T, seq []byte, lf *lookupFlags) ([]lookupLocation, bool) {
	limit := 0
	if lf.MaxHits > 0 {
		limit = lf.MaxHits + 1 // one extra to detect truncation
	}
	var matches []index.Match
	if lf.RC {
		matches = idx.LocateRC(seq, limit)
	} else {
		matches = idx.Locate(seq, limit)
	}
	truncated := lf.MaxHits > 0 && len(matches) > lf.MaxHits
	if truncated {
		matches = matches[:lf.MaxHits]
	}
	locs := make([]lookupLocation, len(matches))
	for i, m := range matches {
		locs[i] = lookupLocation{ID: m.ID, Offset: m.Offset, ReverseComplement: m.ReverseComplement}
	}
	return locs, truncated
}

func writeLookupLine(bw *bufio.Writer, r lookupResult) error {
	if _, err := fmt.Fprintf(bw, "%s\t%v", r.Query, r.Found); err != nil {
		return err
	}
	if r.Count != nil {
		if _, err := fmt.Fprintf(bw, "\tcount=%d", *r.Count); err != nil {
			return err
		}
	}
	if r.KmerHits != nil && r.KmerTotal != nil {
		if _, err := fmt.Fprintf(bw, "\tkmers=%d/%d", *r.KmerHits, *r.KmerTotal); err != nil {
			return err
		}
	}
	if len(r.Locations) > 0 {
		if err := writeLookupLocations(bw, r.Locations); err != nil {
			return err
		}
	}
	if r.Truncated {
		if _, err := bw.WriteString("\ttruncated"); err != nil {
			return err
		}
	}
	return bw.WriteByte('\n')
}

func writeLookupLocations(bw *bufio.Writer, locs []lookupLocation) error {
	if _, err := bw.WriteString("\thits="); err != nil {
		return err
	}
	for i, loc := range locs {
		if i > 0 {
			if err := bw.WriteByte(','); err != nil {
				return err
			}
		}
		strand := "+"
		if loc.ReverseComplement {
			strand = "-"
		}
		if _, err := fmt.Fprintf(bw, "%s:%d:%s", loc.ID, loc.Offset, strand); err != nil {
			return err
		}
	}
	return nil
}
