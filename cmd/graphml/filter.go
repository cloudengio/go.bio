// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"context"
	"errors"
	"fmt"
	"io"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/graphml"
	graphmlidx "cloudeng.io/bio/formats/graphml/index"
	"cloudeng.io/cmdutil/boolexpr"
)

type filterFlags struct {
	Expr         string `subcmd:"expr,,boolean filter expression (see 'graphml operands')"`
	Sep          string `subcmd:"sep,|,'delimiter used by attr-contains and member-in filter operands'"`
	DropDangling bool   `subcmd:"drop-dangling,false,drop edges whose source or target node was not kept"`
	Count        bool   `subcmd:"count,false,print only the count of matching records"`
	Output       string `subcmd:"output,,output file path (defaults to stdout)"`
}

type filterCommand struct {
	in  io.Reader
	out io.Writer
}

func (c *filterCommand) run(ctx context.Context, values any, args []string) error {
	fv := values.(*filterFlags)
	if fv.Expr == "" {
		return errors.New("--expr is required")
	}
	parser := graphml.NewFilterParser(graphml.WithFilterSeparator(fv.Sep))
	expr, err := parser.Parse(fv.Expr)
	if err != nil {
		return err
	}
	if expr.IsEmpty() {
		return errors.New("--expr is required")
	}

	inPath := cliutil.InputPath(args)
	isIdx, err := isBinaryIndexFile(inPath)
	if err != nil {
		return err
	}
	if isIdx {
		return c.filterIndex(ctx, inPath, fv, expr)
	}
	return c.filterStream(ctx, args, fv, expr)
}

func (c *filterCommand) filterIndex(ctx context.Context, path string, fv *filterFlags, expr boolexpr.T) error {
	if err := cliutil.CheckDistinct(path, fv.Output); err != nil {
		return err
	}
	idx, err := graphmlidx.Open(path)
	if err != nil {
		return err
	}
	out, commit, err := openCommandOutput(c.out, fv.Output)
	if err != nil {
		return err
	}
	runErr := writeFilteredIndex(ctx, idx, expr, fv, out)
	return commit(runErr)
}

type filterSink struct {
	out          io.Writer
	bw           *bufio.Writer
	keptNodes    map[string]struct{}
	headerFn     func() error
	headerDone   bool
	countOnly    bool
	dropDangling bool
	count        int64
	buf          []byte
}

func newFilterSink(out io.Writer, countOnly, dropDangling bool, headerFn func() error) *filterSink {
	s := &filterSink{
		out:          out,
		headerFn:     headerFn,
		headerDone:   countOnly,
		countOnly:    countOnly,
		dropDangling: dropDangling,
	}
	if !countOnly {
		s.bw = bufio.NewWriterSize(out, 64*1024)
		s.out = s.bw
	}
	if dropDangling {
		s.keptNodes = make(map[string]struct{})
	}
	return s
}

func (s *filterSink) accept(rec *graphml.Record) error {
	if rec.Kind == graphml.KindEdge && s.keptNodes != nil {
		if _, ok := s.keptNodes[rec.Edge.Source]; !ok {
			return nil
		}
		if _, ok := s.keptNodes[rec.Edge.Target]; !ok {
			return nil
		}
	}
	if rec.Kind == graphml.KindNode && s.keptNodes != nil {
		s.keptNodes[rec.Node.ID] = struct{}{}
	}
	s.count++
	if s.countOnly {
		return nil
	}
	if !s.headerDone {
		if err := s.headerFn(); err != nil {
			return err
		}
		s.headerDone = true
	}
	return writeXMLRecord(s.out, &s.buf, rec)
}

func (s *filterSink) close() error {
	if s.countOnly {
		_, err := fmt.Fprintf(s.out, "%d\n", s.count)
		return err
	}
	if !s.headerDone {
		if err := s.headerFn(); err != nil {
			return err
		}
		s.headerDone = true
	}
	if _, err := graphml.WriteFooter(s.out); err != nil {
		return err
	}
	return s.bw.Flush()
}

func writeFilteredIndex(ctx context.Context, idx *graphmlidx.T, expr boolexpr.T, fv *filterFlags, out io.Writer) error {
	sink := newFilterSink(out, fv.Count, fv.DropDangling, func() error {
		meta := idx.Meta()
		_, err := graphml.WriteHeader(out, idx.Keys(), graphml.GraphMeta{
			ID:          meta.GraphID,
			EdgeDefault: meta.EdgeDefault,
		})
		return err
	})
	for n := range idx.FilterNodes(expr) {
		if err := ctx.Err(); err != nil {
			return err
		}
		rec := graphml.Record{Kind: graphml.KindNode, Node: n}
		if err := sink.accept(&rec); err != nil {
			return err
		}
	}
	for e := range idx.FilterEdges(expr) {
		if err := ctx.Err(); err != nil {
			return err
		}
		rec := graphml.Record{Kind: graphml.KindEdge, Edge: e}
		if err := sink.accept(&rec); err != nil {
			return err
		}
	}
	return sink.close()
}

func (c *filterCommand) filterStream(ctx context.Context, args []string, fv *filterFlags, expr boolexpr.T) error {
	return cliutil.WithIO(c.in, c.out, args, fv.Output, func(in io.Reader, out io.Writer) error {
		rd := graphml.NewReader(in)
		sink := newFilterSink(out, fv.Count, fv.DropDangling, func() error {
			return writeStreamHeader(out, rd)
		})
		items := make([]graphml.Record, 256)
		for {
			n, _, err := rd.PopN(ctx, items)
			for i := range n {
				if expr.Eval(&items[i]) {
					if werr := sink.accept(&items[i]); werr != nil {
						return werr
					}
				}
			}
			if err != nil {
				return err
			}
			if n == 0 {
				break
			}
		}
		return sink.close()
	})
}

func writeStreamHeader(w io.Writer, rd *graphml.Reader) error {
	meta := graphml.GraphMeta{}
	if gs := rd.Graphs(); len(gs) > 0 {
		meta = gs[0]
	}
	_, err := graphml.WriteHeader(w, rd.Keys(), meta)
	return err
}

func writeXMLRecord(w io.Writer, buf *[]byte, rec *graphml.Record) error {
	*buf = rec.AppendXML((*buf)[:0])
	*buf = append(*buf, '\n')
	_, err := w.Write(*buf)
	return err
}

func (c *filterCommand) listOperands(_ context.Context, _ any, _ []string) error {
	return cliutil.ListOperands(c.out, graphml.NewFilterParser())
}
