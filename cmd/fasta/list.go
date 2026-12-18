// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package main

import (
	"bufio"
	"cmp"
	"context"
	"errors"
	"fmt"
	"io"
	"slices"
	"strconv"
	"strings"

	"cloudeng.io/bio/cmd/internal/cliutil"
	"cloudeng.io/bio/formats/fasta"
	"cloudeng.io/bio/formats/fasta/index"
	"cloudeng.io/cmdutil/boolexpr"
	"cloudeng.io/cmdutil/flags"
	"cloudeng.io/cmdutil/subcmd"
)

type listOutputFormat string

const (
	listFormatText listOutputFormat = "text"
	listFormatTSV  listOutputFormat = "tsv"
	listFormatJSON listOutputFormat = "json"
)

var listFormatValues = map[string]listOutputFormat{
	string(listFormatText): listFormatText,
	string(listFormatTSV):  listFormatTSV,
	string(listFormatJSON): listFormatJSON,
}

func (listOutputFormat) EnumValues() map[string]listOutputFormat {
	return listFormatValues
}

type listSortOrder string

const (
	listSortNone    listSortOrder = "none"
	listSortID      listSortOrder = "id"
	listSortLenAsc  listSortOrder = "len-asc"
	listSortLenDesc listSortOrder = "len-desc"
)

var listSortValues = map[string]listSortOrder{
	string(listSortNone):    listSortNone,
	string(listSortID):      listSortID,
	string(listSortLenAsc):  listSortLenAsc,
	string(listSortLenDesc): listSortLenDesc,
}

func (listSortOrder) EnumValues() map[string]listSortOrder {
	return listSortValues
}

type listFlags struct {
	Fields    string                       `subcmd:"fields,id,'comma-separated fields to output: id, len, desc, gc, n-count, n-frac, gap-count, soft-masked, a, c, g, t, seq, or all'"`
	Expr      string                       `subcmd:"expr,,optional boolean filter expression (FASTA input only; see 'fasta operands')"`
	Alphabet  flags.Enum[alphabetFlag]     `subcmd:"alphabet,any,'sequence alphabet validation for FASTA input: any, dna, rna, or protein'"`
	Uppercase bool                         `subcmd:"uppercase,false,normalize sequence letters to uppercase"`
	Header    bool                         `subcmd:"header,false,'print column header row in text/tsv mode (default true for tsv, false for text)'"`
	Sort      flags.Enum[listSortOrder]    `subcmd:"sort,none,'sort order: none, id, len-asc, or len-desc'"`
	Format    flags.Enum[listOutputFormat] `subcmd:"format,text,'output format: text, tsv, or json'"`
	Output    string                       `subcmd:"output,,output file path (defaults to stdout)"`
}

type listCommand struct {
	in  io.Reader
	out io.Writer
}

type listField int

const (
	fieldID listField = iota
	fieldLen
	fieldDesc
	fieldGC
	fieldNCount
	fieldNFrac
	fieldGapCount
	fieldSoftMasked
	fieldA
	fieldC
	fieldG
	fieldT
	fieldSeq
)

type fieldSpec struct {
	kind      listField
	name      string
	needsSeq  bool
	needsCnts bool
}

var fieldAliases = map[string]fieldSpec{
	"id":          {kind: fieldID, name: "id"},
	"len":         {kind: fieldLen, name: "len"},
	"length":      {kind: fieldLen, name: "len"},
	"desc":        {kind: fieldDesc, name: "desc"},
	"description": {kind: fieldDesc, name: "desc"},
	"gc":          {kind: fieldGC, name: "gc", needsSeq: true, needsCnts: true},
	"n-count":     {kind: fieldNCount, name: "n-count", needsSeq: true, needsCnts: true},
	"n":           {kind: fieldNCount, name: "n-count", needsSeq: true, needsCnts: true},
	"n-frac":      {kind: fieldNFrac, name: "n-frac", needsSeq: true, needsCnts: true},
	"gap-count":   {kind: fieldGapCount, name: "gap-count", needsSeq: true, needsCnts: true},
	"gaps":        {kind: fieldGapCount, name: "gap-count", needsSeq: true, needsCnts: true},
	"soft-masked": {kind: fieldSoftMasked, name: "soft-masked", needsSeq: true, needsCnts: true},
	"lower":       {kind: fieldSoftMasked, name: "soft-masked", needsSeq: true, needsCnts: true},
	"a":           {kind: fieldA, name: "a", needsSeq: true, needsCnts: true},
	"c":           {kind: fieldC, name: "c", needsSeq: true, needsCnts: true},
	"g":           {kind: fieldG, name: "g", needsSeq: true, needsCnts: true},
	"t":           {kind: fieldT, name: "t", needsSeq: true, needsCnts: true},
	"seq":         {kind: fieldSeq, name: "seq", needsSeq: true},
}

var (
	defaultAllFASTAFields = []string{"id", "len", "desc", "gc", "n-count", "n-frac", "gap-count", "soft-masked"}
	defaultAllFIDXFields  = []string{"id", "len", "desc"}
)

func parseListFields(raw string, isFIDX bool) ([]fieldSpec, bool, error) {
	parts := strings.Split(raw, ",")
	var specs []fieldSpec
	needsCounts := false
	for _, p := range parts {
		tok := strings.ToLower(strings.TrimSpace(p))
		if tok == "" {
			continue
		}
		if tok == "all" {
			expanded := defaultAllFASTAFields
			if isFIDX {
				expanded = defaultAllFIDXFields
			}
			for _, name := range expanded {
				sp := fieldAliases[name]
				specs = append(specs, sp)
				needsCounts = needsCounts || sp.needsCnts
			}
			continue
		}
		sp, ok := fieldAliases[tok]
		if !ok {
			return nil, false, fmt.Errorf("unknown field %q", tok)
		}
		if isFIDX && sp.needsSeq {
			return nil, false, fmt.Errorf("field %q requires FASTA sequence input (not stored in .fidx)", tok)
		}
		specs = append(specs, sp)
		needsCounts = needsCounts || sp.needsCnts
	}
	if len(specs) == 0 {
		return nil, false, errors.New("--fields must specify at least one field")
	}
	return specs, needsCounts, nil
}

type listRow struct {
	id     string
	length int64
	desc   string
	counts fasta.Counts
	gc     float64
	nFrac  float64
	seq    string
}

type listJSONRow struct {
	ID         *string  `json:"id,omitempty"`
	Len        *int64   `json:"len,omitempty"`
	Desc       *string  `json:"desc,omitempty"`
	GC         *float64 `json:"gc,omitempty"`
	NCount     *int64   `json:"n_count,omitempty"`
	NFrac      *float64 `json:"n_frac,omitempty"`
	GapCount   *int64   `json:"gap_count,omitempty"`
	SoftMasked *int64   `json:"soft_masked,omitempty"`
	A          *int64   `json:"a,omitempty"`
	C          *int64   `json:"c,omitempty"`
	G          *int64   `json:"g,omitempty"`
	T          *int64   `json:"t,omitempty"`
	Seq        *string  `json:"seq,omitempty"`
}

func (r listRow) toJSON(fields []fieldSpec) listJSONRow {
	var out listJSONRow
	for _, f := range fields {
		r.assignJSONField(f.kind, &out)
	}
	return out
}

func (r listRow) assignJSONField(kind listField, out *listJSONRow) {
	switch kind {
	case fieldID:
		v := r.id
		out.ID = &v
	case fieldLen:
		v := r.length
		out.Len = &v
	case fieldDesc:
		v := r.desc
		out.Desc = &v
	case fieldGC:
		v := r.gc
		out.GC = &v
	case fieldNCount:
		v := r.counts.N
		out.NCount = &v
	case fieldNFrac:
		v := r.nFrac
		out.NFrac = &v
	case fieldGapCount:
		v := r.counts.Gap
		out.GapCount = &v
	case fieldSoftMasked:
		v := r.counts.Lower
		out.SoftMasked = &v
	case fieldA:
		v := r.counts.A
		out.A = &v
	case fieldC:
		v := r.counts.C
		out.C = &v
	case fieldG:
		v := r.counts.G
		out.G = &v
	case fieldT:
		v := r.counts.T
		out.T = &v
	case fieldSeq:
		v := r.seq
		out.Seq = &v
	}
}

func (r listRow) appendField(buf []byte, kind listField) []byte {
	switch kind {
	case fieldID:
		return append(buf, r.id...)
	case fieldLen:
		return strconv.AppendInt(buf, r.length, 10)
	case fieldDesc:
		return append(buf, r.desc...)
	case fieldGC:
		return strconv.AppendFloat(buf, r.gc, 'f', 4, 64)
	case fieldNCount:
		return strconv.AppendInt(buf, r.counts.N, 10)
	case fieldNFrac:
		return strconv.AppendFloat(buf, r.nFrac, 'f', 4, 64)
	case fieldGapCount:
		return strconv.AppendInt(buf, r.counts.Gap, 10)
	case fieldSoftMasked:
		return strconv.AppendInt(buf, r.counts.Lower, 10)
	case fieldA:
		return strconv.AppendInt(buf, r.counts.A, 10)
	case fieldC:
		return strconv.AppendInt(buf, r.counts.C, 10)
	case fieldG:
		return strconv.AppendInt(buf, r.counts.G, 10)
	case fieldT:
		return strconv.AppendInt(buf, r.counts.T, 10)
	case fieldSeq:
		return append(buf, r.seq...)
	default:
		return buf
	}
}

func (c *listCommand) run(ctx context.Context, values any, args []string) error {
	lf := values.(*listFlags)
	var expr boolexpr.T
	if lf.Expr != "" {
		var err error
		expr, err = fasta.ParseFilter(lf.Expr)
		if err != nil {
			return err
		}
	}

	showHeader := lf.Format.Value == listFormatTSV
	if fs := subcmd.FlagSetFromContext(ctx); fs != nil && fs.IsExplicitlySet("header") {
		showHeader = lf.Header
	} else if lf.Header {
		showHeader = true
	}

	return cliutil.WithIO(c.in, c.out, args, lf.Output, func(in io.Reader, out io.Writer) error {
		br := bufio.NewReaderSize(in, fasta.DefaultBufferSize)
		isFIDX, err := hasFIDXMagic(br)
		if err != nil {
			return err
		}
		fields, needsCounts, err := parseListFields(lf.Fields, isFIDX)
		if err != nil {
			return err
		}
		if isFIDX {
			if !expr.IsEmpty() {
				return errors.New("--expr requires FASTA input (not supported on .fidx indexes)")
			}
			return listFromFIDX(br, out, fields, lf, showHeader)
		}
		return listFromFASTA(ctx, br, out, fields, needsCounts, expr, lf, showHeader)
	})
}

func hasFIDXMagic(br *bufio.Reader) (bool, error) {
	magic, err := br.Peek(4)
	if err != nil && !errors.Is(err, io.EOF) {
		return false, err
	}
	return len(magic) == 4 && string(magic) == "FIDX", nil
}

func rowFromFASTA(rec *fasta.T, fields []fieldSpec, needsCounts bool) listRow {
	row := listRow{
		id:     rec.ID,
		length: rec.Len(),
		desc:   rec.Description,
	}
	if needsCounts {
		row.counts = rec.BaseCounts()
		row.gc = row.counts.GCContent()
		row.nFrac = row.counts.NFraction()
	}
	for _, f := range fields {
		if f.kind == fieldSeq {
			row.seq = string(rec.Seq)
			break
		}
	}
	return row
}

func listFromFIDX(br *bufio.Reader, out io.Writer, fields []fieldSpec, lf *listFlags, showHeader bool) error {
	idx, err := index.Read(br)
	if err != nil {
		return err
	}
	needsCollect := lf.Sort.Value != listSortNone || lf.Format.Value == listFormatJSON
	if !needsCollect {
		return writeRowsStream(out, fields, showHeader, func(emit func(listRow) error) error {
			for e := range idx.Entries() {
				if err := emit(listRow{id: e.ID, length: int64(e.Length), desc: e.Description}); err != nil {
					return err
				}
			}
			return nil
		})
	}
	rows := make([]listRow, 0, idx.NumSeqs())
	for e := range idx.Entries() {
		rows = append(rows, listRow{id: e.ID, length: int64(e.Length), desc: e.Description})
	}
	return finishCollectedRows(out, rows, fields, lf.Sort.Value, lf.Format.Value, showHeader)
}

func listFromFASTA(ctx context.Context, br *bufio.Reader, out io.Writer, fields []fieldSpec, needsCounts bool, expr boolexpr.T, lf *listFlags, showHeader bool) error {
	opts := []fasta.Option{
		fasta.WithAlphabet(fasta.Alphabet(lf.Alphabet.Value)),
		fasta.WithUppercase(lf.Uppercase),
	}
	sc := fasta.NewScanner(br, opts...)
	defer func() { _ = sc.Close() }()

	hasFilter := !expr.IsEmpty()
	needsCollect := lf.Sort.Value != listSortNone || lf.Format.Value == listFormatJSON
	if !needsCollect {
		return writeRowsStream(out, fields, showHeader, func(emit func(listRow) error) error {
			var rec fasta.T
			for sc.Scan(ctx) {
				rec = sc.Data()
				if hasFilter && !expr.Eval(&rec) {
					continue
				}
				if err := emit(rowFromFASTA(&rec, fields, needsCounts)); err != nil {
					return err
				}
			}
			return sc.Err()
		})
	}

	var rows []listRow
	var rec fasta.T
	for sc.Scan(ctx) {
		rec = sc.Data()
		if hasFilter && !expr.Eval(&rec) {
			continue
		}
		rows = append(rows, rowFromFASTA(&rec, fields, needsCounts))
	}
	if err := sc.Err(); err != nil {
		return err
	}
	return finishCollectedRows(out, rows, fields, lf.Sort.Value, lf.Format.Value, showHeader)
}

func sortListRows(rows []listRow, order listSortOrder) {
	switch order {
	case listSortID:
		slices.SortFunc(rows, func(a, b listRow) int {
			return cmp.Compare(a.id, b.id)
		})
	case listSortLenAsc:
		slices.SortFunc(rows, func(a, b listRow) int {
			if c := cmp.Compare(a.length, b.length); c != 0 {
				return c
			}
			return cmp.Compare(a.id, b.id)
		})
	case listSortLenDesc:
		slices.SortFunc(rows, func(a, b listRow) int {
			if c := cmp.Compare(b.length, a.length); c != 0 {
				return c
			}
			return cmp.Compare(a.id, b.id)
		})
	}
}

func finishCollectedRows(out io.Writer, rows []listRow, fields []fieldSpec, sortOrder listSortOrder, format listOutputFormat, showHeader bool) error {
	sortListRows(rows, sortOrder)
	if format == listFormatJSON {
		payload := make([]listJSONRow, len(rows))
		for i, r := range rows {
			payload[i] = r.toJSON(fields)
		}
		return cliutil.WriteJSON(out, payload)
	}
	return writeRowsStream(out, fields, showHeader, func(emit func(listRow) error) error {
		for _, r := range rows {
			if err := emit(r); err != nil {
				return err
			}
		}
		return nil
	})
}

func writeRowsStream(out io.Writer, fields []fieldSpec, showHeader bool, produce func(emit func(listRow) error) error) error {
	bw := bufio.NewWriterSize(out, 64*1024)
	if showHeader {
		for i, f := range fields {
			if i > 0 {
				if err := bw.WriteByte('\t'); err != nil {
					return err
				}
			}
			if _, err := bw.WriteString(f.name); err != nil {
				return err
			}
		}
		if err := bw.WriteByte('\n'); err != nil {
			return err
		}
	}
	buf := make([]byte, 0, 256)
	err := produce(func(r listRow) error {
		buf = buf[:0]
		for i, f := range fields {
			if i > 0 {
				buf = append(buf, '\t')
			}
			buf = r.appendField(buf, f.kind)
		}
		buf = append(buf, '\n')
		_, err := bw.Write(buf)
		return err
	})
	if err != nil {
		return err
	}
	return bw.Flush()
}
