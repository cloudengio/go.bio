// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"bytes"
	"encoding/csv"
	"errors"
	"fmt"
	"io"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/internal/textstream"
)

var (
	errTooFewFields = errors.New("too few fields")
	errEmptyField   = errors.New("empty required field")
)

// ParseLine parses a single data line in the specified format. Headered formats
// (skani, sourmash) use default column positions when parsed standalone; use
// [NewScanner] or [Iter] for full header-driven parsing.
func ParseLine(format Format, line []byte) (T, error) {
	line = textstream.TrimLineEnding(line)
	if format == FormatAuto {
		f, _ := detectFormat(line)
		format = f
	}
	p := newLineParser(format, nil)
	return p.parseDataLine(line)
}

type colRole int

const (
	colIgnore colRole = iota
	colQuery
	colRef
	colANI
	colANI2 // e.g. ANI2->1 in ANIcalculator
	colAFQuery
	colAFRef
	colAlignedFrags
	colTotalFrags
	colDistance
	colPValue
	colHashes
	colQueryName
	colRefName
)

type lineParser struct {
	format     Format
	delim      byte
	hasHeader  bool
	roles      []colRole
	intern     *textstream.Interner
	csvScratch strings.Reader
	csvReader  *csv.Reader
}

func newLineParser(format Format, in *textstream.Interner) *lineParser {
	p := &lineParser{format: format, intern: in}
	if format != FormatAuto {
		p.configureFormat(format)
	}
	return p
}

func (p *lineParser) configureFormat(f Format) {
	p.format = f
	if f == FormatSourmash {
		p.delim = ','
	} else {
		p.delim = '\t'
	}
}

func detectFormat(line []byte) (Format, bool) {
	if bytes.IndexByte(line, '\t') < 0 && bytes.IndexByte(line, ',') >= 0 {
		lower := strings.ToLower(string(line))
		if strings.Contains(lower, "similarity") || strings.Contains(lower, "ani") || strings.Contains(lower, "name") {
			return FormatSourmash, true
		}
		return FormatSourmash, false
	}
	return detectTabFormat(splitTabs(line))
}

func detectTabFormat(fields [][]byte) (Format, bool) {
	if len(fields) == 0 {
		return FormatFastANI, false
	}
	if len(fields) >= 3 && string(fields[0]) == "Ref_file" && string(fields[1]) == "Query_file" {
		return FormatSkani, true
	}
	if isTabularHeader(fields) {
		return FormatBLAST, true
	}
	if len(fields) >= 5 && bytes.IndexByte(fields[4], '/') >= 0 {
		return FormatMash, false
	}
	if len(fields) >= 5 && isIntBytes(fields[3]) && isIntBytes(fields[4]) {
		return FormatFastANI, false
	}
	if len(fields) >= 3 {
		return FormatBLAST, false
	}
	return FormatFastANI, false
}

func isIntBytes(b []byte) bool {
	if len(b) == 0 {
		return false
	}
	for _, c := range b {
		if c < '0' || c > '9' {
			return false
		}
	}
	return true
}

func isTabularHeader(fields [][]byte) bool {
	if len(fields) < 3 {
		return false
	}
	f0 := strings.ToLower(string(fields[0]))
	f1 := strings.ToLower(string(fields[1]))
	if (f0 == "query" || f0 == "query_id" || f0 == "genome1" || f0 == "ref" || f0 == "reference") &&
		(f1 == "reference" || f1 == "ref" || f1 == "subject" || f1 == "genome2" || f1 == "query") {
		return true
	}
	return false
}

func (p *lineParser) initFromFirstLine(line []byte) (isHeader bool, err error) {
	if p.format == FormatAuto {
		f, hdr := detectFormat(line)
		p.configureFormat(f)
		if hdr {
			return true, p.parseHeader(line)
		}
		return false, nil
	}
	switch p.format {
	case FormatSkani, FormatSourmash:
		return true, p.parseHeader(line)
	case FormatBLAST, FormatMUMmer:
		fields := splitTabs(line)
		if isTabularHeader(fields) {
			return true, p.parseHeader(line)
		}
		return false, nil
	default:
		return false, nil
	}
}

func (p *lineParser) parseHeader(line []byte) error {
	var cols []string
	if p.delim == ',' {
		var err error
		cols, err = p.splitCSV(line)
		if err != nil {
			return err
		}
	} else {
		raw := splitTabs(line)
		cols = make([]string, len(raw))
		for i, c := range raw {
			cols[i] = string(c)
		}
	}

	p.hasHeader = true
	p.roles = make([]colRole, len(cols))
	var hasQuery, hasRef, hasMetric bool
	for i, c := range cols {
		role := classifyHeaderCol(p.format, strings.ToLower(strings.TrimSpace(c)))
		p.roles[i] = role
		switch role {
		case colQuery, colQueryName:
			hasQuery = true
		case colRef, colRefName:
			hasRef = true
		case colANI, colANI2, colDistance:
			hasMetric = true
		}
	}
	if !hasQuery || !hasRef || !hasMetric {
		return fmt.Errorf("invalid %s header: missing required query, reference, or ANI/distance column", p.format)
	}
	return nil
}

func classifyHeaderCol(format Format, col string) colRole {
	switch col {
	case "query_file", "query", "query_id", "genome1", "query_filename":
		return colQuery
	case "ref_file", "reference", "ref", "subject", "genome2", "filename":
		return colRef
	case "query_name":
		return colQueryName
	case "ref_name", "name":
		if format == FormatSourmash {
			return colRef
		}
		return colRefName
	case "ani", "ani1->2", "anim", "anib", "identity", "percentage_identity", "match_containment_ani", "average_containment_ani":
		return colANI
	case "ani2->1":
		return colANI2
	case "align_fraction_query", "af1->2", "query_coverage", "qcov":
		return colAFQuery
	case "align_fraction_ref", "af2->1", "ref_coverage", "rcov", "af":
		return colAFRef
	case "aligned_fragments", "bidirectional_fragments", "fragments":
		return colAlignedFrags
	case "total_fragments", "total_query_fragments":
		return colTotalFrags
	case "distance", "mash_distance":
		return colDistance
	case "p_value", "pvalue":
		return colPValue
	case "matching_hashes", "hashes":
		return colHashes
	default:
		return colIgnore
	}
}

func (p *lineParser) parseDataLine(line []byte) (T, error) {
	if p.hasHeader {
		if p.delim == ',' {
			return p.parseCSVWithRoles(line)
		}
		return p.parseTabsWithRoles(line)
	}
	switch p.format {
	case FormatFastANI:
		return p.parseFastANI(line)
	case FormatMash:
		return p.parseMash(line)
	case FormatBLAST, FormatMUMmer:
		return p.parsePositionalBLAST(line)
	case FormatSkani:
		return p.parsePositionalSkani(line)
	case FormatSourmash:
		return T{}, errors.New("sourmash CSV requires a header line")
	default:
		return T{}, fmt.Errorf("unsupported format %q", p.format)
	}
}

func (p *lineParser) parseCSVWithRoles(line []byte) (T, error) {
	cols, err := p.splitCSV(line)
	if err != nil {
		return T{}, err
	}
	if len(cols) < 3 {
		return T{}, errTooFewFields
	}
	rec := T{Format: p.format}
	var hasDistance bool
	limit := min(len(cols), len(p.roles))
	for i := range limit {
		role := p.roles[i]
		if role == colDistance && !isEmptyMetric(cols[i]) {
			hasDistance = true
		}
		if err := p.applyRoleString(&rec, role, cols[i]); err != nil {
			return T{}, err
		}
	}
	return p.finalizeRoleRecord(rec, hasDistance)
}

func (p *lineParser) parseTabsWithRoles(line []byte) (T, error) {
	fields := splitTabs(line)
	if len(fields) < 3 {
		return T{}, errTooFewFields
	}
	rec := T{Format: p.format}
	var hasDistance bool
	limit := min(len(fields), len(p.roles))
	for i := range limit {
		role := p.roles[i]
		if err := p.applyRoleBytes(&rec, role, fields[i], &hasDistance); err != nil {
			return T{}, err
		}
	}
	return p.finalizeRoleRecord(rec, hasDistance)
}

func (p *lineParser) finalizeRoleRecord(rec T, hasDistance bool) (T, error) {
	if rec.Query == "" && rec.QueryName != "" {
		rec.Query = rec.QueryName
	}
	if rec.Reference == "" && rec.RefName != "" {
		rec.Reference = rec.RefName
	}
	if rec.Query == "" || rec.Reference == "" {
		return T{}, errEmptyField
	}
	if p.format == FormatSourmash && rec.ANI > 0 && rec.ANI <= 1.0 {
		rec.ANI *= 100.0
	}
	if !hasDistance {
		rec.Distance = max(0, 1.0-rec.ANI/100.0)
	}
	return rec, nil
}

func (p *lineParser) applyRoleBytes(rec *T, role colRole, val []byte, hasDistance *bool) error {
	trimmed := bytes.TrimSpace(val)
	if len(trimmed) == 0 {
		return nil
	}
	switch role {
	case colIgnore:
		return nil
	case colQuery:
		rec.Query = p.intern.Get(trimmed)
	case colRef:
		rec.Reference = p.intern.Get(trimmed)
	case colQueryName:
		rec.QueryName = string(trimmed)
	case colRefName:
		rec.RefName = string(trimmed)
	default:
		s := string(trimmed)
		if isEmptyMetric(s) {
			return nil
		}
		if role == colDistance {
			*hasDistance = true
		}
		return applyMetricRole(rec, role, s)
	}
	return nil
}

func (p *lineParser) applyRoleString(rec *T, role colRole, val string) error {
	s := strings.TrimSpace(val)
	if s == "" {
		return nil
	}
	switch role {
	case colIgnore:
		return nil
	case colQuery:
		rec.Query = p.intern.Get([]byte(s))
	case colRef:
		rec.Reference = p.intern.Get([]byte(s))
	case colQueryName:
		rec.QueryName = s
	case colRefName:
		rec.RefName = s
	default:
		if isEmptyMetric(s) {
			return nil
		}
		return applyMetricRole(rec, role, s)
	}
	return nil
}

func isEmptyMetric(s string) bool {
	s = strings.TrimSpace(s)
	return s == "" || s == "NA" || s == "nan" || s == "NaN"
}

func applyMetricRole(rec *T, role colRole, s string) error {
	switch role {
	case colANI:
		return parseFloatInto(s, &rec.ANI)
	case colANI2:
		var v float64
		if err := parseFloatInto(s, &v); err != nil {
			return err
		}
		if rec.ANI > 0 {
			rec.ANI = (rec.ANI + v) / 2.0
		} else {
			rec.ANI = v
		}
	case colAFQuery:
		return parseFloatInto(s, &rec.AlignFractionQuery)
	case colAFRef:
		return parseFloatInto(s, &rec.AlignFractionRef)
	case colAlignedFrags:
		return parseIntInto(s, &rec.AlignedFragments)
	case colTotalFrags:
		return parseIntInto(s, &rec.TotalFragments)
	case colDistance:
		return parseFloatInto(s, &rec.Distance)
	case colPValue:
		return parseFloatInto(s, &rec.PValue)
	case colHashes:
		m, tot, err := parseHashRatio([]byte(s))
		if err != nil {
			return err
		}
		rec.MatchingHashes = m
		rec.TotalHashes = tot
	}
	return nil
}

func (p *lineParser) parseFastANI(line []byte) (T, error) {
	fields := splitTabs(line)
	if len(fields) < 5 {
		return T{}, errTooFewFields
	}
	if len(fields[0]) == 0 || len(fields[1]) == 0 {
		return T{}, errEmptyField
	}
	aniVal, err := strconv.ParseFloat(string(fields[2]), 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid ANI %q: %w", fields[2], err)
	}
	aligned, err := strconv.ParseInt(string(fields[3]), 10, 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid aligned fragments %q: %w", fields[3], err)
	}
	total, err := strconv.ParseInt(string(fields[4]), 10, 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid total fragments %q: %w", fields[4], err)
	}
	var af float64
	if total > 0 {
		af = float64(aligned) / float64(total) * 100.0
	}
	return T{
		Format:             FormatFastANI,
		Query:              p.intern.Get(fields[0]),
		Reference:          p.intern.Get(fields[1]),
		ANI:                aniVal,
		AlignFractionQuery: af,
		AlignedFragments:   aligned,
		TotalFragments:     total,
		Distance:           max(0, 1.0-aniVal/100.0),
	}, nil
}

func (p *lineParser) parseMash(line []byte) (T, error) {
	fields := splitTabs(line)
	if len(fields) < 5 {
		return T{}, errTooFewFields
	}
	if len(fields[0]) == 0 || len(fields[1]) == 0 {
		return T{}, errEmptyField
	}
	dist, err := strconv.ParseFloat(string(fields[2]), 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid mash distance %q: %w", fields[2], err)
	}
	pval, err := strconv.ParseFloat(string(fields[3]), 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid mash p-value %q: %w", fields[3], err)
	}
	matched, total, err := parseHashRatio(fields[4])
	if err != nil {
		return T{}, err
	}
	return T{
		Format:         FormatMash,
		Reference:      p.intern.Get(fields[0]),
		Query:          p.intern.Get(fields[1]),
		ANI:            max(0, (1.0-dist)*100.0),
		Distance:       dist,
		PValue:         pval,
		MatchingHashes: matched,
		TotalHashes:    total,
	}, nil
}

func (p *lineParser) parsePositionalBLAST(line []byte) (T, error) {
	fields := splitTabs(line)
	if len(fields) < 3 {
		return T{}, errTooFewFields
	}
	if len(fields[0]) == 0 || len(fields[1]) == 0 {
		return T{}, errEmptyField
	}
	aniVal, err := strconv.ParseFloat(string(fields[2]), 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid ANI %q: %w", fields[2], err)
	}
	rec := T{
		Format:    p.format,
		Query:     p.intern.Get(fields[0]),
		Reference: p.intern.Get(fields[1]),
		ANI:       aniVal,
		Distance:  max(0, 1.0-aniVal/100.0),
	}
	if len(fields) >= 4 {
		if err := parseFloatInto(string(fields[3]), &rec.AlignFractionQuery); err != nil {
			return T{}, err
		}
	}
	if len(fields) >= 5 {
		if err := parseFloatInto(string(fields[4]), &rec.AlignFractionRef); err != nil {
			return T{}, err
		}
	}
	return rec, nil
}

func (p *lineParser) parsePositionalSkani(line []byte) (T, error) {
	fields := splitTabs(line)
	if len(fields) < 5 {
		return T{}, errTooFewFields
	}
	if len(fields[0]) == 0 || len(fields[1]) == 0 {
		return T{}, errEmptyField
	}
	aniVal, err := strconv.ParseFloat(string(fields[2]), 64)
	if err != nil {
		return T{}, fmt.Errorf("invalid ANI %q: %w", fields[2], err)
	}
	rec := T{
		Format:    FormatSkani,
		Reference: p.intern.Get(fields[0]),
		Query:     p.intern.Get(fields[1]),
		ANI:       aniVal,
		Distance:  max(0, 1.0-aniVal/100.0),
	}
	if err := parseFloatInto(string(fields[3]), &rec.AlignFractionRef); err != nil {
		return T{}, err
	}
	if err := parseFloatInto(string(fields[4]), &rec.AlignFractionQuery); err != nil {
		return T{}, err
	}
	if len(fields) >= 6 {
		rec.RefName = string(fields[5])
	}
	if len(fields) >= 7 {
		rec.QueryName = string(fields[6])
	}
	return rec, nil
}

func (p *lineParser) splitCSV(line []byte) ([]string, error) {
	p.csvScratch.Reset(string(line))
	if p.csvReader == nil {
		p.csvReader = csv.NewReader(&p.csvScratch)
		p.csvReader.FieldsPerRecord = -1
		p.csvReader.ReuseRecord = true
	} else {
		// Re-bind to the reset reader without allocating a new csv.Reader.
		*p.csvReader = csv.Reader{
			Comma:           ',',
			FieldsPerRecord: -1,
			ReuseRecord:     true,
		}
		p.csvReader = csv.NewReader(&p.csvScratch)
		p.csvReader.FieldsPerRecord = -1
		p.csvReader.ReuseRecord = true
	}
	rec, err := p.csvReader.Read()
	if err != nil && !errors.Is(err, io.EOF) {
		return nil, err
	}
	return rec, nil
}

func splitTabs(b []byte) [][]byte {
	n := bytes.Count(b, []byte{'\t'}) + 1
	out := make([][]byte, 0, n)
	for {
		i := bytes.IndexByte(b, '\t')
		if i < 0 {
			out = append(out, b)
			return out
		}
		out = append(out, b[:i])
		b = b[i+1:]
	}
}

func parseHashRatio(b []byte) (int64, int64, error) {
	i := bytes.IndexByte(b, '/')
	if i <= 0 || i >= len(b)-1 {
		return 0, 0, fmt.Errorf("invalid hash ratio %q", b)
	}
	m, err := strconv.ParseInt(string(b[:i]), 10, 64)
	if err != nil {
		return 0, 0, fmt.Errorf("invalid matching hashes %q: %w", b[:i], err)
	}
	tot, err := strconv.ParseInt(string(b[i+1:]), 10, 64)
	if err != nil {
		return 0, 0, fmt.Errorf("invalid total hashes %q: %w", b[i+1:], err)
	}
	return m, tot, nil
}

func parseFloatInto(s string, dst *float64) error {
	v, err := strconv.ParseFloat(s, 64)
	if err != nil {
		return fmt.Errorf("invalid float %q: %w", s, err)
	}
	*dst = v
	return nil
}

func parseIntInto(s string, dst *int64) error {
	v, err := strconv.ParseInt(s, 10, 64)
	if err != nil {
		return fmt.Errorf("invalid integer %q: %w", s, err)
	}
	*dst = v
	return nil
}
