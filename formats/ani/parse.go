// Copyright 2026 cloudeng llc. All rights reserved.
// Use of this source code is governed by the Apache-2.0
// license that can be found in the LICENSE file.

package ani

import (
	"bytes"
	"errors"
	"fmt"
	"strconv"
	"strings"

	"cloudeng.io/bio/formats/internal/textstream"
)

// Sentinel errors returned (wrapped) by the ANI parsers. Use errors.Is to
// test for them.
var (
	ErrTooFewFields    = errors.New("too few fields")
	ErrEmptyField      = errors.New("empty required field")
	ErrInvalidHeader   = errors.New("invalid header")
	ErrHeaderRequired  = errors.New("format requires a header line")
	ErrInvalidNumber   = errors.New("invalid number")
	ErrInvalidCSV      = errors.New("invalid CSV")
	ErrUnknownFormat   = errors.New("unknown format")
	ErrAmbiguousFormat = errors.New("ambiguous format: the 4th and 5th columns may be fastANI fragment counts or alignment fractions; specify the format explicitly")
)

// ParseLine parses a single data line in the specified format. FastANI,
// Mash, skani, BLAST and MUMmer lines are parsed using their default column
// positions; FormatSourmash has no positional layout and always returns
// ErrHeaderRequired. With FormatAuto the format is detected from line, and a
// header line returns ErrInvalidHeader. Use [NewReader], [NewScanner] or
// [Iter] for header-driven parsing.
func ParseLine(format Format, line []byte) (T, error) {
	line = textstream.TrimLineEnding(line)
	if format == FormatAuto {
		f, isHeader, err := detectFormat(line)
		if err != nil {
			return T{}, err
		}
		if isHeader {
			return T{}, fmt.Errorf("%w: ParseLine cannot parse a header line", ErrInvalidHeader)
		}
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
	colANI2   // e.g. ANI2->1 in ANIcalculator
	colANIAlt // used as colANI only if there is no other ANI column
	colAFQuery
	colAFRef
	colAlignedFr // aligned fragments
	colTotalFr   // total fragments
	colDistance
	colPValue
	colHashes
	colQueryName
	colRefName
)

type lineParser struct {
	format    Format
	delim     byte
	hasHeader bool
	aniScale  float64 // multiplier applied to header-driven ANI values
	afScale   float64 // multiplier applied to header-driven alignment fractions
	roles     []colRole
	intern    *textstream.Interner
	fields    [][]byte // reused by splitFields
	scratch   []byte   // reused for unescaped CSV fields
}

func newLineParser(format Format, in *textstream.Interner) *lineParser {
	p := &lineParser{format: format, aniScale: 1, afScale: 1, intern: in}
	if format != FormatAuto {
		p.configureFormat(format)
	}
	return p
}

func (p *lineParser) configureFormat(f Format) {
	p.format = f
	p.delim = '\t'
	p.aniScale = 1
	p.afScale = 1
	if f == FormatSourmash {
		// sourmash always reports ANI as a fraction in [0, 1].
		p.delim = ','
		p.aniScale = 100
	}
}

func detectFormat(line []byte) (Format, bool, error) {
	if bytes.IndexByte(line, '\t') < 0 && bytes.IndexByte(line, ',') >= 0 {
		lower := strings.ToLower(string(line))
		isHeader := strings.Contains(lower, "ani") || strings.Contains(lower, "similarity") || strings.Contains(lower, "name")
		return FormatSourmash, isHeader, nil
	}
	return detectTabFormat(splitTabs(nil, line))
}

func detectTabFormat(fields [][]byte) (Format, bool, error) {
	if len(fields) >= 3 && string(fields[0]) == "Ref_file" && string(fields[1]) == "Query_file" {
		return FormatSkani, true, nil
	}
	if isTabularHeader(fields) {
		return FormatBLAST, true, nil
	}
	if len(fields) >= 5 && bytes.IndexByte(fields[4], '/') >= 0 {
		return FormatMash, false, nil
	}
	if len(fields) == 5 && isIntBytes(fields[3]) && isIntBytes(fields[4]) {
		aligned, err1 := strconv.ParseInt(string(fields[3]), 10, 64)
		total, err2 := strconv.ParseInt(string(fields[4]), 10, 64)
		switch {
		case err1 != nil || err2 != nil || total == 0 || aligned > total:
			// fastANI always reports 0 < aligned <= total.
			return FormatBLAST, false, nil
		case total <= 100:
			// Could equally be integer alignment percentages.
			return "", false, ErrAmbiguousFormat
		default:
			return FormatFastANI, false, nil
		}
	}
	return FormatBLAST, false, nil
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
	return (f0 == "query" || f0 == "query_id" || f0 == "genome1" || f0 == "ref" || f0 == "reference") &&
		(f1 == "reference" || f1 == "ref" || f1 == "subject" || f1 == "genome2" || f1 == "query")
}

// initFromFirstLine configures the parser from the first non-comment line,
// reporting whether that line is a header.
func (p *lineParser) initFromFirstLine(line []byte) (isHeader bool, err error) {
	if p.format == FormatAuto {
		f, hdr, err := detectFormat(line)
		if err != nil {
			return false, err
		}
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
		if isTabularHeader(splitTabs(nil, line)) {
			return true, p.parseHeader(line)
		}
		return false, nil
	default:
		return false, nil
	}
}

func (p *lineParser) parseHeader(line []byte) error {
	cols, err := p.splitFields(line)
	if err != nil {
		return err
	}
	p.hasHeader = true
	p.roles = make([]colRole, len(cols))
	var hasQuery, hasRef, hasMetric, hasANI, hasFractionCols bool
	for i, c := range cols {
		colName := strings.ToLower(string(bytes.TrimSpace(c)))
		hasFractionCols = hasFractionCols || isFractionHeaderCol(colName)
		role := classifyHeaderCol(p.format, colName)
		p.roles[i] = role
		switch role {
		case colQuery, colQueryName:
			hasQuery = true
		case colRef, colRefName:
			hasRef = true
		case colANI:
			hasANI, hasMetric = true, true
		case colANI2, colANIAlt, colDistance:
			hasMetric = true
		}
	}
	p.applyFractionHeaderScale(hasFractionCols)
	resolveAltANICols(p.roles, hasANI)
	if !hasQuery || !hasRef || !hasMetric {
		return fmt.Errorf("%w: %s header is missing a query, reference, or ANI/distance column", ErrInvalidHeader, p.format)
	}
	return nil
}

func isFractionHeaderCol(colName string) bool {
	return colName == "c" || colName == "i_local" || colName == "i_global"
}

func (p *lineParser) applyFractionHeaderScale(hasFractionCols bool) {
	if !hasFractionCols {
		return
	}
	// paf/delta ani TSV outputs C, I_local, and I_global as fractions in [0, 1].
	p.aniScale = 100
	p.afScale = 100
	if p.format == FormatBLAST {
		p.format = FormatMUMmer
	}
}

func resolveAltANICols(roles []colRole, hasANI bool) {
	for i, role := range roles {
		if role != colANIAlt {
			continue
		}
		if hasANI {
			roles[i] = colIgnore
		} else {
			roles[i] = colANI
		}
	}
}

// headerRoles maps lower-cased header column names to their roles; any
// other column is ignored.
var headerRoles = map[string]colRole{
	"query_file": colQuery, "query": colQuery, "query_id": colQuery, "genome1": colQuery, "query_filename": colQuery,
	"ref_file": colRef, "reference": colRef, "ref": colRef, "subject": colRef, "genome2": colRef, "filename": colRef,
	"query_name": colQueryName,
	"ref_name":   colRefName, "name": colRefName,
	"ani": colANI, "ani1->2": colANI, "anim": colANI, "anib": colANI, "identity": colANI,
	"i_local":             colANI,
	"percentage_identity": colANI, "average_containment_ani": colANI,
	"match_containment_ani": colANIAlt,
	"ani2->1":               colANI2,
	"align_fraction_query":  colAFQuery, "af1->2": colAFQuery, "query_coverage": colAFQuery, "qcov": colAFQuery,
	"c":                  colAFQuery,
	"align_fraction_ref": colAFRef, "af2->1": colAFRef, "ref_coverage": colAFRef, "rcov": colAFRef, "af": colAFRef,
	"aligned_fragments": colAlignedFr, "bidirectional_fragments": colAlignedFr, "fragments": colAlignedFr,
	"total_fragments": colTotalFr, "total_query_fragments": colTotalFr,
	"distance": colDistance, "mash_distance": colDistance,
	"p_value": colPValue, "pvalue": colPValue,
	"matching_hashes": colHashes, "hashes": colHashes,
}

func classifyHeaderCol(format Format, col string) colRole {
	role := headerRoles[col]
	if role == colRefName && format == FormatSourmash {
		// sourmash's name column holds the matched (reference) signature.
		return colRef
	}
	return role
}

func (p *lineParser) parseDataLine(line []byte) (T, error) {
	if p.hasHeader {
		return p.parseWithRoles(line)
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
		return T{}, fmt.Errorf("%w: %s", ErrHeaderRequired, p.format)
	default:
		return T{}, fmt.Errorf("%w: %q", ErrUnknownFormat, p.format)
	}
}

// roleState holds the values that are combined once all of a row's columns
// have been seen.
type roleState struct {
	ani1, ani2       float64
	hasANI1, hasANI2 bool
}

func (p *lineParser) parseWithRoles(line []byte) (T, error) {
	fields, err := p.splitFields(line)
	if err != nil {
		return T{}, err
	}
	if len(fields) < 3 {
		return T{}, ErrTooFewFields
	}
	rec := T{Format: p.format}
	var st roleState
	for i := range min(len(fields), len(p.roles)) {
		if err := p.applyRole(&rec, &st, p.roles[i], fields[i]); err != nil {
			return T{}, err
		}
	}
	return p.finalizeRoleRecord(rec, st)
}

func (p *lineParser) finalizeRoleRecord(rec T, st roleState) (T, error) {
	if rec.Query == "" {
		rec.Query = rec.QueryName
	}
	if rec.Reference == "" {
		rec.Reference = rec.RefName
	}
	if rec.Query == "" || rec.Reference == "" {
		return T{}, ErrEmptyField
	}
	switch {
	case st.hasANI1 && st.hasANI2:
		rec.ANI = (st.ani1 + st.ani2) / 2
	case st.hasANI1:
		rec.ANI = st.ani1
	case st.hasANI2:
		rec.ANI = st.ani2
	}
	if st.hasANI1 || st.hasANI2 {
		rec.ANI *= p.aniScale
		rec.Metrics |= MetricANI
	}
	p.scaleAlignmentFractions(&rec)
	hasANI, hasDist := rec.Metrics.Has(MetricANI), rec.Metrics.Has(MetricDistance)
	switch {
	case hasANI && !hasDist:
		rec.Distance = distanceFromANI(rec.ANI)
		rec.Metrics |= MetricDistance
	case hasDist && !hasANI:
		rec.ANI = aniFromDistance(rec.Distance)
		rec.Metrics |= MetricANI
	}
	return rec, nil
}

func (p *lineParser) scaleAlignmentFractions(rec *T) {
	if p.afScale == 1 {
		return
	}
	if rec.Metrics.Has(MetricAlignFractionQuery) {
		rec.AlignFractionQuery *= p.afScale
	}
	if rec.Metrics.Has(MetricAlignFractionRef) {
		rec.AlignFractionRef *= p.afScale
	}
}

func distanceFromANI(ani float64) float64 { return max(0, 1-ani/100) }

func aniFromDistance(d float64) float64 { return max(0, (1-d)*100) }

func (p *lineParser) applyRole(rec *T, st *roleState, role colRole, val []byte) error {
	val = bytes.TrimSpace(val)
	if len(val) == 0 || role == colIgnore {
		return nil
	}
	if p.applyNameRole(rec, role, val) || isMissingMetric(val) {
		return nil
	}
	return applyMetricRole(rec, st, role, val)
}

// applyNameRole sets a name column, returning false if role is not a name.
func (p *lineParser) applyNameRole(rec *T, role colRole, val []byte) bool {
	switch role {
	case colQuery:
		rec.Query = p.intern.Get(val)
	case colRef:
		rec.Reference = p.intern.Get(val)
	case colQueryName:
		rec.QueryName = p.intern.Get(val)
	case colRefName:
		rec.RefName = p.intern.Get(val)
	default:
		return false
	}
	return true
}

func applyMetricRole(rec *T, st *roleState, role colRole, val []byte) error {
	switch role {
	case colANI:
		st.hasANI1 = true
		return parseFloatInto(val, &st.ani1)
	case colANI2:
		st.hasANI2 = true
		return parseFloatInto(val, &st.ani2)
	case colAFQuery:
		rec.Metrics |= MetricAlignFractionQuery
		return parseFloatInto(val, &rec.AlignFractionQuery)
	case colAFRef:
		rec.Metrics |= MetricAlignFractionRef
		return parseFloatInto(val, &rec.AlignFractionRef)
	case colAlignedFr:
		rec.Metrics |= MetricFragments
		return parseIntInto(val, &rec.AlignedFragments)
	case colTotalFr:
		rec.Metrics |= MetricFragments
		return parseIntInto(val, &rec.TotalFragments)
	case colDistance:
		rec.Metrics |= MetricDistance
		return parseFloatInto(val, &rec.Distance)
	case colPValue:
		rec.Metrics |= MetricPValue
		return parseFloatInto(val, &rec.PValue)
	case colHashes:
		rec.Metrics |= MetricHashes
		var err error
		rec.MatchingHashes, rec.TotalHashes, err = parseHashRatio(val)
		return err
	}
	return nil
}

// isMissingMetric reports whether a metric value denotes a missing value.
func isMissingMetric(b []byte) bool {
	switch string(b) {
	case "NA", "N/A", "nan", "NaN", "-":
		return true
	}
	return false
}

func (p *lineParser) requireNames(fields [][]byte, n int) error {
	if len(fields) < n {
		return ErrTooFewFields
	}
	if len(fields[0]) == 0 || len(fields[1]) == 0 {
		return ErrEmptyField
	}
	return nil
}

func (p *lineParser) parseFastANI(line []byte) (T, error) {
	fields := p.splitTabs(line)
	if err := p.requireNames(fields, 5); err != nil {
		return T{}, err
	}
	rec := T{
		Format:    FormatFastANI,
		Query:     p.intern.Get(fields[0]),
		Reference: p.intern.Get(fields[1]),
		Metrics:   MetricANI | MetricDistance | MetricFragments,
	}
	if err := parseFloatInto(fields[2], &rec.ANI); err != nil {
		return T{}, err
	}
	if err := parseIntInto(fields[3], &rec.AlignedFragments); err != nil {
		return T{}, err
	}
	if err := parseIntInto(fields[4], &rec.TotalFragments); err != nil {
		return T{}, err
	}
	if rec.TotalFragments > 0 {
		rec.AlignFractionQuery = float64(rec.AlignedFragments) / float64(rec.TotalFragments) * 100
		rec.Metrics |= MetricAlignFractionQuery
	}
	rec.Distance = distanceFromANI(rec.ANI)
	return rec, nil
}

func (p *lineParser) parseMash(line []byte) (T, error) {
	fields := p.splitTabs(line)
	if err := p.requireNames(fields, 5); err != nil {
		return T{}, err
	}
	rec := T{
		Format:    FormatMash,
		Reference: p.intern.Get(fields[0]),
		Query:     p.intern.Get(fields[1]),
		Metrics:   MetricANI | MetricDistance | MetricPValue | MetricHashes,
	}
	if err := parseFloatInto(fields[2], &rec.Distance); err != nil {
		return T{}, err
	}
	if err := parseFloatInto(fields[3], &rec.PValue); err != nil {
		return T{}, err
	}
	var err error
	if rec.MatchingHashes, rec.TotalHashes, err = parseHashRatio(fields[4]); err != nil {
		return T{}, err
	}
	rec.ANI = aniFromDistance(rec.Distance)
	return rec, nil
}

// parseOptionalFloat parses an optional metric column, returning false if
// the column is absent or holds a missing value such as NA.
func parseOptionalFloat(fields [][]byte, i int, dst *float64) (bool, error) {
	if i >= len(fields) {
		return false, nil
	}
	f := bytes.TrimSpace(fields[i])
	if len(f) == 0 || isMissingMetric(f) {
		return false, nil
	}
	return true, parseFloatInto(f, dst)
}

// parsePositionalCommon parses the name and ANI columns shared by the
// positional BLAST/MUMmer and skani layouts; refFirst selects skani's
// reference-first column order.
func (p *lineParser) parsePositionalCommon(fields [][]byte, minFields int, refFirst bool) (T, error) {
	if err := p.requireNames(fields, minFields); err != nil {
		return T{}, err
	}
	rec := T{Format: p.format}
	a, b := p.intern.Get(fields[0]), p.intern.Get(fields[1])
	rec.Query, rec.Reference = a, b
	if refFirst {
		rec.Query, rec.Reference = b, a
	}
	ok, err := parseOptionalFloat(fields, 2, &rec.ANI)
	if err != nil {
		return T{}, err
	}
	if ok {
		rec.Distance = distanceFromANI(rec.ANI)
		rec.Metrics |= MetricANI | MetricDistance
	}
	return rec, nil
}

func (p *lineParser) parsePositionalBLAST(line []byte) (T, error) {
	fields := p.splitTabs(line)
	rec, err := p.parsePositionalCommon(fields, 3, false)
	if err != nil {
		return T{}, err
	}
	if err := setOptionalMetric(&rec, fields, 3, &rec.AlignFractionQuery, MetricAlignFractionQuery); err != nil {
		return T{}, err
	}
	if err := setOptionalMetric(&rec, fields, 4, &rec.AlignFractionRef, MetricAlignFractionRef); err != nil {
		return T{}, err
	}
	return rec, nil
}

func (p *lineParser) parsePositionalSkani(line []byte) (T, error) {
	fields := p.splitTabs(line)
	rec, err := p.parsePositionalCommon(fields, 5, true)
	if err != nil {
		return T{}, err
	}
	if err := setOptionalMetric(&rec, fields, 3, &rec.AlignFractionRef, MetricAlignFractionRef); err != nil {
		return T{}, err
	}
	if err := setOptionalMetric(&rec, fields, 4, &rec.AlignFractionQuery, MetricAlignFractionQuery); err != nil {
		return T{}, err
	}
	if len(fields) >= 6 {
		rec.RefName = p.intern.Get(fields[5])
	}
	if len(fields) >= 7 {
		rec.QueryName = p.intern.Get(fields[6])
	}
	return rec, nil
}

func setOptionalMetric(rec *T, fields [][]byte, i int, dst *float64, m Metrics) error {
	ok, err := parseOptionalFloat(fields, i, dst)
	if ok {
		rec.Metrics |= m
	}
	return err
}

// splitFields splits line using the parser's delimiter into p.fields, which
// is reused by subsequent calls.
func (p *lineParser) splitFields(line []byte) ([][]byte, error) {
	if p.delim == ',' {
		var err error
		p.fields, p.scratch, err = splitCSV(p.fields, p.scratch, line)
		return p.fields, err
	}
	return p.splitTabs(line), nil
}

func (p *lineParser) splitTabs(line []byte) [][]byte {
	p.fields = splitTabs(p.fields, line)
	return p.fields
}

// splitTabs splits b on tabs, appending the fields to dst[:0].
func splitTabs(dst [][]byte, b []byte) [][]byte {
	dst = dst[:0]
	for {
		i := bytes.IndexByte(b, '\t')
		if i < 0 {
			return append(dst, b)
		}
		dst = append(dst, b[:i])
		b = b[i+1:]
	}
}

// csvQuotesBalanced reports whether b ends outside of a quoted CSV field,
// i.e. whether a record that spans multiple lines is complete.
func csvQuotesBalanced(b []byte) bool {
	return bytes.Count(b, []byte{'"'})%2 == 0
}

// splitCSV splits a single RFC 4180 CSV record (which may contain newlines
// inside quoted fields) into dst[:0]. Unquoted fields alias b; quoted fields
// are unescaped into scratch, which is grown once to len(b) so that the
// returned fields remain valid until the next call.
func splitCSV(dst [][]byte, scratch, b []byte) ([][]byte, []byte, error) {
	dst = dst[:0]
	if cap(scratch) < len(b) {
		scratch = make([]byte, 0, len(b))
	}
	scratch = scratch[:0]
	for {
		if len(b) == 0 || b[0] != '"' {
			i := bytes.IndexByte(b, ',')
			if i < 0 {
				return append(dst, b), scratch, nil
			}
			dst = append(dst, b[:i])
			b = b[i+1:]
			continue
		}
		start := len(scratch)
		i := 1
		for {
			j := bytes.IndexByte(b[i:], '"')
			if j < 0 {
				return dst, scratch, fmt.Errorf("%w: unterminated quoted field", ErrInvalidCSV)
			}
			scratch = append(scratch, b[i:i+j]...)
			i += j + 1
			if i < len(b) && b[i] == '"' {
				scratch = append(scratch, '"')
				i++
				continue
			}
			break
		}
		dst = append(dst, scratch[start:len(scratch):len(scratch)])
		switch {
		case i == len(b):
			return dst, scratch, nil
		case b[i] == ',':
			b = b[i+1:]
		default:
			return dst, scratch, fmt.Errorf("%w: unexpected %q after quoted field", ErrInvalidCSV, b[i])
		}
	}
}

func parseHashRatio(b []byte) (int64, int64, error) {
	i := bytes.IndexByte(b, '/')
	if i <= 0 || i >= len(b)-1 {
		return 0, 0, fmt.Errorf("%w: hash ratio %q", ErrInvalidNumber, b)
	}
	var m, tot int64
	if err := parseIntInto(b[:i], &m); err != nil {
		return 0, 0, err
	}
	if err := parseIntInto(b[i+1:], &tot); err != nil {
		return 0, 0, err
	}
	return m, tot, nil
}

func parseFloatInto(b []byte, dst *float64) error {
	v, err := strconv.ParseFloat(string(b), 64)
	if err != nil {
		return fmt.Errorf("%w: %q is not a float", ErrInvalidNumber, b)
	}
	*dst = v
	return nil
}

func parseIntInto(b []byte, dst *int64) error {
	v, err := strconv.ParseInt(string(b), 10, 64)
	if err != nil {
		return fmt.Errorf("%w: %q is not an integer", ErrInvalidNumber, b)
	}
	*dst = v
	return nil
}
