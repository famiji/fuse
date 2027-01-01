// Package report provides result processing and output formatting for Fuse.
package report

import (
	"bytes"
	"cmp"
	"encoding/json"
	"fmt"
	"path/filepath"
	"slices"
	"strconv"
	"strings"

	"github.com/famiji/fuse/internal/blast"
	"github.com/famiji/fuse/internal/database"
)

// Columns are the output column headers (without score columns).
var Columns = []string{
	"#FILE", "SEQUENCE", "START", "END", "STRAND", "GENE",
	"COVERAGE", "COVERAGE_MAP", "GAPS",
	"%COVERAGE", "%IDENTITY", "DATABASE", "ACCESSION",
	"PRODUCT", "RESISTANCE",
}

// ScoreColumns are appended to the output when --scores is used.
var ScoreColumns = []string{"EVALUE", "BITSCORE"}

// Result represents a single hit in the output.
type Result struct {
	File        string
	Sequence    string
	Start       int
	End         int
	Strand      string
	Gene        string
	Coverage    string
	CoverageMap string
	Gaps        string
	PcCoverage  float64
	PcIdentity  float64
	Database    string
	Accession   string
	Product     string
	Resistance  string
	EValue      string
	Bitscore    string
	QSeq        string
}

// ProcessOptions controls hit filtering and conversion.
type ProcessOptions struct {
	FileName string
	DBName   string
	DBType   string // "nucl" or "prot"
	MinID    float64
	MinCov   float64
	NoPath   bool
}

// Header returns the header line for TSV/CSV output.
func Header(sep string, scores bool) string {
	cols := Columns
	if scores {
		cols = append(slices.Clone(Columns), ScoreColumns...)
	}
	return strings.Join(cols, sep)
}

// FormatLine formats a Result as a tab, comma or other separated line.
func FormatLine(r *Result, sep string, scores bool) string {
	fields := []string{
		r.File,
		r.Sequence,
		strconv.Itoa(r.Start),
		strconv.Itoa(r.End),
		r.Strand,
		r.Gene,
		r.Coverage,
		r.CoverageMap,
		r.Gaps,
		fmt.Sprintf("%.2f", r.PcCoverage),
		fmt.Sprintf("%.2f", r.PcIdentity),
		r.Database,
		r.Accession,
		r.Product,
		r.Resistance,
	}
	if scores {
		fields = append(fields, r.EValue, r.Bitscore)
	}
	return strings.Join(fields, sep)
}

// FormatBED formats a Result as a BED6 line.
func FormatBED(r *Result) string {
	return strings.Join([]string{
		r.Sequence,
		strconv.Itoa(r.Start - 1),
		strconv.Itoa(r.End),
		r.Gene,
		fmt.Sprintf("%.0f", r.PcIdentity),
		r.Strand,
	}, "\t")
}

// GFFEscape percent-encodes characters that are special in GFF3 attributes.
func GFFEscape(s string) string {
	var sb strings.Builder
	for i := 0; i < len(s); i++ {
		c := s[i]
		switch c {
		case '%', ';', '=', '&', ',', '\t', '\r', '\n':
			fmt.Fprintf(&sb, "%%%02X", c)
		default:
			sb.WriteByte(c)
		}
	}
	return sb.String()
}

// FormatGFF formats a Result as a GFF3 region feature row (no trailing newline).
func FormatGFF(r *Result, idPrefix string, id int, source string, scores bool) string {
	attr := []string{
		fmt.Sprintf("ID=%s_%d", idPrefix, id),
		"Name=" + GFFEscape(r.Gene),
		"database=" + GFFEscape(r.Database),
		fmt.Sprintf("coverage=%.2f", r.PcCoverage),
		fmt.Sprintf("identity=%.2f", r.PcIdentity),
	}
	if r.Accession != "" {
		attr = append(attr, "accession="+GFFEscape(r.Accession))
	}
	if r.Product != "" {
		attr = append(attr, "product="+GFFEscape(r.Product))
	}
	if r.Resistance != "" {
		attr = append(attr, "resistance="+GFFEscape(r.Resistance))
	}
	if scores {
		attr = append(attr, "evalue="+r.EValue, "bitscore="+r.Bitscore)
	}
	return strings.Join([]string{
		r.Sequence,
		source,
		"region",
		strconv.Itoa(r.Start),
		strconv.Itoa(r.End),
		r.EValue,
		r.Strand,
		".",
		strings.Join(attr, ";"),
	}, "\t")
}

// round2 returns the value rounded to two decimal places, as a float.
func round2(v float64) float64 {
	f, err := strconv.ParseFloat(fmt.Sprintf("%.2f", v), 64)
	if err != nil {
		return v
	}
	return f
}

// JSONRecord builds the JSON object for one result.
func JSONRecord(r *Result, scores bool) map[string]any {
	rec := map[string]any{
		"FILE":         r.File,
		"SEQUENCE":     r.Sequence,
		"START":        r.Start,
		"END":          r.End,
		"STRAND":       r.Strand,
		"GENE":         r.Gene,
		"COVERAGE":     r.Coverage,
		"COVERAGE_MAP": r.CoverageMap,
		"GAPS":         r.Gaps,
		"%COVERAGE":    round2(r.PcCoverage),
		"%IDENTITY":    round2(r.PcIdentity),
		"DATABASE":     r.Database,
		"ACCESSION":    r.Accession,
		"PRODUCT":      r.Product,
		"RESISTANCE":   r.Resistance,
	}
	if scores {
		rec["EVALUE"] = r.EValue
		v, err := strconv.ParseFloat(r.Bitscore, 64)
		if err != nil {
			v = 0
		}
		rec["BITSCORE"] = v
	}
	return rec
}

// marshalJSON encodes v without HTML escaping and without a trailing newline.
func marshalJSON(v any) []byte {
	var buf bytes.Buffer
	enc := json.NewEncoder(&buf)
	enc.SetEscapeHTML(false)
	_ = enc.Encode(v)
	return bytes.TrimRight(buf.Bytes(), "\n")
}

// MarshalJSON renders JSON records in the pretty, canonical layout used by
// ABRicate: three-space indentation, sorted keys and " : " key separators.
func MarshalJSON(records []map[string]any) []byte {
	if len(records) == 0 {
		return []byte("[]\n")
	}
	var sb strings.Builder
	sb.WriteString("[\n")
	for i, rec := range records {
		sb.WriteString("   {\n")
		keys := make([]string, 0, len(rec))
		for k := range rec {
			keys = append(keys, k)
		}
		slices.Sort(keys)
		for j, k := range keys {
			sb.WriteString("      ")
			sb.Write(marshalJSON(k))
			sb.WriteString(" : ")
			sb.Write(marshalJSON(rec[k]))
			if j < len(keys)-1 {
				sb.WriteByte(',')
			}
			sb.WriteByte('\n')
		}
		sb.WriteString("   }")
		if i < len(records)-1 {
			sb.WriteByte(',')
		}
		sb.WriteByte('\n')
	}
	sb.WriteString("]\n")
	return []byte(sb.String())
}

// complement maps a nucleotide to its complement, preserving case.
func complement(c byte) byte {
	switch c {
	case 'A':
		return 'T'
	case 'T':
		return 'A'
	case 'C':
		return 'G'
	case 'G':
		return 'C'
	case 'a':
		return 't'
	case 't':
		return 'a'
	case 'c':
		return 'g'
	case 'g':
		return 'c'
	}
	return c
}

// ReverseComplement returns the reverse complement with the same case.
func ReverseComplement(s string) string {
	out := make([]byte, len(s))
	for i := 0; i < len(s); i++ {
		out[len(s)-1-i] = complement(s[i])
	}
	return string(out)
}

// FastaText formats a Result as a FASTA record (header line plus wrapped sequence).
func FastaText(r *Result, dbtype string) string {
	seq := strings.ReplaceAll(r.QSeq, "-", "")
	if dbtype == "nucl" && r.Strand == "-" {
		seq = ReverseComplement(seq)
	}
	seqid := fmt.Sprintf("%s_%s:%d-%d(%s)", r.Gene, r.Sequence, r.Start, r.End, r.Strand)
	desc := []string{
		"file=" + r.File,
		"database=" + r.Database,
		fmt.Sprintf("coverage=%.2f", r.PcCoverage),
		fmt.Sprintf("identity=%.2f", r.PcIdentity),
	}
	if r.Accession != "" {
		desc = append(desc, "accession="+r.Accession)
	}
	if r.Product != "" {
		desc = append(desc, r.Product)
	}
	var sb strings.Builder
	fmt.Fprintf(&sb, ">%s %s\n", seqid, strings.Join(desc, " "))
	for i := 0; i < len(seq); i += 60 {
		end := i + 60
		if end > len(seq) {
			end = len(seq)
		}
		sb.WriteString(seq[i:end])
		sb.WriteByte('\n')
	}
	return sb.String()
}

// MiniMap creates a visual representation of the hit coverage.
// The width is 15 columns, or 14 (with a '/' gap marker in the middle) when
// the hit has gap openings. Positions in stops are marked with '*'.
func MiniMap(x, y, l, broken int, stops []int) string {
	width := 15
	if broken > 0 {
		width = 14
	}
	scale := float64(l) / float64(width)
	if scale == 0 {
		scale = 1
	}
	xScaled := int(float64(x) / scale)
	yScaled := int(float64(y) / scale)

	stopIdx := make(map[int]bool)
	for _, pos := range stops {
		idx := int(float64(pos) / scale)
		if idx >= width {
			idx = width - 1
		}
		stopIdx[idx] = true
	}

	var sb strings.Builder
	for i := 0; i < width; i++ {
		switch {
		case stopIdx[i]:
			sb.WriteByte('*')
		case i >= xScaled && i <= yScaled:
			sb.WriteByte('=')
		default:
			sb.WriteByte('.')
		}
		if broken > 0 && i == width/2 {
			sb.WriteByte('/')
		}
	}
	return sb.String()
}

// FormatResult converts a BLAST hit into a Result row, applying the
// --minid and --mincov filters.
func FormatResult(hit blast.Hit, opts ProcessOptions) (*Result, bool) {
	if hit.PIdent < opts.MinID {
		return nil, false
	}

	pccov := 100.0 * float64(hit.Length-hit.Gaps) / float64(hit.SLen)
	if pccov < opts.MinCov {
		return nil, false
	}

	db, gene, acc, resistance := database.ParseSeqID(hit.SSeqID, opts.DBName)

	product := hit.STitle
	if product == "" {
		product = "n/a"
	}
	product = strings.ReplaceAll(product, ",", "")
	product = strings.ReplaceAll(product, "\t", "")
	if strings.Contains(product, database.IDSeparator) {
		if i := strings.IndexAny(product, " \t"); i >= 0 {
			product = strings.TrimLeft(product[i:], " \t")
		}
	}

	var stops []int
	if opts.DBType == "prot" && strings.Contains(hit.QSeq, "*") {
		qlenAln := len(hit.QSeq)
		span := hit.SEnd - hit.SStart + 1
		for i := 0; i < len(hit.QSeq); i++ {
			if hit.QSeq[i] != '*' {
				continue
			}
			spos := hit.SStart + i*span/qlenAln
			if spos < hit.SLen {
				stops = append(stops, spos)
			}
		}
	}

	miniMap := MiniMap(hit.SStart, hit.SEnd, hit.SLen, hit.GapOpen, stops)

	file := opts.FileName
	if opts.NoPath {
		file = filepath.Base(file)
	}

	strand := hit.Strand
	if strand == "" {
		strand = "+"
		if hit.SStrand == "minus" {
			strand = "-"
		}
	}

	return &Result{
		File:        file,
		Sequence:    hit.QSeqID,
		Start:       hit.QStart,
		End:         hit.QEnd,
		Strand:      strand,
		Gene:        gene,
		Coverage:    fmt.Sprintf("%d-%d/%d", hit.SStart, hit.SEnd, hit.SLen),
		CoverageMap: miniMap,
		Gaps:        fmt.Sprintf("%d/%d", hit.GapOpen, hit.Gaps),
		PcCoverage:  pccov,
		PcIdentity:  hit.PIdent,
		Database:    db,
		Accession:   acc,
		Product:     product,
		Resistance:  resistance,
		EValue:      hit.EValue,
		Bitscore:    hit.Bitscore,
		QSeq:        hit.QSeq,
	}, true
}

type candidate struct {
	r        Result
	qseqid   string
	qstart   int
	qend     int
	bitscore float64
	pccov    float64
	pident   float64
	gene     string
}

// ProcessHits filters, envelope-culls and sorts BLAST hits, converting them
// into output results.
//
// Filtering (--minid and --mincov) happens before envelope culling, and
// culling keeps the best-scoring hit for each overlapping envelope on the same
// query sequence. This avoids a weaker full-length hit being discarded in
// favour of a higher-scoring fusion hit that does not pass the filters.
func ProcessHits(hits []blast.Hit, opts ProcessOptions) []Result {
	var cands []candidate
	for _, hit := range hits {
		r, ok := FormatResult(hit, opts)
		if !ok {
			continue
		}
		cands = append(cands, candidate{
			r:        *r,
			qseqid:   hit.QSeqID,
			qstart:   hit.QStart,
			qend:     hit.QEnd,
			bitscore: hit.BitScore,
			pccov:    r.PcCoverage,
			pident:   r.PcIdentity,
			gene:     r.Gene,
		})
	}

	slices.SortStableFunc(cands, func(a, b candidate) int {
		if c := cmp.Compare(b.bitscore, a.bitscore); c != 0 {
			return c
		}
		if c := cmp.Compare(b.pccov, a.pccov); c != 0 {
			return c
		}
		if c := cmp.Compare(b.pident, a.pident); c != 0 {
			return c
		}
		return cmp.Compare(a.gene, b.gene)
	})

	kept := make(map[string][]candidate)
	var out []candidate
	for _, c := range cands {
		dominated := false
		for _, k := range kept[c.qseqid] {
			if k.qstart <= c.qstart && c.qend <= k.qend {
				dominated = true
				break
			}
		}
		if dominated {
			continue
		}
		kept[c.qseqid] = append(kept[c.qseqid], c)
		out = append(out, c)
	}

	slices.SortStableFunc(out, func(a, b candidate) int {
		if c := cmp.Compare(a.qseqid, b.qseqid); c != 0 {
			return c
		}
		return cmp.Compare(a.qstart, b.qstart)
	})

	results := make([]Result, 0, len(out))
	for _, c := range out {
		results = append(results, c.r)
	}
	return results
}
