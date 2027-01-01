package report

import (
	"encoding/json"
	"strings"
	"testing"

	"github.com/famiji/fuse/internal/blast"
	"github.com/famiji/fuse/internal/database"
)

func TestParseSeqID(t *testing.T) {
	db, gene, acc, res := database.ParseSeqID("ncbi~~~blaZ~~~NG_055999.1~~~BETA-LACTAM", "default")
	if db != "ncbi" || gene != "blaZ" || acc != "NG_055999.1" || res != "BETA-LACTAM" {
		t.Errorf("unexpected parse: %s %s %s %s", db, gene, acc, res)
	}
}

func TestMiniMap(t *testing.T) {
	if m := MiniMap(1, 100, 100, 0, nil); m != "===============" {
		t.Errorf("expected 15 '=' chars, got '%s' (len=%d)", m, len(m))
	}
	if m := MiniMap(1, 50, 100, 0, nil); len(m) != 15 {
		t.Errorf("expected length 15, got '%d' (%s)", len(m), m)
	}
	// Gap openings shorten the map to 14 columns and insert a '/'
	m := MiniMap(1, 100, 100, 1, nil)
	if len(m) != 15 || !strings.Contains(m, "/") {
		t.Errorf("expected 15 chars with '/', got '%s'", m)
	}
	// Stop codons are marked with '*'
	m = MiniMap(1, 100, 300, 0, []int{150})
	if m[7] != '*' && m[8] != '*' && m[9] != '*' {
		t.Errorf("expected a stop marker near the middle, got '%s'", m)
	}
}

func testHit() blast.Hit {
	return blast.Hit{
		QSeqID:   "contig1",
		QStart:   100,
		QEnd:     500,
		QLen:     1000,
		SSeqID:   "ncbi~~~blaZ~~~NG_055999.1~~~BETA-LACTAM",
		SStart:   1,
		SEnd:     846,
		SLen:     846,
		SStrand:  "plus",
		Strand:   "+",
		EValue:   "1e-100",
		Bitscore: "500",
		BitScore: 500,
		Length:   846,
		PIdent:   96.81,
		STitle:   "penicillin-hydrolyzing class A beta-lactamase BlaZ",
		QSeq:     strings.Repeat("A", 846),
	}
}

func TestFormatResult(t *testing.T) {
	hit := testHit()
	opts := ProcessOptions{FileName: "test.fa", DBName: "ncbi", DBType: "nucl", MinID: 80, MinCov: 80}
	r, ok := FormatResult(hit, opts)
	if !ok {
		t.Fatal("expected hit to pass filter")
	}
	if r.Gene != "blaZ" || r.Database != "ncbi" || r.Accession != "NG_055999.1" || r.Resistance != "BETA-LACTAM" {
		t.Errorf("unexpected result: %+v", r)
	}
	if r.Strand != "+" || r.PcCoverage != 100.0 {
		t.Errorf("unexpected strand/coverage: %s %.2f", r.Strand, r.PcCoverage)
	}
}

func TestFormatResultMinID(t *testing.T) {
	hit := testHit()
	hit.PIdent = 70
	opts := ProcessOptions{FileName: "test.fa", DBName: "ncbi", DBType: "prot", MinID: 80, MinCov: 80}
	if _, ok := FormatResult(hit, opts); ok {
		t.Error("expected hit to fail minid filter (protein/blastx)")
	}
}

func TestFormatResultMinCov(t *testing.T) {
	hit := testHit()
	hit.Length = 100
	opts := ProcessOptions{FileName: "test.fa", DBName: "ncbi", DBType: "nucl", MinID: 80, MinCov: 80}
	if _, ok := FormatResult(hit, opts); ok {
		t.Error("expected hit to fail mincov filter")
	}
}

// A long fusion hit (higher bitscore, low coverage) must not cull a
// full-length hit that passes the coverage filter.
func TestProcessHitsFilterBeforeCull(t *testing.T) {
	full := testHit()
	full.SSeqID = "card~~~aac(6')-Ib_1~~~ARO:3002597~~~AMINOGLYCOSIDE"
	full.SStart, full.SEnd, full.SLen = 1, 620, 620
	full.Length, full.PIdent, full.BitScore = 620, 100.0, 900
	full.QStart, full.QEnd = 1000, 1620
	full.QSeq = strings.Repeat("A", 620)

	fusion := testHit()
	fusion.SSeqID = "card~~~aac(6')-Ih/AAC(6')-Iid~~~ARO:1~~~AMINOGLYCOSIDE"
	fusion.SStart, fusion.SEnd, fusion.SLen = 1, 1200, 1200
	fusion.Length, fusion.PIdent, fusion.BitScore = 700, 99.0, 1300
	fusion.QStart, fusion.QEnd = 900, 1620
	fusion.QSeq = strings.Repeat("A", 700)

	opts := ProcessOptions{FileName: "test.fa", DBName: "card", DBType: "nucl", MinID: 80, MinCov: 80}
	res := ProcessHits([]blast.Hit{fusion, full}, opts)
	if len(res) != 1 || res[0].Gene != "aac(6')-Ib_1" {
		t.Fatalf("expected only full-length hit, got %+v", res)
	}
}

// When both hits pass the filters, the better-scoring envelope wins.
func TestProcessHitsEnvelopeCull(t *testing.T) {
	small := testHit()
	small.SSeqID = "ncbi~~~geneA~~~ACC1~~~"
	small.SStart, small.SEnd, small.SLen = 10, 110, 100
	small.Length, small.PIdent, small.BitScore = 100, 100.0, 500
	small.QStart, small.QEnd = 100, 200
	small.QSeq = strings.Repeat("A", 100)

	big := testHit()
	big.SSeqID = "ncbi~~~geneB~~~ACC2~~~"
	big.SStart, big.SEnd, big.SLen = 1, 300, 300
	big.Length, big.PIdent, big.BitScore = 300, 100.0, 900
	big.QStart, big.QEnd = 100, 400
	big.QSeq = strings.Repeat("A", 300)

	opts := ProcessOptions{FileName: "test.fa", DBName: "ncbi", DBType: "nucl", MinID: 80, MinCov: 80}
	res := ProcessHits([]blast.Hit{small, big}, opts)
	if len(res) != 1 || res[0].Gene != "geneB" {
		t.Fatalf("expected only the better envelope, got %+v", res)
	}
}

func TestHeaderAndLine(t *testing.T) {
	h := Header("\t", false)
	if !strings.HasPrefix(h, "#FILE\tSEQUENCE\t") || strings.Contains(h, "EVALUE") {
		t.Errorf("unexpected header: %s", h)
	}
	hs := Header(",", true)
	if !strings.HasSuffix(hs, ",EVALUE,BITSCORE") {
		t.Errorf("expected score columns in header: %s", hs)
	}

	hit := testHit()
	r, _ := FormatResult(hit, ProcessOptions{FileName: "test.fa", DBName: "ncbi", DBType: "nucl", MinID: 80, MinCov: 80})
	line := FormatLine(r, "\t", true)
	if !strings.Contains(line, "\t1e-100\t500") {
		t.Errorf("expected score columns in line: %s", line)
	}
}

func TestOutputFormats(t *testing.T) {
	hit := testHit()
	r, _ := FormatResult(hit, ProcessOptions{FileName: "test.fa", DBName: "ncbi", DBType: "nucl", MinID: 80, MinCov: 80})

	bed := FormatBED(r)
	if bed != "contig1\t99\t500\tblaZ\t97\t+" {
		t.Errorf("unexpected BED: %s", bed)
	}

	gff := FormatGFF(r, "test.fa", 1, "fuse:2.0.0", false)
	fields := strings.Split(gff, "\t")
	if len(fields) != 9 || fields[2] != "region" || fields[5] != "1e-100" || fields[6] != "+" {
		t.Errorf("unexpected GFF: %s", gff)
	}
	if !strings.Contains(gff, "ID=test.fa_1;Name=blaZ;database=ncbi;coverage=100.00;identity=96.81") {
		t.Errorf("unexpected GFF attributes: %s", gff)
	}
	if !strings.Contains(gff, "resistance=BETA-LACTAM") {
		t.Errorf("expected resistance attribute: %s", gff)
	}

	fa := FastaText(r, "nucl")
	if !strings.HasPrefix(fa, ">blaZ_contig1:100-500(+) file=test.fa database=ncbi coverage=100.00 identity=96.81 accession=NG_055999.1 ") {
		t.Errorf("unexpected FASTA header: %s", strings.SplitN(fa, "\n", 2)[0])
	}

	rec := JSONRecord(r, true)
	b, err := json.Marshal(rec)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(string(b), `"START":100`) || !strings.Contains(string(b), `"BITSCORE":500`) {
		t.Errorf("unexpected JSON record: %s", b)
	}

	if GFFEscape("a;b=c&d,e%f") != "a%3Bb%3Dc%26d%2Ce%25f" {
		t.Errorf("unexpected GFF escape: %s", GFFEscape("a;b=c&d,e%f"))
	}
}

func TestReverseComplement(t *testing.T) {
	if got := ReverseComplement("ACGTTT"); got != "AAACGT" {
		t.Errorf("expected AAACGT, got %s", got)
	}
}
