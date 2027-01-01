package summary

import (
	"bufio"
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

const reportA = `#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
a.fa	c1	1	100	+	blaZ	1-100/100	===============	0/0	100.00	99.00	ncbi	ACC1	prod	BETA-LACTAM
a.fa	c1	200	300	+	tetM	1-100/100	===============	0/0	100.00	95.00	ncbi	ACC2	prod	TETRACYCLINE
`

const reportB = `#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
b.fa	c2	1	100	+	blaZ	1-100/100	===============	0/0	80.00	81.00	ncbi	ACC1	prod	BETA-LACTAM
`

func writeReport(t *testing.T, dir, name, content string) string {
	t.Helper()
	p := filepath.Join(dir, name)
	if err := os.WriteFile(p, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}
	return p
}

func runGenerate(t *testing.T, files []string, opts Options) string {
	t.Helper()
	var buf bytes.Buffer
	w := bufio.NewWriter(&buf)
	if err := Generate(files, opts, w); err != nil {
		t.Fatal(err)
	}
	w.Flush()
	return buf.String()
}

func TestGenerate(t *testing.T) {
	dir := t.TempDir()
	a := writeReport(t, dir, "a.tab", reportA)
	b := writeReport(t, dir, "b.tab", reportB)

	out := runGenerate(t, []string{a, b}, Options{})
	lines := strings.Split(strings.TrimRight(out, "\n"), "\n")
	if lines[0] != "#FILE\tNUM_FOUND\tblaZ\ttetM" {
		t.Errorf("unexpected header: %s", lines[0])
	}
	if lines[1] != a+"\t2\t100.00\t100.00" {
		t.Errorf("unexpected row: %s", lines[1])
	}
	if lines[2] != b+"\t1\t80.00\t." {
		t.Errorf("unexpected row: %s", lines[2])
	}
}

func TestGenerateCount(t *testing.T) {
	dir := t.TempDir()
	a := writeReport(t, dir, "a.tab", reportA)
	out := runGenerate(t, []string{a}, Options{Count: true})
	if !strings.Contains(out, "a.fa\t2\t1\t1\n") {
		t.Errorf("expected counts (dutch mode), got:\n%s", out)
	}
}

func TestGenerateMinIDMinCov(t *testing.T) {
	dir := t.TempDir()
	a := writeReport(t, dir, "a.tab", reportA)
	b := writeReport(t, dir, "b.tab", reportB)
	out := runGenerate(t, []string{a, b}, Options{MinID: 90, MinIDSet: true})
	if strings.Contains(out, "81.00") {
		t.Errorf("expected b's blaZ hit filtered out by --minid 90:\n%s", out)
	}
	if !strings.Contains(out, "\t0\t.\t.\n") {
		t.Errorf("expected sample b with 0 hits:\n%s", out)
	}
	if !strings.Contains(out, "tetM") {
		t.Errorf("expected tetM in header:\n%s", out)
	}

	out = runGenerate(t, []string{a, b}, Options{MinID: 80, MinIDSet: true, MinCov: 90, MinCovSet: true})
	if strings.Contains(out, "80.00") || strings.Contains(out, "81.00") {
		t.Errorf("expected b filtered out by --mincov 90:\n%s", out)
	}
	if !strings.Contains(out, "100.00") {
		t.Errorf("expected a kept:\n%s", out)
	}
}

func TestGenerateSamples(t *testing.T) {
	dir := t.TempDir()
	a := writeReport(t, dir, "a.tab", reportA)
	out := runGenerate(t, []string{a}, Options{Samples: []string{"missing.fa", "a.fa"}})
	if !strings.Contains(out, "missing.fa\t0\t.\t.") {
		t.Errorf("expected 0-hit sample row:\n%s", out)
	}
}

func TestGenerateCSV(t *testing.T) {
	dir := t.TempDir()
	a := writeReport(t, dir, "a.tab", reportA)
	out := runGenerate(t, []string{a}, Options{CSV: true})
	if !strings.HasPrefix(out, "#FILE,NUM_FOUND,blaZ,tetM\n") {
		t.Errorf("expected CSV header:\n%s", out)
	}
}
