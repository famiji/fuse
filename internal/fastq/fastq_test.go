package fastq

import (
	"compress/gzip"
	"os"
	"path/filepath"
	"testing"
)

const fastqContent = "@r1\nACGTACGTAC\n+\nIIIIIIIIII\n@r2\nTTTTTTTTTT\n+\nIIIIIIIIII\n"

func writeFile(t *testing.T, path, content string) {
	t.Helper()
	if err := os.WriteFile(path, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}
}

func TestInspect(t *testing.T) {
	dir := t.TempDir()
	fq := filepath.Join(dir, "reads.fastq")
	writeFile(t, fq, fastqContent)
	info := Inspect(fq)
	if info == nil || !info.IsFastq || info.MeanLen != 10 || info.IsLong {
		t.Fatalf("unexpected info: %+v", info)
	}

	fasta := filepath.Join(dir, "contigs.fa")
	writeFile(t, fasta, ">c1\nACGT\n")
	if Inspect(fasta) != nil {
		t.Error("expected nil for FASTA input")
	}
}

func TestInspectLongReads(t *testing.T) {
	dir := t.TempDir()
	fq := filepath.Join(dir, "ont.fastq")
	long := "ACGT"
	for i := 0; i < 600; i++ {
		long += "A"
	}
	writeFile(t, fq, "@r1\n"+long+"\n+\nIIIIIIIIII\n")
	info := Inspect(fq)
	if info == nil || !info.IsLong || info.MeanLen != len(long) {
		t.Fatalf("expected long reads, got %+v", info)
	}
}

func TestInspectGzip(t *testing.T) {
	dir := t.TempDir()
	fq := filepath.Join(dir, "reads.fastq.gz")
	f, err := os.Create(fq)
	if err != nil {
		t.Fatal(err)
	}
	gz := gzip.NewWriter(f)
	gz.Write([]byte(fastqContent))
	gz.Close()
	f.Close()
	if info := Inspect(fq); info == nil || !info.IsFastq || info.MeanLen != 10 {
		t.Fatalf("unexpected gzip info: %+v", info)
	}
}

func TestMateNames(t *testing.T) {
	cases := [][2]string{
		{"sample_R1.fastq.gz", "sample_R2.fastq.gz"},
		{"sample_R2.fastq.gz", "sample_R1.fastq.gz"},
		{"sample_1.fq", "sample_2.fq"},
		{"sample.1.fastq", "sample.2.fastq"},
		{"sample_R1_001.fastq.gz", "sample_R2_001.fastq.gz"},
	}
	for _, c := range cases {
		r1, r2 := c[0], c[1]
		if r2 == "" {
			continue
		}
		if got := FindR2Mate(r1); got != r2 {
			if got := FindR1Mate(r1); got != r2 {
				t.Errorf("mate of %s: got R2=%q R1=%q, want %s", r1, got, FindR1Mate(r1), r2)
			}
		}
		if got := FindR1Mate(r2); got != r1 {
			if got := FindR2Mate(r2); got != r1 {
				t.Errorf("mate of %s: got R1=%q R2=%q, want %s", r2, got, FindR2Mate(r2), r1)
			}
		}
	}
	if FindR2Mate("contigs.fa") != "" {
		t.Error("expected no mate for contigs.fa")
	}
}

func TestPrepareInputsConsolidatesMates(t *testing.T) {
	dir := t.TempDir()
	r1 := filepath.Join(dir, "sample_R1.fastq")
	r2 := filepath.Join(dir, "sample_R2.fastq")
	writeFile(t, r1, fastqContent)
	writeFile(t, r2, fastqContent)

	var msgs []string
	inputs := PrepareInputs([]string{r1}, false, func(s string) { msgs = append(msgs, s) })
	if len(inputs) != 1 || inputs[0].Mate != r2 {
		t.Fatalf("expected auto-detected mate, got %+v", inputs)
	}
	if len(msgs) != 1 {
		t.Errorf("expected one message, got %v", msgs)
	}

	// Both mates on the command line: consolidate onto R1, whichever order.
	inputs = PrepareInputs([]string{r2, r1}, false, func(string) {})
	if len(inputs) != 1 || inputs[0].File != r1 || inputs[0].Mate != r2 {
		t.Fatalf("expected consolidated input on R1, got %+v", inputs)
	}

	// --no-pairing keeps them separate
	inputs = PrepareInputs([]string{r1, r2}, true, func(string) {})
	if len(inputs) != 2 || inputs[0].Mate != "" || inputs[1].Mate != "" {
		t.Fatalf("expected two independent inputs, got %+v", inputs)
	}
}
