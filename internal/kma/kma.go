// Package kma provides KMA-based database matching for raw FASTQ input.
package kma

import (
	"bufio"
	"errors"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strconv"

	"github.com/famiji/fuse/internal/fastq"
)

// Result describes the outcome of a KMA run.
type Result struct {
	FSA       string // KMA consensus sequences (FASTA)
	TmpDir    string // temporary directory owned by the caller
	SkipBlast bool   // true when no templates matched
}

// Run maps reads to a KMA index of the database and returns the consensus
// FASTA of matched templates for BLAST screening.
func Run(file, mate string, fq *fastq.Info, dbPath, dbName, dbtype string, threads int, quiet bool) (*Result, error) {
	if dbtype == "prot" {
		return nil, fmt.Errorf("FASTQ input via KMA is only supported for nucleotide databases (not protein DB '%s' or --translated). Please assemble your reads first.", dbName)
	}
	kmaPath, err := exec.LookPath("kma")
	if err != nil {
		return nil, fmt.Errorf("Could not find 'kma'. Please install it and ensure it is in the PATH.")
	}
	kmaDB := dbPath + ".kma"
	if _, err := os.Stat(kmaDB + ".comp.b"); err != nil {
		return nil, fmt.Errorf("KMA index not found: %s (please try: fuse --setupdb)", kmaDB)
	}

	tmpdir, err := os.MkdirTemp("", "fuse-kma-*")
	if err != nil {
		return nil, err
	}
	prefix := filepath.Join(tmpdir, "kma_out")

	var args []string
	t := strconv.Itoa(threads)
	if fq.IsLong {
		msg(quiet, fmt.Sprintf("KMA: detected long/ONT reads (mean length %d bp) — using Nanopore preset (-ont -bcNano -mp 20 -md 5)", fq.MeanLen))
		args = []string{"-i", file, "-t_db", kmaDB, "-o", prefix, "-t", t,
			"-ont", "-bcNano", "-mp", "20", "-md", "5", "-1t1", "-ef"}
	} else if mate != "" {
		msg(quiet, fmt.Sprintf("KMA: mapping paired-end Illumina reads (mean length %d bp): %s + %s", fq.MeanLen, file, mate))
		args = []string{"-ipe", file, mate, "-t_db", kmaDB, "-o", prefix, "-t", t,
			"-cge", "-1t1", "-ef"}
	} else {
		msg(quiet, fmt.Sprintf("KMA: mapping single-end Illumina reads (mean length %d bp): %s", fq.MeanLen, file))
		args = []string{"-i", file, "-t_db", kmaDB, "-o", prefix, "-t", t,
			"-cge", "-1t1", "-ef"}
	}

	cmd := exec.Command(kmaPath, args...)
	cmd.Stdout = os.Stdout
	cmd.Stderr = os.Stderr
	if err := cmd.Run(); err != nil {
		os.RemoveAll(tmpdir)
		code := 1
		var ee *exec.ExitError
		if errors.As(err, &ee) {
			code = ee.ExitCode()
		}
		return nil, fmt.Errorf("KMA exited with error code %d on '%s'", code, file)
	}

	fsa := prefix + ".fsa"
	n := countRecords(fsa)
	if n == 0 {
		msg(quiet, fmt.Sprintf("KMA: 0 templates matched in %s", file))
		return &Result{FSA: fsa, TmpDir: tmpdir, SkipBlast: true}, nil
	}
	msg(quiet, fmt.Sprintf("KMA: matched %d template(s) in %s — screening KMA consensus sequences with BLAST", n, file))
	return &Result{FSA: fsa, TmpDir: tmpdir}, nil
}

func countRecords(path string) int {
	f, err := os.Open(path)
	if err != nil {
		return 0
	}
	defer f.Close()
	n := 0
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
	for sc.Scan() {
		line := sc.Text()
		if len(line) > 0 && line[0] == '>' {
			n++
		}
	}
	return n
}

func msg(quiet bool, s string) {
	if !quiet {
		fmt.Fprintln(os.Stderr, s)
	}
}
