// Package fastq provides FASTQ detection and paired-end mate discovery for
// read input (used by the KMA path).
package fastq

import (
	"bufio"
	"compress/bzip2"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"strings"
)

// Info describes a FASTQ input file.
type Info struct {
	IsFastq bool
	MeanLen int
	IsLong  bool // true for long reads (mean length > 500 bp, e.g. ONT)
}

// Input is one prepared input file with its optional paired mate.
type Input struct {
	File string
	Mate string
	FQ   *Info
}

// Inspect returns FASTQ information for file, or nil if the file is not FASTQ.
// It peeks at up to 100 records to estimate the mean read length.
func Inspect(file string) *Info {
	fi, err := os.Stat(file)
	if err != nil || !fi.Mode().IsRegular() {
		return nil
	}
	f, err := os.Open(file)
	if err != nil {
		return nil
	}
	defer f.Close()

	var r io.Reader = f
	lower := strings.ToLower(file)
	switch {
	case strings.HasSuffix(lower, ".gz"):
		gz, err := gzip.NewReader(f)
		if err != nil {
			return nil
		}
		defer gz.Close()
		r = gz
	case strings.HasSuffix(lower, ".bz2"):
		r = bzip2.NewReader(f)
	}

	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 0, 64*1024), 64*1024*1024)

	// First non-blank line must start with '@'
	found := false
	for sc.Scan() {
		if strings.TrimSpace(sc.Text()) == "" {
			continue
		}
		if !strings.HasPrefix(sc.Text(), "@") {
			return nil
		}
		found = true
		break
	}
	if !found {
		return nil
	}

	n, total := 0, 0
	// First record: sequence line follows the header
	if sc.Scan() {
		total += len(removeSpace(sc.Text()))
		n++
		sc.Scan() // '+'
		sc.Scan() // quality
	}
	// Up to 100 records in total
	for n < 100 && sc.Scan() {
		if !sc.Scan() {
			break
		}
		total += len(removeSpace(sc.Text()))
		n++
		sc.Scan() // '+'
		sc.Scan() // quality
	}
	if n == 0 {
		return nil
	}
	mean := int(float64(total)/float64(n) + 0.5)
	return &Info{IsFastq: true, MeanLen: mean, IsLong: mean > 500}
}

func removeSpace(s string) string {
	return strings.Map(func(r rune) rune {
		switch r {
		case ' ', '\t', '\r', '\n', '\v', '\f':
			return -1
		}
		return r
	}, s)
}

var (
	reR2 = regexp.MustCompile(`(?i)^(.+?)([_\.-]R?)1([_\.-]001)?(\.(?:fastq|fq)(?:\.(?:gz|bz2))?)$`)
	reR1 = regexp.MustCompile(`(?i)^(.+?)([_\.-]R?)2([_\.-]001)?(\.(?:fastq|fq)(?:\.(?:gz|bz2))?)$`)
)

// FindR2Mate derives the R2 filename from an R1 filename, or "" if the name
// does not look like a mate pair.
func FindR2Mate(file string) string {
	m := reR2.FindStringSubmatch(file)
	if m == nil {
		return ""
	}
	r2 := m[1] + m[2] + "2" + m[3] + m[4]
	if r2 != file {
		return r2
	}
	return ""
}

// FindR1Mate derives the R1 filename from an R2 filename, or "" if the name
// does not look like a mate pair.
func FindR1Mate(file string) string {
	m := reR1.FindStringSubmatch(file)
	if m == nil {
		return ""
	}
	r1 := m[1] + m[2] + "1" + m[3] + m[4]
	if r1 != file {
		return r1
	}
	return ""
}

// absPath resolves an existing path to its absolute, symlink-free form, or
// returns "" if the path cannot be resolved.
func absPath(p string) string {
	ap, err := filepath.Abs(p)
	if err != nil {
		return ""
	}
	if rp, err := filepath.EvalSymlinks(ap); err == nil {
		return rp
	}
	return ""
}

func readableFile(p string) bool {
	f, err := os.Open(p)
	if err != nil {
		return false
	}
	f.Close()
	return true
}

// PrepareInputs expands the input list, auto-detecting R2 mates of paired-end
// FASTQ files and consolidating them unless noPairing is set.
func PrepareInputs(files []string, noPairing bool, msg func(string)) []Input {
	if noPairing {
		out := make([]Input, 0, len(files))
		for _, f := range files {
			out = append(out, Input{File: f, FQ: Inspect(f)})
		}
		return out
	}

	inArgv := make(map[string]bool)
	for _, f := range files {
		inArgv[f] = true
		if ap := absPath(f); ap != "" {
			inArgv[ap] = true
		}
	}

	skip := make(map[string]bool)
	var out []Input
	for _, f := range files {
		ap := absPath(f)
		if skip[f] || skip[ap] {
			continue
		}
		// If the user passed both R2 and R1 (in either order), skip R2 here;
		// R1 will consolidate it.
		if r1 := FindR1Mate(f); r1 != "" {
			if inArgv[r1] || (absPath(r1) != "" && inArgv[absPath(r1)]) {
				continue
			}
		}

		fq := Inspect(f)
		mate := ""
		if fq != nil && !fq.IsLong {
			if r2 := FindR2Mate(f); r2 != "" && readableFile(r2) {
				r2ap := absPath(r2)
				if inArgv[r2] || (r2ap != "" && inArgv[r2ap]) {
					msg(fmt.Sprintf("Consolidated paired-end reads: %s + %s (use --no-pairing to process separately)", f, r2))
					skip[r2] = true
					if r2ap != "" {
						skip[r2ap] = true
					}
				} else {
					msg(fmt.Sprintf("Auto-detected paired-end mate: %s (use --no-pairing to disable)", r2))
				}
				mate = r2
			}
		}
		out = append(out, Input{File: f, Mate: mate, FQ: fq})
	}
	return out
}
