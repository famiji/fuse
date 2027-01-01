// Package summary provides summary table generation for Fuse.
// It combines multiple Fuse report files into a presence/absence matrix.
package summary

import (
	"bufio"
	"fmt"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
)

// Absent is the symbol for absent genes.
const Absent = "."

// FieldSep is the separator between multiple values in a cell.
const FieldSep = ";"

// Options controls summary table formatting and filtering.
type Options struct {
	UseIdentity bool // Use %IDENTITY instead of %COVERAGE
	Count       bool // Use hit counts (0, 1, 2, ...) instead of values
	NoPath      bool
	CSV         bool // Output with comma instead of tab
	MinID       float64
	MinIDSet    bool
	MinCov      float64
	MinCovSet   bool
	Samples     []string // Extra sample names to include (even with 0 hits), e.g. from --fofn
	Quiet       bool
}

// Generate reads multiple report files and produces a summary table.
func Generate(filenames []string, opts Options, w *bufio.Writer) error {
	sep := "\t"
	if opts.CSV {
		sep = ","
	}

	field := "%COVERAGE"
	if opts.UseIdentity {
		field = "%IDENTITY"
	}

	// Dutch mode: single report file, use its #FILE column as the sample key.
	dutchMode := len(filenames) == 1

	geneSet := make(map[string]bool)
	data := make(map[string]map[string][]map[string]string)
	var header []string

	for _, s := range opts.Samples {
		key := s
		if opts.NoPath {
			key = filepath.Base(s)
		}
		if data[key] == nil {
			data[key] = make(map[string][]map[string]string)
		}
	}

	seenFile := make(map[string]bool)
	for _, fname := range filenames {
		if seenFile[fname] {
			if !opts.Quiet {
				fmt.Fprintf(os.Stderr, "WARNING: Skipping duplicate file: %s\n", fname)
			}
			continue
		}
		seenFile[fname] = true
		if !dutchMode {
			if data[fname] == nil {
				data[fname] = make(map[string][]map[string]string)
			}
		}

		f, err := os.Open(fname)
		if err != nil {
			return fmt.Errorf("can't open '%s' to summarize: %w", fname, err)
		}

		scanner := bufio.NewScanner(f)
		scanner.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
		insep := ""
		for scanner.Scan() {
			line := scanner.Text()
			if insep == "" {
				if strings.Contains(line, "\t") {
					insep = "\t"
				} else {
					insep = ","
				}
			}
			cols := strings.Split(line, insep)
			if len(cols) == 0 {
				continue
			}
			if header == nil {
				header = cols
			}
			if strings.HasPrefix(cols[0], "#") {
				continue
			}

			file := fname
			if dutchMode {
				file = cols[0]
			}
			if opts.NoPath {
				cols[0] = filepath.Base(cols[0])
				if dutchMode {
					file = cols[0]
				}
			}

			row := make(map[string]string)
			for i := 0; i < len(cols) && i < len(header); i++ {
				row[header[i]] = cols[i]
			}

			if opts.MinIDSet {
				v, _ := strconv.ParseFloat(row["%IDENTITY"], 64)
				if v < opts.MinID {
					continue
				}
			}
			if opts.MinCovSet {
				v, _ := strconv.ParseFloat(row["%COVERAGE"], 64)
				if v < opts.MinCov {
					continue
				}
			}

			gene := row["GENE"]
			geneSet[gene] = true
			if data[file] == nil {
				data[file] = make(map[string][]map[string]string)
			}
			data[file][gene] = append(data[file][gene], row)
		}
		f.Close()
		if err := scanner.Err(); err != nil {
			return err
		}
	}

	// Sort genes
	var genes []string
	for g := range geneSet {
		genes = append(genes, g)
	}
	slices.Sort(genes)

	// Print header
	outHeader := []string{"#FILE", "NUM_FOUND"}
	outHeader = append(outHeader, genes...)
	fmt.Fprintln(w, strings.Join(outHeader, sep))

	// Sort sample/file names
	var names []string
	for n := range data {
		names = append(names, n)
	}
	slices.Sort(names)

	for _, name := range names {
		var present []string
		for _, gene := range genes {
			rows, exists := data[name][gene]
			if opts.Count {
				if exists {
					present = append(present, strconv.Itoa(len(rows)))
				} else {
					present = append(present, "0")
				}
				continue
			}
			if exists {
				var values []string
				for _, r := range rows {
					values = append(values, r[field])
				}
				present = append(present, strings.Join(values, FieldSep))
			} else {
				present = append(present, Absent)
			}
		}
		label := name
		if opts.NoPath {
			label = filepath.Base(label)
		}
		numFound := len(data[name])
		out := []string{label, strconv.Itoa(numFound)}
		out = append(out, present...)
		fmt.Fprintln(w, strings.Join(out, sep))
	}

	return nil
}
