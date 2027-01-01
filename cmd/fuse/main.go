// Fuse: Mass screening of contigs for antimicrobial resistance or virulence
// genes.
package main

import (
	"bufio"
	"flag"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"sync"

	"github.com/famiji/fuse/internal/blast"
	"github.com/famiji/fuse/internal/database"
	"github.com/famiji/fuse/internal/fasta"
	"github.com/famiji/fuse/internal/fastq"
	"github.com/famiji/fuse/internal/kma"
	"github.com/famiji/fuse/internal/report"
	"github.com/famiji/fuse/internal/seqio"
	"github.com/famiji/fuse/internal/summary"
)

// Version of Fuse
const Version = "2.0.0"

var outFmtNames = []string{"tsv", "csv", "bed", "gff", "gffseq", "json", "fasta"}

func main() {
	// Options
	var (
		debug      bool
		quiet      bool
		check      bool
		setupdb    bool
		list       bool
		summary_   bool
		identity   bool
		count      bool
		noheader   bool
		csv        bool
		nopath     bool
		version    bool
		scores     bool
		translated bool
		noPairing  bool
		threads    int
		jobs       int
		minid      float64
		mincov     float64
		datadir    string
		db         string
		fofn       string
		outfmt     string
		dbFasta    string
	)

	flag.BoolVar(&debug, "debug", false, "Verbose debug output")
	flag.BoolVar(&quiet, "quiet", false, "Quiet mode, no stderr output")
	flag.BoolVar(&check, "check", false, "Check dependencies are installed")
	flag.BoolVar(&setupdb, "setupdb", false, "Format all the BLAST and KMA databases")
	flag.BoolVar(&list, "list", false, "List included databases")
	flag.BoolVar(&summary_, "summary", false, "Summarize multiple reports into a table")
	flag.BoolVar(&identity, "identity", false, "Use %IDENTITY instead of %COVERAGE in summary table")
	flag.BoolVar(&count, "count", false, "Use hit count (0, 1, 2, ...) instead of %COVERAGE in summary table")
	flag.BoolVar(&noheader, "noheader", false, "Suppress column header row")
	flag.BoolVar(&csv, "csv", false, "Output CSV instead of TSV")
	flag.BoolVar(&nopath, "nopath", false, "Strip filename paths from FILE column")
	flag.BoolVar(&version, "version", false, "Print version and exit")
	flag.BoolVar(&scores, "scores", false, "Append EVALUE and BITSCORE columns to output")
	flag.BoolVar(&translated, "translated", false, "Translate query and search protein version of DB (blastx)")
	flag.BoolVar(&noPairing, "no-pairing", false, "Do not auto-pair or consolidate R1/R2 FASTQ files for KMA")
	flag.IntVar(&threads, "threads", 1, "Use this many BLAST+/KMA threads")
	flag.IntVar(&jobs, "jobs", 1, "Run this many files in parallel (increasing --jobs usually speeds up more than --threads)")
	flag.Float64Var(&minid, "minid", 80, "Minimum %identity")
	flag.Float64Var(&mincov, "mincov", 80, "Minimum %coverage")
	flag.StringVar(&datadir, "datadir", defaultDataDir(), "Databases folder")
	flag.StringVar(&db, "db", "ncbi", "Database to use")
	flag.StringVar(&dbFasta, "db-fasta", "", "Custom FASTA file to use as temporary BLAST database")
	flag.StringVar(&fofn, "fofn", "", "Run on files listed in this file")
	flag.StringVar(&outfmt, "outfmt", "tsv", "Output format: "+strings.Join(outFmtNames, " "))
	flag.Usage = printUsage
	flag.Parse()

	if version {
		fmt.Printf("fuse %s\n", Version)
		return
	}

	// Which options were explicitly provided on the command line?
	setFlags := make(map[string]bool)
	flag.Visit(func(f *flag.Flag) { setFlags[f.Name] = true })
	minidSet := setFlags["minid"]
	mincovSet := setFlags["mincov"]
	dbSet := setFlags["db"]

	// Validate options
	if threads < 1 {
		fatal("Invalid --threads option, must be 1 or higher")
	}
	if jobs < 1 {
		fatal("Invalid --jobs option, must be 1 or higher")
	}
	if minid <= 0 || minid > 100 {
		fatal("--minid must be between 1 and 100")
	}
	if mincov < 0 || mincov > 100 {
		fatal("--mincov must be between 0 and 100")
	}
	if csv {
		outfmt = "csv"
	}
	if !slices.Contains(outFmtNames, outfmt) {
		fatal(fmt.Sprintf("Invalid --outfmt '%s' (need: %s)", outfmt, strings.Join(outFmtNames, " ")))
	}

	args := flag.Args()

	// --fofn: either the list of input files, or the sample list for --summary
	var fofnSamples []string
	if fofn != "" {
		files, err := readFofn(fofn)
		if err != nil {
			fatal(err.Error())
		}
		if summary_ && len(args) >= 1 {
			msg(quiet, fmt.Sprintf("Using --fofn '%s' as sample list for --summary (including 0-hit samples).", fofn))
			fofnSamples = files
		} else {
			msg(quiet, "Using files from --fofn and ignoring any provided on the command line.")
			args = files
		}
	}

	if identity {
		msg(quiet, "Using %IDENTITY for the summary table instead of %COVERAGE")
	}

	// Summary mode
	if summary_ {
		if outfmt != "tsv" && outfmt != "csv" {
			fatal("--summary only supports --outfmt tsv or csv")
		}
		if len(args) < 1 {
			fatal("--summary needs >=1 fuse output files")
		}
		if minidSet || mincovSet {
			var parts []string
			if minidSet {
				parts = append(parts, "--minid "+strconv.FormatFloat(minid, 'g', -1, 64))
			}
			if mincovSet {
				parts = append(parts, "--mincov "+strconv.FormatFloat(mincov, 'g', -1, 64))
			}
			msg(quiet, "Filtering summary by", strings.Join(parts, " and "), "(note: can only tighten thresholds already in input)")
		}
		w := bufio.NewWriter(os.Stdout)
		err := summary.Generate(args, summary.Options{
			UseIdentity: identity,
			Count:       count,
			NoPath:      nopath,
			CSV:         outfmt == "csv",
			MinID:       minid,
			MinIDSet:    minidSet,
			MinCov:      mincov,
			MinCovSet:   mincovSet,
			Samples:     fofnSamples,
			Quiet:       quiet,
		}, w)
		if err != nil {
			fatal(err.Error())
		}
		w.Flush()
		return
	}

	// --check
	if check {
		msg(quiet, "Checking that BLAST+ tools are installed:")
		requireExe("blastn", "blastx", "makeblastdb", "blastdbcmd")
		msg(quiet, "OK.")
		return
	}

	requireExe("blastn", "blastx", "makeblastdb", "blastdbcmd")

	// --list / --setupdb
	if list || setupdb {
		if setupdb {
			msg(quiet, "Setting up databases in", datadir)
			if err := database.SetupAllDatabases(datadir, quiet); err != nil {
				fatal(err.Error())
			}
		}
		dbs, err := database.ListDatabases(datadir)
		if err != nil {
			fatal(err.Error())
		}
		sep := "\t"
		if outfmt == "csv" {
			sep = ","
		}
		if len(dbs) > 0 {
			fmt.Println(strings.Join([]string{"DATABASE", "VERSION", "SEQUENCES", "DBTYPE"}, sep))
			for _, d := range dbs {
				fmt.Println(strings.Join([]string{d.Name, d.Version, strconv.Itoa(d.Sequences), d.DBType}, sep))
			}
		} else {
			msg(quiet, "No databases found in", datadir)
		}
		return
	}

	if len(args) == 0 {
		printUsage()
		os.Exit(1)
	}

	// Locate the database
	datadirAbs, err := filepath.Abs(datadir)
	if err != nil {
		fatal(err.Error())
	}
	var dbPath string
	if dbFasta != "" {
		if dbSet {
			fatal("Cannot specify both --db and --db-fasta")
		}
		if fi, err := os.Stat(dbFasta); err != nil || fi.IsDir() {
			fatal(fmt.Sprintf("Could not read --db-fasta '%s'", dbFasta))
		}
		tempDir, err := os.MkdirTemp("", "fuse-db-*")
		if err != nil {
			fatal(err.Error())
		}
		defer os.RemoveAll(tempDir)
		db = filepath.Base(dbFasta)
		dbPath = filepath.Join(tempDir, "sequences")
		if err := copyFile(dbFasta, dbPath); err != nil {
			fatal(fmt.Sprintf("Could not copy '%s' to '%s'", dbFasta, dbPath))
		}
		if err := database.MakeBlastDatabaseWith(dbPath, db, database.DBOptions{Translated: translated, Quiet: quiet}); err != nil {
			fatal(err.Error())
		}
	} else {
		dbPath = filepath.Join(datadirAbs, db, "sequences")
	}

	dbInfo, err := database.GetDBInfo(dbPath)
	if err != nil {
		fatal("BLAST database not found: " + dbPath)
	}
	if translated {
		if dbInfo.DBType == "prot" {
			msg(quiet, fmt.Sprintf("Database '%s' is already protein; using blastx.", db))
		} else {
			dbPath = dbPath + ".aa"
			dbInfo, err = database.GetDBInfo(dbPath)
			if err != nil {
				fatal(fmt.Sprintf("Translated BLAST database not found: %s (please try: fuse --setupdb)", dbPath))
			}
		}
	}
	msg(quiet, fmt.Sprintf("Using %s database %s: %d sequences - %s",
		dbInfo.DBType, db, dbInfo.Sequences, dbInfo.Date))
	meta := database.LoadMetadata(filepath.Dir(dbPath))
	for _, kv := range database.MetadataFields(meta) {
		msg(quiet, kv[0]+":", kv[1])
	}

	// Output separator and header
	sep := "\t"
	if outfmt == "csv" {
		sep = ","
	}
	switch outfmt {
	case "tsv", "csv":
		if !noheader {
			fmt.Println(report.Header(sep, scores))
		}
	case "gff", "gffseq":
		if !noheader {
			fmt.Println("##gff-version 3")
		}
	}

	inputs := fastq.PrepareInputs(args, noPairing, func(s string) { msg(quiet, s) })

	type fileOutcome struct {
		err       error
		hits      []report.Result
		queryRecs []fasta.Record
		skipBlast bool
	}
	outcomes := make([]fileOutcome, len(inputs))

	// Process inputs, up to --jobs in parallel. Results are kept per input
	// index so output stays in input order.
	njobs := min(jobs, len(inputs))
	var wg sync.WaitGroup
	indexCh := make(chan int)
	for w := 0; w < njobs; w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for idx := range indexCh {
				in := inputs[idx]
				file := in.File
				msg(quiet, "Processing:", file)

				if fi, err := os.Stat(file); err != nil || fi.IsDir() {
					outcomes[idx].err = fmt.Errorf("'%s' does not exist, or is unreadable", file)
					continue
				}

				queryFile := file
				skipBlast := false
				kmaTmp := ""
				if in.FQ != nil && in.FQ.IsFastq {
					kres, err := kma.Run(file, in.Mate, in.FQ, dbPath, db, dbInfo.DBType, threads, quiet)
					if err != nil {
						outcomes[idx].err = err
						continue
					}
					queryFile = kres.FSA
					kmaTmp = kres.TmpDir
					skipBlast = kres.SkipBlast
				}

				if !skipBlast {
					var recs []fasta.Record
					var err error
					if queryFile == file {
						recs, err = seqio.AnyToFASTA(file)
					} else {
						recs, err = fasta.ReadFile(queryFile)
					}
					if err != nil {
						if kmaTmp != "" {
							os.RemoveAll(kmaTmp)
						}
						outcomes[idx].err = fmt.Errorf("Failed to read '%s': %v", file, err)
						continue
					}

					tmpFile, err := os.CreateTemp("", "fuse-*.fasta")
					if err != nil {
						if kmaTmp != "" {
							os.RemoveAll(kmaTmp)
						}
						outcomes[idx].err = err
						continue
					}
					tmpPath := tmpFile.Name()
					if err := fasta.NewWriter(tmpFile).WriteAll(recs); err != nil {
						tmpFile.Close()
						os.Remove(tmpPath)
						if kmaTmp != "" {
							os.RemoveAll(kmaTmp)
						}
						outcomes[idx].err = err
						continue
					}
					tmpFile.Close()

					hits, err := blast.Run(tmpPath, blast.Options{
						DBPath:    dbPath,
						DBType:    dbInfo.DBType,
						MinID:     minid,
						Threads:   threads,
						EValue:    "1E-20",
						MaxTarget: 10000,
					})
					os.Remove(tmpPath)
					if err != nil {
						if kmaTmp != "" {
							os.RemoveAll(kmaTmp)
						}
						outcomes[idx].err = fmt.Errorf("BLAST failed on '%s': %v", file, err)
						continue
					}

					results := report.ProcessHits(hits, report.ProcessOptions{
						FileName: file,
						DBName:   db,
						DBType:   dbInfo.DBType,
						MinID:    minid,
						MinCov:   mincov,
						NoPath:   nopath,
					})
					msg(quiet, fmt.Sprintf("Found %d genes in %s", len(results), file))
					outcomes[idx] = fileOutcome{hits: results, queryRecs: recs}
				} else {
					msg(quiet, fmt.Sprintf("Found 0 genes in %s", file))
					outcomes[idx] = fileOutcome{skipBlast: true}
				}
				if kmaTmp != "" {
					os.RemoveAll(kmaTmp)
				}
				msg(quiet, "Done.")
			}
		}()
	}
	for i := range inputs {
		indexCh <- i
	}
	close(indexCh)
	wg.Wait()

	// Emit results in input order
	exitCode := 0
	jsonAll := make([]map[string]any, 0)
	var gffRegions, gffFeatures, gffFasta []string
	gffSeen := make(map[string]bool)
	gffID := 0
	source := "fuse:" + Version

	for i := range outcomes {
		o := &outcomes[i]
		if o.err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", o.err)
			exitCode = 1
			continue
		}
		switch outfmt {
		case "tsv", "csv":
			for j := range o.hits {
				fmt.Println(report.FormatLine(&o.hits[j], sep, scores))
			}
		case "bed":
			for j := range o.hits {
				fmt.Println(report.FormatBED(&o.hits[j]))
			}
		case "gff", "gffseq":
			prefix := report.GFFEscape(filepath.Base(inputs[i].File))
			for j := range o.hits {
				gffID++
				row := report.FormatGFF(&o.hits[j], prefix, gffID, source, scores)
				if outfmt == "gffseq" {
					gffFeatures = append(gffFeatures, row)
				} else {
					fmt.Println(row)
				}
			}
			if outfmt == "gffseq" && !o.skipBlast {
				for _, rec := range o.queryRecs {
					if gffSeen[rec.ID] {
						continue
					}
					gffSeen[rec.ID] = true
					gffRegions = append(gffRegions, fmt.Sprintf("##sequence-region %s 1 %d", rec.ID, len(rec.Seq)))
					hdr := ">" + rec.ID
					if rec.Desc != "" {
						hdr += " " + rec.Desc
					}
					gffFasta = append(gffFasta, hdr)
					for k := 0; k < len(rec.Seq); k += 60 {
						end := min(k+60, len(rec.Seq))
						gffFasta = append(gffFasta, rec.Seq[k:end])
					}
				}
			}
		case "json":
			for j := range o.hits {
				jsonAll = append(jsonAll, report.JSONRecord(&o.hits[j], scores))
			}
		case "fasta":
			for j := range o.hits {
				fmt.Print(report.FastaText(&o.hits[j], dbInfo.DBType))
			}
		}
	}

	switch outfmt {
	case "gffseq":
		for _, r := range gffRegions {
			fmt.Println(r)
		}
		for _, f := range gffFeatures {
			fmt.Println(f)
		}
		fmt.Println("##FASTA")
		for _, l := range gffFasta {
			fmt.Println(l)
		}
	case "json":
		fmt.Print(string(report.MarshalJSON(jsonAll)))
	}

	if meta != nil && meta.Citation != "" {
		msg(quiet, "If you use the results of this search, please cite:", meta.Citation)
	}
	if exitCode != 0 {
		os.Exit(exitCode)
	}
}

func readFofn(path string) ([]string, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, fmt.Errorf("Could not open --fofn '%s'", path)
	}
	var files []string
	for _, line := range strings.Split(string(data), "\n") {
		line = strings.TrimSpace(line)
		if line != "" {
			files = append(files, line)
		}
	}
	if len(files) == 0 {
		return nil, fmt.Errorf("No files found in --fofn '%s'", path)
	}
	return files, nil
}

func copyFile(src, dst string) error {
	in, err := os.Open(src)
	if err != nil {
		return err
	}
	defer in.Close()
	out, err := os.Create(dst)
	if err != nil {
		return err
	}
	defer out.Close()
	_, err = io.Copy(out, in)
	return err
}

func defaultDataDir() string {
	// Try relative to executable first
	exe, err := os.Executable()
	if err == nil {
		dir := filepath.Join(filepath.Dir(exe), "..", "db")
		if _, err := os.Stat(dir); err == nil {
			return dir
		}
	}
	// Fall back to working directory
	return "db"
}

func msg(quiet bool, args ...string) {
	if !quiet {
		fmt.Fprintln(os.Stderr, strings.Join(args, " "))
	}
}

func fatal(msg string) {
	fmt.Fprintln(os.Stderr, "ERROR: "+msg)
	os.Exit(1)
}

func requireExe(names ...string) {
	for _, name := range names {
		if _, err := exec.LookPath(name); err != nil {
			fatal(fmt.Sprintf("Could not find '%s'. Please install it and ensure it is in the PATH.", name))
		}
	}
}

func printUsage() {
	out := flag.CommandLine.Output()
	fmt.Fprintf(out, "SYNOPSIS\n  Mass screening of contigs for antimicrobial resistance or virulence genes\n\n")
	fmt.Fprintf(out, "USAGE\n")
	fmt.Fprintf(out, "  %% fuse --list\n")
	fmt.Fprintf(out, "  %% fuse [options] <contigs.{fasta,gbk,embl,fastq}[.gz] ...> > out.tab\n")
	fmt.Fprintf(out, "  %% fuse [options] --fofn fileOfFilenames.txt > out.tab\n")
	fmt.Fprintf(out, "  %% fuse --summary <out1.tab> <out2.tab> <out3.tab> ... > summary.tab\n\n")
	fmt.Fprintf(out, "OPTIONS\n")
	flag.PrintDefaults()
	fmt.Fprintf(out, "\nTIP\n  For many input files, increasing --jobs (run files in parallel) usually\n  speeds things up more than increasing --threads.\n")
}
