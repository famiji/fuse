// Package database provides antimicrobial resistance and virulence factor
// database management for Fuse.
package database

import (
	"cmp"
	"encoding/json"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"slices"
	"strconv"
	"strings"

	"github.com/famiji/fuse/internal/blast"
	"github.com/famiji/fuse/internal/fasta"
)

// IDSeparator is the separator used in database sequence IDs.
const IDSeparator = "~~~"

// DBInfo holds metadata about a formatted database.
type DBInfo struct {
	Name      string
	Sequences int
	DBType    string // "nucl" or "prot"
	Date      string // e.g. 2023-Jun-22
	Path      string // path to the sequences file
	Version   string // metadata version if present, otherwise Date
	Meta      *Metadata
}

// Metadata mirrors the metadata.json file stored next to a database.
type Metadata struct {
	Citation    string `json:"citation"`
	Date        string `json:"date"`
	Description string `json:"description"`
	Fullname    string `json:"fullname"`
	License     string `json:"license"`
	Message     string `json:"message"`
	Name        string `json:"name"`
	URL         string `json:"url"`
	Version     string `json:"version"`
}

// SeqRecord represents a database sequence with parsed metadata.
type SeqRecord struct {
	Database    string
	Gene        string
	Accession   string
	Resistance  string // semicolon-separated resistance phenotypes
	Description string
	Sequence    string
}

// ParseSeqID parses a database sequence ID in the format:
//
//	DB~~~GENE~~~ACC~~~RESISTANCE
//
// Returns the database name, gene, accession, and resistance.
// If the ID doesn't contain the separator, sensible defaults are used.
func ParseSeqID(id string, defaultDB string) (db, gene, acc, resistance string) {
	parts := strings.Split(id, IDSeparator)
	if len(parts) >= 4 {
		return parts[0], parts[1], parts[2], parts[3]
	}
	if len(parts) == 3 {
		return parts[0], parts[1], parts[2], ""
	}
	if len(parts) == 2 {
		return parts[0], parts[1], "", ""
	}
	// Can't parse - use the whole thing as gene name
	return defaultDB, id, "", ""
}

// FormatSeqID creates a database sequence ID from components.
func FormatSeqID(db, gene, acc, resistance string) string {
	return strings.Join([]string{db, gene, acc, resistance}, IDSeparator)
}

// LoadDatabase loads a database FASTA file and returns parsed records.
func LoadDatabase(path string) ([]SeqRecord, error) {
	recs, err := fasta.ReadFile(path)
	if err != nil {
		return nil, err
	}
	dbName := filepath.Base(filepath.Dir(path))
	var result []SeqRecord
	for _, r := range recs {
		db, gene, acc, resistance := ParseSeqID(r.ID, dbName)
		result = append(result, SeqRecord{
			Database:    db,
			Gene:        gene,
			Accession:   acc,
			Resistance:  resistance,
			Description: r.Desc,
			Sequence:    r.Seq,
		})
	}
	return result, nil
}

// LoadMetadata reads metadata.json from a database directory.
// It returns nil when the file is missing, unreadable or empty.
func LoadMetadata(dir string) *Metadata {
	data, err := os.ReadFile(filepath.Join(dir, "metadata.json"))
	if err != nil {
		return nil
	}
	var m Metadata
	if err := json.Unmarshal(data, &m); err != nil {
		return nil
	}
	if m == (Metadata{}) {
		return nil
	}
	return &m
}

// MetadataFields returns the metadata fields in display order.
func MetadataFields(m *Metadata) [][2]string {
	if m == nil {
		return nil
	}
	all := [][2]string{
		{"fullname", m.Fullname},
		{"version", m.Version},
		{"url", m.URL},
		{"citation", m.Citation},
		{"license", m.License},
		{"message", m.Message},
		{"date", m.Date},
	}
	var out [][2]string
	for _, kv := range all {
		if kv[1] != "" {
			out = append(out, kv)
		}
	}
	return out
}

// ListDatabases scans the data directory for available databases.
func ListDatabases(dataDir string) ([]DBInfo, error) {
	entries, err := os.ReadDir(dataDir)
	if err != nil {
		return nil, err
	}
	var dbs []DBInfo
	for _, entry := range entries {
		if !entry.IsDir() {
			continue
		}
		name := entry.Name()
		dir := filepath.Join(dataDir, name)
		seqPath := filepath.Join(dir, "sequences")
		if _, err := os.Stat(seqPath); os.IsNotExist(err) {
			continue
		}
		if !hasBlastIndex(seqPath) {
			return nil, fmt.Errorf("Database %s is not indexed, please try: fuse --setupdb", name)
		}
		info, err := GetDBInfo(seqPath)
		if err != nil {
			return nil, err
		}
		info.Name = name
		info.Path = seqPath
		info.Meta = LoadMetadata(dir)
		info.Version = info.Date
		if info.Meta != nil && info.Meta.Version != "" {
			info.Version = info.Meta.Version
		}
		dbs = append(dbs, *info)
	}
	slices.SortFunc(dbs, func(a, b DBInfo) int {
		return cmp.Compare(a.Name, b.Name)
	})
	return dbs, nil
}

// GetDBInfo retrieves database information using blastdbcmd.
func GetDBInfo(seqPath string) (*DBInfo, error) {
	// First check if BLAST index exists
	if !hasBlastIndex(seqPath) {
		return nil, fmt.Errorf("BLAST database not found: %s", seqPath)
	}

	// Use blastdbcmd -info
	blastdbcmd, err := blast.BinaryPath("blastdbcmd")
	if err != nil {
		return nil, err
	}
	cmd := exec.Command(blastdbcmd, "-info", "-db", seqPath)
	output, err := cmd.CombinedOutput()
	if err != nil {
		return nil, fmt.Errorf("blastdbcmd failed: %w", err)
	}

	info := &DBInfo{}
	res := string(output)

	// Parse number of sequences
	seqRe := regexp.MustCompile(`([\d,]+)\s+sequences;`)
	m := seqRe.FindStringSubmatch(res)
	if m != nil {
		n, _ := strconv.Atoi(strings.ReplaceAll(m[1], ",", ""))
		info.Sequences = n
	}

	// Parse database type
	if strings.Contains(res, "total residues") {
		info.DBType = "prot"
	} else if strings.Contains(res, "total bases") {
		info.DBType = "nucl"
	}

	// Parse date
	dateRe := regexp.MustCompile(`Date:\s+(\w+)\s+(\d+),\s+(\d{4})`)
	dm := dateRe.FindStringSubmatch(res)
	if dm != nil {
		info.Date = fmt.Sprintf("%s-%s-%s", dm[3], dm[1], dm[2])
	}

	return info, nil
}

// hasBlastIndex checks if BLAST index files exist for the given path.
func hasBlastIndex(seqPath string) bool {
	// Check for nucleotide index (.nhr, .nin, .nsq) or protein index (.phr, .pin, .psq)
	if fileExists(seqPath+".nhr") || fileExists(seqPath+".nin") {
		return true
	}
	if fileExists(seqPath+".phr") || fileExists(seqPath+".pin") {
		return true
	}
	return false
}

func fileExists(path string) bool {
	_, err := os.Stat(path)
	return err == nil
}

// DBOptions controls how a database is built.
type DBOptions struct {
	DBType     string // "nucl" or "prot"; guessed from the sequence when empty
	SetupDB    bool   // building from --setupdb: also build the translated (.aa) database, warn if kma is missing
	Translated bool   // building a temporary db for --db-fasta --translated
	Quiet      bool   // suppress progress messages
}

func dbmsg(o DBOptions, args ...string) {
	if !o.Quiet {
		fmt.Fprintln(os.Stderr, strings.Join(args, " "))
	}
}

// MakeBlastDatabase creates a BLAST database from a FASTA file.
func MakeBlastDatabase(seqPath, title string) error {
	return MakeBlastDatabaseWith(seqPath, title, DBOptions{Quiet: true})
}

// MakeBlastDatabaseWith creates a BLAST database from a FASTA file, optionally
// adding a KMA index and/or a translated protein database (.aa).
func MakeBlastDatabaseWith(seqPath, title string, opts DBOptions) error {
	dbtype := opts.DBType
	if dbtype == "" {
		var err error
		dbtype, err = guessMolType(seqPath)
		if err != nil {
			return err
		}
	}

	// Remove old index files
	dbmsg(opts, "Removing old BLAST indices for", seqPath)
	patterns := []string{
		seqPath + ".[np]??",
		seqPath + ".aa",
		seqPath + ".aa.[np]??",
		seqPath + ".kma.*",
	}
	for _, pattern := range patterns {
		matches, _ := filepath.Glob(pattern)
		for _, m := range matches {
			os.Remove(m)
		}
	}

	dbmsg(opts, "Making", dbtype, "BLAST index for", seqPath)
	makeblastdb, err := blast.BinaryPath("makeblastdb")
	if err != nil {
		return err
	}
	cmd := exec.Command(makeblastdb, "-in", seqPath, "-title", title, "-dbtype", dbtype, "-logfile", os.DevNull)
	if output, err := cmd.CombinedOutput(); err != nil {
		return fmt.Errorf("makeblastdb failed: %w: %s", err, string(output))
	}

	if dbtype == "nucl" {
		if kma, err := exec.LookPath("kma"); err == nil {
			dbmsg(opts, "Making KMA index for", seqPath)
			kcmd := exec.Command(kma, "index", "-i", seqPath, "-o", seqPath+".kma")
			kcmd.Stdout = io.Discard
			kcmd.Stderr = io.Discard
			_ = kcmd.Run()
		} else if opts.SetupDB {
			dbmsg(opts, "WARNING: kma not found in PATH; skipping KMA index for", seqPath, "(only needed for FASTQ input)")
		}
	}

	if dbtype == "nucl" && (opts.SetupDB || opts.Translated) {
		kept, err := TranslateToProtein(seqPath, seqPath+".aa")
		if err != nil {
			return err
		}
		if kept > 0 {
			dbmsg(opts, fmt.Sprintf("Making prot BLAST index for %s (%d ORFs)", seqPath+".aa", kept))
			pcmd := exec.Command(makeblastdb, "-in", seqPath+".aa", "-title", title, "-dbtype", "prot", "-logfile", os.DevNull)
			if output, err := pcmd.CombinedOutput(); err != nil {
				return fmt.Errorf("makeblastdb failed: %w: %s", err, string(output))
			}
		} else {
			os.Remove(seqPath + ".aa")
		}
	}
	return nil
}

// TranslateToProtein translates the nucleotide sequences in srcFASTA and
// writes the complete ORFs (no internal stop codons) to dstFASTA.
// It returns the number of sequences written.
func TranslateToProtein(srcFASTA, dstFASTA string) (int, error) {
	recs, err := fasta.ReadFile(srcFASTA)
	if err != nil {
		return 0, err
	}
	out, err := os.Create(dstFASTA)
	if err != nil {
		return 0, err
	}
	defer out.Close()
	w := fasta.NewWriter(out)
	kept := 0
	for i := range recs {
		aa := Translate(recs[i].Seq)
		aa = strings.TrimRight(aa, "*")
		if aa == "" || strings.Contains(aa, "*") {
			continue
		}
		rec := recs[i]
		rec.Seq = aa
		if err := w.Write(&rec); err != nil {
			return kept, err
		}
		kept++
	}
	return kept, nil
}

// Translate translates a nucleotide sequence using the standard genetic code
// (NCBI translation table 11 for internal codons). Unknown codons become 'X'.
func Translate(seq string) string {
	var sb strings.Builder
	sb.Grow(len(seq)/3 + 1)
	for i := 0; i+3 <= len(seq); i += 3 {
		if aa, ok := geneticCode[strings.ToUpper(seq[i:i+3])]; ok {
			sb.WriteByte(aa)
		} else {
			sb.WriteByte('X')
		}
	}
	return sb.String()
}

var geneticCode = map[string]byte{
	"TTT": 'F', "TTC": 'F', "TTA": 'L', "TTG": 'L',
	"CTT": 'L', "CTC": 'L', "CTA": 'L', "CTG": 'L',
	"ATT": 'I', "ATC": 'I', "ATA": 'I', "ATG": 'M',
	"GTT": 'V', "GTC": 'V', "GTA": 'V', "GTG": 'V',
	"TCT": 'S', "TCC": 'S', "TCA": 'S', "TCG": 'S',
	"CCT": 'P', "CCC": 'P', "CCA": 'P', "CCG": 'P',
	"ACT": 'T', "ACC": 'T', "ACA": 'T', "ACG": 'T',
	"GCT": 'A', "GCC": 'A', "GCA": 'A', "GCG": 'A',
	"TAT": 'Y', "TAC": 'Y', "TAA": '*', "TAG": '*',
	"CAT": 'H', "CAC": 'H', "CAA": 'Q', "CAG": 'Q',
	"AAT": 'N', "AAC": 'N', "AAA": 'K', "AAG": 'K',
	"GAT": 'D', "GAC": 'D', "GAA": 'E', "GAG": 'E',
	"TGT": 'C', "TGC": 'C', "TGA": '*', "TGG": 'W',
	"CGT": 'R', "CGC": 'R', "CGA": 'R', "CGG": 'R',
	"AGT": 'S', "AGC": 'S', "AGA": 'R', "AGG": 'R',
	"GGT": 'G', "GGC": 'G', "GGA": 'G', "GGG": 'G',
}

// guessMolType determines if a FASTA file contains nucleotide or protein sequences.
func guessMolType(seqPath string) (string, error) {
	recs, err := fasta.ReadFile(seqPath)
	if err != nil {
		return "", err
	}
	if len(recs) == 0 {
		return "nucl", nil
	}

	var letters strings.Builder
	for _, r := range recs {
		letters.WriteString(r.Seq)
	}
	s := letters.String()
	total := len(s)
	if total == 0 {
		return "nucl", nil
	}

	// Count non-AGTC characters
	nonAGTC := 0
	for _, c := range s {
		switch c {
		case 'A', 'G', 'T', 'C', 'a', 'g', 't', 'c':
		default:
			nonAGTC++
		}
	}

	if float64(nonAGTC) > 0.5*float64(total) {
		return "prot", nil
	}
	return "nucl", nil
}

// SetupAllDatabases formats all databases in the data directory.
func SetupAllDatabases(dataDir string, quiet bool) error {
	entries, err := os.ReadDir(dataDir)
	if err != nil {
		return err
	}
	for _, entry := range entries {
		if !entry.IsDir() {
			continue
		}
		name := entry.Name()
		seqPath := filepath.Join(dataDir, name, "sequences")
		if _, err := os.Stat(seqPath); os.IsNotExist(err) {
			continue
		}
		dbmsg(DBOptions{Quiet: quiet}, "Setting up database:", name)
		if err := MakeBlastDatabaseWith(seqPath, name, DBOptions{SetupDB: true, Quiet: quiet}); err != nil {
			return fmt.Errorf("failed to setup %s: %w", name, err)
		}
	}
	return nil
}

// DefaultDataDir returns the default database directory relative to the executable.
func DefaultDataDir() string {
	exe, err := os.Executable()
	if err != nil {
		return filepath.Join("..", "db")
	}
	return filepath.Join(filepath.Dir(exe), "..", "db")
}
