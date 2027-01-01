// Package getdb provides database download and formatting for Fuse.
package getdb

import (
	"archive/tar"
	"archive/zip"
	"cmp"
	"compress/bzip2"
	"compress/gzip"
	"encoding/json"
	"fmt"
	"io"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"time"

	"github.com/famiji/fuse/internal/fasta"
)

// SeqRecord represents a database sequence with metadata.
type SeqRecord struct {
	ID   string
	ACC  string
	DESC string
	SEQ  string
	ABX  []string
	TYPE string // "prot" for protein databases; "" means nucleotide
}

// ABXSep is the separator for resistance phenotypes.
const ABXSep = ";"

// IDSep is the separator in formatted FASTA IDs.
const IDSep = "~~~"

// downloadFunc is a function that downloads and processes a specific database.
type downloadFunc func(dir string, force bool) ([]SeqRecord, error)

// databaseRegistry maps database names to their download functions.
var databaseRegistry = map[string]downloadFunc{
	"resfinder":       DownloadResFinder,
	"plasmidfinder":   DownloadPlasmidFinder,
	"megares":         DownloadMegaRes,
	"argannot":        DownloadArgAnnot,
	"card":            DownloadCARD,
	"ncbi":            DownloadNCBI,
	"ncbi_stress":     DownloadNCBIStress,
	"ncbi_virulence":  DownloadNCBIVirulence,
	"vfdb":            DownloadVFDB,
	"virulencefinder": DownloadVirulenceFinder,
	"ecoli_vf":        DownloadEcoliVF,
	"upec_expec_vf":   DownloadUpecExpecVF,
	"ecoh":            DownloadEcOH,
	"bacmet2":         DownloadBacMet2,
	"victors":         DownloadVictors,
	"cryptogenotyper": DownloadCryptoGenotyper,
	"serotypefinder":  DownloadSerotypeFinder,
	"disinfinder":     DownloadDisinFinder,
	"fimtyper":        DownloadFimTyper,
	"resfinderfg":     DownloadResFinderFG,
	"clever":          DownloadClever,
	"bagel4":          DownloadBagel4,
	"isescan":         DownloadISEScan,
}

// IsKnownDB returns true if the database name is recognized.
func IsKnownDB(name string) bool {
	_, ok := databaseRegistry[name]
	return ok
}

// AvailableDatabases returns a sorted list of available database names.
func AvailableDatabases() string {
	var names []string
	for name := range databaseRegistry {
		names = append(names, name)
	}
	slices.Sort(names)
	return strings.Join(names, " ")
}

// DownloadDB downloads and formats a built-in database.
// It returns the database type ("nucl" or "prot").
func DownloadDB(name, dir string, force bool) (string, error) {
	fn, ok := databaseRegistry[name]
	if !ok {
		return "", fmt.Errorf("unknown database: %s", name)
	}

	srcDir := filepath.Join(dir, "src")
	if err := os.MkdirAll(srcDir, 0755); err != nil {
		return "", err
	}

	seqs, err := fn(srcDir, force)
	if err != nil {
		return "", err
	}

	if err := writeDatabase(dir, srcDir, name, seqs); err != nil {
		return "", err
	}

	dbtype := "nucl"
	if len(seqs) > 0 && seqs[0].TYPE == "prot" {
		dbtype = "prot"
	}
	return dbtype, nil
}

// DownloadCustom downloads a user-supplied FASTA file as a database.
// It returns the database type ("nucl" or "prot").
func DownloadCustom(name, dir, url string, force bool) (string, error) {
	if name == "" || filepath.Base(name) != name || name == "." || name == ".." {
		return "", fmt.Errorf("invalid database name: %q", name)
	}
	srcDir := filepath.Join(dir, "src")
	if err := os.MkdirAll(srcDir, 0755); err != nil {
		return "", err
	}

	base := "custom.fasta"
	if i := strings.LastIndexAny(url, "/?&=#"); i >= 0 {
		cand := url[strings.LastIndex(url, "/")+1:]
		if q := strings.IndexAny(cand, "?#"); q >= 0 {
			cand = cand[:q]
		}
		if cand != "" {
			base = cand
		}
	}
	dest := filepath.Join(srcDir, base)
	if err := download(url, dest, force); err != nil {
		return "", err
	}
	seqs, err := loadFasta(dest)
	if err != nil {
		return "", err
	}
	if len(seqs) == 0 {
		return "", fmt.Errorf("no sequences found in %s", url)
	}
	if err := writeDatabase(dir, srcDir, name, seqs); err != nil {
		return "", err
	}
	dbtype := "nucl"
	if seqs[0].TYPE == "prot" {
		dbtype = "prot"
	}
	return dbtype, nil
}

// writeDatabase deduplicates, sorts, saves and annotates database sequences.
func writeDatabase(dir, srcDir, name string, seqs []SeqRecord) error {
	// Deduplicate
	seqs = dedupeSeq(seqs)

	// Sort by ID
	slices.SortFunc(seqs, func(a, b SeqRecord) int {
		return cmp.Compare(a.ID, b.ID)
	})

	// Save FASTA
	seqPath := filepath.Join(dir, "sequences")
	if err := saveFasta(seqPath, seqs, name); err != nil {
		return err
	}

	// Update metadata.json
	if err := updateMetadata(dir, name, srcDir); err != nil {
		return err
	}
	return nil
}

// download downloads a URL to a file, skipping if already exists and !force.
func download(url, dest string, force bool) error {
	if _, err := os.Stat(dest); err == nil && !force {
		fmt.Fprintf(os.Stderr, "Won't re-download existing %s (use --force)\n", dest)
		return nil
	}

	fmt.Fprintf(os.Stderr, "Downloading: %s\n", url)
	req, err := http.NewRequest(http.MethodGet, url, nil)
	if err != nil {
		return fmt.Errorf("failed to download %s: %w", url, err)
	}
	req.Header.Set("User-Agent", "fuse-getdb")
	resp, err := http.DefaultClient.Do(req)
	if err != nil {
		return fmt.Errorf("failed to download %s: %w", url, err)
	}
	defer resp.Body.Close()

	if resp.StatusCode != http.StatusOK {
		return fmt.Errorf("HTTP %d for %s", resp.StatusCode, url)
	}

	f, err := os.Create(dest)
	if err != nil {
		return err
	}
	defer f.Close()

	_, err = io.Copy(f, resp.Body)
	if err != nil {
		return err
	}

	info, _ := os.Stat(dest)
	fmt.Fprintf(os.Stderr, "Destination: %s\n", dest)
	fmt.Fprintf(os.Stderr, "Filesize: %d bytes\n", info.Size())
	return nil
}

// dedupeSeq removes duplicate sequences.
func dedupeSeq(seqs []SeqRecord) []SeqRecord {
	seen := make(map[string]string)
	var good []SeqRecord
	for _, s := range seqs {
		if _, exists := seen[s.SEQ]; exists {
			fmt.Fprintf(os.Stderr, "WARNING: duplicate %d bp sequence: %s ~ %s\n",
				len(s.SEQ), s.ID, seen[s.SEQ])
		} else {
			good = append(good, s)
		}
		seen[s.SEQ] = s.ID
	}
	fmt.Fprintf(os.Stderr, "dedupe_seq: read %d / kept %d\n", len(seqs), len(good))
	return good
}

// saveFasta writes sequences in ABRicate format: >DB~~~ID~~~ACC~~~RESISTANCE DESC
func saveFasta(path string, seqs []SeqRecord, dbName string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()

	w := fasta.NewWriter(f)
	var records []fasta.Record
	for _, s := range seqs {
		abx := ""
		if len(s.ABX) > 0 {
			sorted := slices.Clone(s.ABX)
			slices.Sort(sorted)
			abx = strings.Join(sorted, ABXSep)
		}
		recID := strings.TrimSpace(s.ID)
		recAcc := strings.TrimSpace(s.ACC)
		abx = strings.TrimSpace(abx)
		for _, f := range []*string{&recID, &recAcc, &abx} {
			*f = strings.Join(strings.Fields(*f), "_")
		}
		id := strings.Join([]string{dbName, recID, recAcc, abx}, IDSep)
		desc := s.DESC
		if desc == "" {
			desc = recID
		}
		records = append(records, fasta.Record{
			ID:   id,
			Desc: desc,
			Seq:  s.SEQ,
		})
	}
	return w.WriteAll(records)
}

// loadFasta reads a FASTA file and returns SeqRecord slice.
// Sequences are upper-cased; nucleotide ambiguity codes become N and protein
// ambiguity codes become X, following the alphabet detected for the file.
func loadFasta(path string) ([]SeqRecord, error) {
	recs, err := fasta.ReadFile(path)
	if err != nil {
		return nil, err
	}
	total, nonNuc := 0, 0
	for _, r := range recs {
		for i := 0; i < len(r.Seq); i++ {
			c := r.Seq[i]
			total++
			switch c {
			case 'A', 'G', 'T', 'C', 'N', 'U':
			default:
				nonNuc++
			}
		}
	}
	prot := total > 0 && float64(nonNuc) > 0.5*float64(total)
	var result []SeqRecord
	for _, r := range recs {
		s := normalizeSeq(r.Seq, prot)
		rec := SeqRecord{
			ID:   r.ID,
			DESC: r.Desc,
			SEQ:  s,
		}
		if prot {
			rec.TYPE = "prot"
		}
		result = append(result, rec)
	}
	return result, nil
}

// normalizeSeq upper-cases seq and replaces characters outside the alphabet.
func normalizeSeq(seq string, prot bool) string {
	s := strings.ToUpper(seq)
	var sb strings.Builder
	sb.Grow(len(s))
	for i := 0; i < len(s); i++ {
		c := s[i]
		if prot {
			if c >= 'A' && c <= 'Z' {
				sb.WriteByte(c)
			} else {
				sb.WriteByte('X')
			}
			continue
		}
		switch c {
		case 'A', 'G', 'T', 'C':
			sb.WriteByte(c)
		case 'U':
			sb.WriteByte('T')
		default:
			sb.WriteByte('N')
		}
	}
	return sb.String()
}

// decompressGzip decompresses a .gz file.
func decompressGzip(src, dest string) error {
	f, err := os.Open(src)
	if err != nil {
		return err
	}
	defer f.Close()

	gz, err := gzip.NewReader(f)
	if err != nil {
		return err
	}
	defer gz.Close()

	out, err := os.Create(dest)
	if err != nil {
		return err
	}
	defer out.Close()

	_, err = io.Copy(out, gz)
	return err
}

// decompressBzip2 decompresses a .bz2 file.
func decompressBzip2(src, dest string) error {
	f, err := os.Open(src)
	if err != nil {
		return err
	}
	defer f.Close()

	bz := bzip2.NewReader(f)

	out, err := os.Create(dest)
	if err != nil {
		return err
	}
	defer out.Close()

	_, err = io.Copy(out, bz)
	return err
}

// decompressZip decompresses a .zip file to a directory.
func decompressZip(src, destDir string) error {
	r, err := zip.OpenReader(src)
	if err != nil {
		return err
	}
	defer r.Close()

	for _, f := range r.File {
		rc, err := f.Open()
		if err != nil {
			return err
		}

		path := filepath.Join(destDir, f.Name)
		if f.FileInfo().IsDir() {
			os.MkdirAll(path, 0755)
			rc.Close()
			continue
		}

		// Create parent directories
		os.MkdirAll(filepath.Dir(path), 0755)

		out, err := os.Create(path)
		if err != nil {
			rc.Close()
			return err
		}

		_, err = io.Copy(out, rc)
		out.Close()
		rc.Close()
		if err != nil {
			return err
		}
	}
	return nil
}

// extractTarBz2 extracts a .tar.bz2 file.
func extractTarBz2(src, destDir string) error {
	// First decompress bz2
	f, err := os.Open(src)
	if err != nil {
		return err
	}
	defer f.Close()

	bz := bzip2.NewReader(f)
	tr := tar.NewReader(bz)

	for {
		header, err := tr.Next()
		if err == io.EOF {
			break
		}
		if err != nil {
			return err
		}

		path := filepath.Join(destDir, header.Name)
		switch header.Typeflag {
		case tar.TypeDir:
			os.MkdirAll(path, 0755)
		case tar.TypeReg:
			os.MkdirAll(filepath.Dir(path), 0755)
			out, err := os.Create(path)
			if err != nil {
				return err
			}
			if _, err := io.Copy(out, tr); err != nil {
				out.Close()
				return err
			}
			out.Close()
		}
	}
	return nil
}

// gitClone clones a git repository.
func gitClone(url, dest string) error {
	cmd := exec.Command("git", "clone", "--quiet", url, dest)
	cmd.Stderr = os.Stderr
	return cmd.Run()
}

// runCommand runs a system command.
func runCommand(name string, args ...string) error {
	cmd := exec.Command(name, args...)
	cmd.Stdout = os.Stdout
	cmd.Stderr = os.Stderr
	return cmd.Run()
}

// loadTabular reads a TSV file and returns a map keyed by the specified column.
func loadTabular(path string, keyCol int) (map[string]map[string]string, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	lines := strings.Split(string(data), "\n")
	var header []string
	result := make(map[string]map[string]string)
	for _, line := range lines {
		line = strings.TrimSpace(line)
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		cols := strings.Split(line, "\t")
		if header == nil {
			header = cols
			continue
		}
		if len(cols) != len(header) {
			continue
		}
		if keyCol >= len(cols) {
			continue
		}
		key := cols[keyCol]
		if _, exists := result[key]; !exists {
			row := make(map[string]string)
			for i, h := range header {
				if i < len(cols) {
					row[h] = cols[i]
				}
			}
			result[key] = row
		}
	}
	return result, nil
}

// MetadataFile is the on-disk metadata.json for a database.
// Fields are ordered alphabetically so the encoded JSON is canonical.
type MetadataFile struct {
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

// updateMetadata writes (or updates) metadata.json for a database.
func updateMetadata(dir, name, srcDir string) error {
	today := time.Now().Format("2006-01-02")
	ver := detectVersion(srcDir)

	meta := MetadataFile{}
	metaFile := filepath.Join(dir, "metadata.json")
	if data, err := os.ReadFile(metaFile); err == nil {
		_ = json.Unmarshal(data, &meta)
	}
	if m, ok := dbMetaTable[name]; ok {
		if meta.Fullname == "" {
			meta.Fullname = m.Fullname
		}
		if meta.Description == "" {
			meta.Description = m.Description
		}
		if meta.URL == "" {
			meta.URL = m.URL
		}
		if meta.Citation == "" {
			meta.Citation = m.Citation
		}
		if meta.License == "" {
			meta.License = m.License
		}
		if meta.Message == "" {
			meta.Message = m.Message
		}
	}
	if meta.Name == "" {
		meta.Name = name
	}
	if ver != "" {
		meta.Version = ver
	}
	if meta.Version == "" {
		meta.Version = today
	}
	meta.Date = today

	data, err := json.MarshalIndent(meta, "", "  ")
	if err != nil {
		return err
	}
	data = append(data, '\n')
	return os.WriteFile(metaFile, data, 0644)
}

// detectVersion derives a database version from card.json or a cloned git
// repository (VERSION file and/or short commit hash).
func detectVersion(srcDir string) string {
	if data, err := os.ReadFile(filepath.Join(srcDir, "card.json")); err == nil {
		var j struct {
			Version string `json:"_version"`
		}
		if json.Unmarshal(data, &j) == nil && j.Version != "" {
			return j.Version
		}
	}
	entries, err := os.ReadDir(srcDir)
	if err != nil {
		return ""
	}
	for _, e := range entries {
		if !e.IsDir() {
			continue
		}
		repo := filepath.Join(srcDir, e.Name())
		if _, err := os.Stat(filepath.Join(repo, ".git")); err != nil {
			continue
		}
		sha := ""
		if out, err := exec.Command("git", "-C", repo, "rev-parse", "--short", "HEAD").Output(); err == nil {
			sha = strings.TrimSpace(string(out))
		}
		vstr := ""
		if b, err := os.ReadFile(filepath.Join(repo, "VERSION")); err == nil {
			lines := strings.Split(string(b), "\n")
			vstr = strings.TrimSpace(strings.TrimSuffix(lines[0], "\r"))
		}
		switch {
		case vstr != "" && sha != "":
			return vstr + " (" + sha + ")"
		case vstr != "":
			return vstr
		case sha != "":
			return sha
		}
	}
	return ""
}

// loadJSON reads and parses a JSON file.
func loadJSON(path string, v interface{}) error {
	data, err := os.ReadFile(path)
	if err != nil {
		return err
	}
	return json.Unmarshal(data, v)
}
