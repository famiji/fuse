package getdb

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"regexp"
	"slices"
	"strings"
)

// cloneRepo clones a git repository into dir/name unless it already exists.
func cloneRepo(dir, name, url string, force bool) (string, error) {
	repoDir := filepath.Join(dir, name)
	if _, err := os.Stat(repoDir); err == nil && !force {
		fmt.Fprintf(os.Stderr, "Won't overwrite existing %s (use --force)\n", name)
	} else {
		os.RemoveAll(repoDir)
		fmt.Fprintf(os.Stderr, "Cloning %s to %s\n", url, name)
		if err := gitClone(url, repoDir); err != nil {
			return "", fmt.Errorf("git clone failed: %w", err)
		}
	}
	return repoDir, nil
}

// globSorted returns filepath.Glob results in sorted order.
func globSorted(pattern string) []string {
	matches, _ := filepath.Glob(pattern)
	slices.Sort(matches)
	return matches
}

func trimSpaces(s string) string { return strings.TrimSpace(s) }

// DownloadResFinder downloads the ResFinder database.
func DownloadResFinder(dir string, force bool) ([]SeqRecord, error) {
	name := "resfinder_db"
	url := "https://bitbucket.org/genomicepidemiology/" + name + ".git"
	repoDir, err := cloneRepo(dir, name, url, force)
	if err != nil {
		return nil, err
	}

	// Parse phenotypes.txt
	metaFile := filepath.Join(repoDir, "phenotypes.txt")
	metaData, err := os.ReadFile(metaFile)
	if err != nil {
		return nil, fmt.Errorf("can't read phenotypes.txt: %w", err)
	}

	type anno struct {
		ABX []string
	}
	annoMap := make(map[string]*anno)
	geneRe := regexp.MustCompile(`^(.*?)_\w+$`)
	for _, line := range strings.Split(string(metaData), "\n") {
		if strings.HasPrefix(line, "#") || line == "" {
			continue
		}
		cols := strings.Split(line, "\t")
		if len(cols) < 3 {
			continue
		}
		m := geneRe.FindStringSubmatch(cols[0])
		if m == nil {
			continue
		}
		gene := m[1]
		if annoMap[gene] == nil {
			annoMap[gene] = &anno{}
		}
		for _, abx := range strings.Split(cols[2], ",") {
			abx = trimSpaces(abx)
			lower := strings.ToLower(abx)
			if strings.Contains(lower, "unknown") || strings.Contains(lower, "notes") || strings.Contains(lower, "none") {
				continue
			}
			annoMap[gene].ABX = append(annoMap[gene].ABX, abx)
		}
	}
	fmt.Fprintf(os.Stderr, "get_resfinder: %s %d genes\n", metaFile, len(annoMap))

	// Read all .fsa files
	var seqs []SeqRecord
	for _, fastaFile := range globSorted(filepath.Join(repoDir, "*.fsa")) {
		// Repair broken fasta files where a header follows sequence data inline
		runCommand("sed", "-i.bak", `s/\([A-Z]\)>/\1\n>/gi`, fastaFile)

		recs, err := loadFasta(fastaFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "WARNING: can't read %s: %v\n", fastaFile, err)
			continue
		}
		for _, r := range recs {
			// Parse ID: gene_copy_accession
			re := regexp.MustCompile(`^(.*?)_(\d+)_(\S+)$`)
			if m := re.FindStringSubmatch(r.ID); m != nil {
				geneID := m[1]
				r.ID = m[1] + "_" + m[2]
				r.ACC = m[3]
				if a, ok := annoMap[geneID]; ok {
					r.ABX = append(r.ABX, a.ABX...)
				}
				r.DESC = geneID
			}
			seqs = append(seqs, r)
		}
	}

	return seqs, nil
}

// DownloadPlasmidFinder downloads the PlasmidFinder database.
func DownloadPlasmidFinder(dir string, force bool) ([]SeqRecord, error) {
	name := "plasmidfinder"
	zipFile := name + ".zip"

	if err := download("https://bitbucket.org/genomicepidemiology/plasmidfinder_db/get/HEAD.zip", filepath.Join(dir, zipFile), force); err != nil {
		return nil, err
	}
	if err := decompressZip(filepath.Join(dir, zipFile), dir); err != nil {
		return nil, err
	}

	var seqs []SeqRecord
	for _, f := range globSorted(filepath.Join(dir, "*.fsa")) {
		recs, err := loadFasta(f)
		if err != nil {
			continue
		}
		for _, r := range recs {
			r.DESC = r.ID
			// Parse: name_accession
			re := regexp.MustCompile(`^(.*)_(([A-Z]+|NC_)\d+(\.\d+)?)$`)
			m := re.FindStringSubmatch(r.ID)
			if m != nil {
				id := strings.TrimRight(m[1], "_")
				r.ID = id
				r.ACC = m[2]
			}
			seqs = append(seqs, r)
		}
	}
	return seqs, nil
}

// DownloadMegaRes downloads the MEGARES database.
func DownloadMegaRes(dir string, force bool) ([]SeqRecord, error) {
	zipFile := "megares.zip"
	if err := download("https://www.meglab.org/downloads/megares_v3.00.zip", filepath.Join(dir, zipFile), force); err != nil {
		return nil, err
	}
	if err := decompressZip(filepath.Join(dir, zipFile), dir); err != nil {
		return nil, err
	}

	matches := globSorted(filepath.Join(dir, "megares_drugs_*.fasta"))
	if len(matches) == 0 {
		return nil, fmt.Errorf("no megares fasta files found")
	}

	seqs, err := loadFasta(matches[0])
	if err != nil {
		return nil, err
	}

	var okSeqs []SeqRecord
	for _, s := range seqs {
		// >MEG_372|Multi-compound|Drug_and_biocide_resistance|Drug_and_biocide_MATE_efflux_pumps|ABEM
		parts := strings.Split(s.ID, "|")
		if len(parts) < 5 {
			continue
		}
		note := ""
		if len(parts) >= 6 {
			note = parts[5]
		}
		if note != "" {
			fmt.Fprintf(os.Stderr, "Skipping %s due to: %s\n", parts[0], note)
			continue
		}
		s.ID = parts[4]
		s.ACC = parts[0]
		s.DESC = strings.Join([]string{parts[1], parts[2], parts[3], parts[4]}, ":")
		okSeqs = append(okSeqs, s)
	}
	return okSeqs, nil
}

// DownloadArgAnnot downloads the ARG-ANNOT database.
func DownloadArgAnnot(dir string, force bool) ([]SeqRecord, error) {
	fastaFile := "arg-annot.fa"
	if err := download(
		"https://www.mediterranee-infection.com/wp-content/uploads/2019/09/ARG-ANNOT_NT_V6_July2019.txt",
		filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}

	// Fix syntax errors: remove backslashes
	data, err := os.ReadFile(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}
	data = bytes.ReplaceAll(data, []byte("\\"), []byte(""))
	os.WriteFile(filepath.Join(dir, fastaFile), data, 0644)

	seqs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}

	// >(AGly)Aac2-Ie:NC_011896:3039059-3039607:549
	for i := range seqs {
		parts := strings.SplitN(seqs[i].ID, ":", 4)
		if len(parts) >= 3 {
			seqs[i].ID = parts[0]
			seqs[i].ACC = parts[1] + ":" + parts[2]
		}
	}
	return seqs, nil
}

// DownloadCARD downloads the CARD database.
func DownloadCARD(dir string, force bool) ([]SeqRecord, error) {
	tarball := "card.tar.bz2"
	if err := download("https://card.mcmaster.ca/latest/data", filepath.Join(dir, tarball), force); err != nil {
		return nil, err
	}
	if err := extractTarBz2(filepath.Join(dir, tarball), dir); err != nil {
		return nil, err
	}

	jsonFile := filepath.Join(dir, "card.json")
	if _, err := os.Stat(jsonFile); err != nil {
		return nil, fmt.Errorf("could not extract card.json from tarball")
	}

	var card map[string]interface{}
	if err := loadJSON(jsonFile, &card); err != nil {
		return nil, fmt.Errorf("failed to parse card.json: %w", err)
	}

	var seqs []SeqRecord
	for _, v := range card {
		g, ok := v.(map[string]interface{})
		if !ok {
			continue
		}
		modelType, _ := g["model_type"].(string)
		if modelType != "protein homolog model" {
			continue
		}

		id, _ := g["model_name"].(string)
		id = strings.ReplaceAll(id, " ", "_")

		modelSeqs, ok := g["model_sequences"].(map[string]interface{})
		if !ok {
			continue
		}
		seqMap, ok := modelSeqs["sequence"].(map[string]interface{})
		if !ok {
			continue
		}
		var firstKey string
		for k := range seqMap {
			firstKey = k
			break
		}
		if firstKey == "" {
			continue
		}
		dnaEntry, ok := seqMap[firstKey].(map[string]interface{})
		if !ok {
			continue
		}
		dna, ok := dnaEntry["dna_sequence"].(map[string]interface{})
		if !ok {
			continue
		}

		sequence, _ := dna["sequence"].(string)
		accession, _ := dna["accession"].(string)
		strand, _ := dna["strand"].(string)
		fmin, _ := dna["fmin"].(float64)
		fmax, _ := dna["fmax"].(float64)

		var start, stop float64
		if strand == "-" {
			start = fmax
			stop = fmin
		} else {
			start = fmin
			stop = fmax
		}

		// Prefer the ARO accession when available
		aro := ""
		if a, ok := g["ARO_accession"].(string); ok && a != "" {
			aro = "ARO:" + a
		}
		aro = strings.TrimPrefix(aro, "ARO:ARO:")
		acc := aro
		if acc == "" {
			acc = fmt.Sprintf("%s:%d-%d", accession, int(start), int(stop))
		}

		desc, _ := g["ARO_description"].(string)
		if desc == "" {
			desc = aro
		}
		if desc == "" {
			desc = id
		}

		// Parse ARO categories for drug classes
		var abx []string
		if cats, ok := g["ARO_category"].(map[string]interface{}); ok {
			for _, cv := range cats {
				cat, ok := cv.(map[string]interface{})
				if !ok {
					continue
				}
				className, _ := cat["category_aro_class_name"].(string)
				if className == "Drug Class" {
					abxName, _ := cat["category_aro_name"].(string)
					abxName = strings.ReplaceAll(abxName, " antibiotic", "")
					abxName = strings.ReplaceAll(abxName, " ", "_")
					abx = append(abx, abxName)
				}
			}
		}

		seqs = append(seqs, SeqRecord{
			ID:   id,
			ACC:  acc,
			DESC: desc,
			SEQ:  strings.ToUpper(sequence),
			ABX:  abx,
		})
	}

	return seqs, nil
}

// DownloadNCBI downloads the NCBI AMRFinderPlus reference gene catalog (AMR).
func DownloadNCBI(dir string, force bool) ([]SeqRecord, error) {
	return downloadNCBICatalog(dir, force, "AMR")
}

// DownloadNCBIStress downloads the NCBI AMRFinderPlus stress response genes.
func DownloadNCBIStress(dir string, force bool) ([]SeqRecord, error) {
	return downloadNCBICatalog(dir, force, "STRESS")
}

// DownloadNCBIVirulence downloads the NCBI AMRFinderPlus virulence genes.
func DownloadNCBIVirulence(dir string, force bool) ([]SeqRecord, error) {
	return downloadNCBICatalog(dir, force, "VIRULENCE")
}

func downloadNCBICatalog(dir string, force bool, wantType string) ([]SeqRecord, error) {
	afp := "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest"
	fastaFile := "amr_cds.ffn"
	tsvFile := "amr_cds.tsv"

	if err := download(afp+"/AMR_CDS.fa", filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}
	if err := download(afp+"/ReferenceGeneCatalog.txt", filepath.Join(dir, tsvFile), force); err != nil {
		return nil, err
	}

	tsvNuc, err := loadTabular(filepath.Join(dir, tsvFile), 10)
	if err != nil {
		return nil, err
	}
	tsvProt, err := loadTabular(filepath.Join(dir, tsvFile), 9)
	if err != nil {
		return nil, err
	}
	tsvGbp, err := loadTabular(filepath.Join(dir, tsvFile), 12)
	if err != nil {
		return nil, err
	}
	fmt.Fprintf(os.Stderr, "[%s] Loaded %d protein / %d nucleotide records\n", tsvFile, len(tsvProt), len(tsvNuc))

	recs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}

	versionRe := regexp.MustCompile(`\.\d+$`)
	var seqs []SeqRecord
	for _, r := range recs {
		// >WP_061158039.1|NG_050200.1|1|1|blaTEM-156|blaTEM|class_A_beta-lactamase_TEM-156
		parts := strings.Split(r.ID, "|")
		if len(parts) < 7 {
			continue
		}
		pi := parts[0]
		acc := parts[1]
		fp := parts[2]
		fn := parts[3]
		gene := parts[4]
		prod := parts[6]

		// Skip fusion genes
		if fp != "1" || fn != "1" {
			continue
		}
		if !versionRe.MatchString(acc) {
			acc += ".1"
		}

		t, ok := tsvNuc[acc]
		if !ok {
			t, ok = tsvProt[pi]
		}
		if !ok {
			t, ok = tsvGbp[pi]
		}
		if !ok {
			continue
		}

		if wantType == "AMR" {
			if t["scope"] != "core" || t["type"] != "AMR" || t["subtype"] != "AMR" {
				continue
			}
		} else if t["type"] != wantType {
			continue
		}

		prod = strings.ReplaceAll(prod, "_", " ")
		if gene == "" {
			return nil, fmt.Errorf("%s: gene is empty", pi)
		}
		if prod == "" {
			return nil, fmt.Errorf("%s: product is empty", pi)
		}

		useAcc := t["refseq_nucleotide_accession"]
		if useAcc == "" {
			useAcc = t["genbank_nucleotide_accession"]
		}
		if useAcc == "" {
			useAcc = acc
		}

		abxStr := t["subclass"]
		if abxStr == "" {
			abxStr = t["class"]
		}
		if abxStr == "" && wantType == "STRESS" {
			abxStr = t["subtype"]
		}
		var abx []string
		for _, a := range strings.Split(abxStr, "/") {
			if a != "" {
				abx = append(abx, a)
			}
		}

		seqs = append(seqs, SeqRecord{
			ID:   gene,
			ACC:  useAcc,
			DESC: prod,
			SEQ:  r.SEQ,
			ABX:  abx,
		})
	}
	fmt.Fprintf(os.Stderr, "[%s] Kept %d %s sequences\n", fastaFile, len(seqs), wantType)
	return seqs, nil
}

// DownloadVFDB downloads the VFDB virulence factor database (full set B).
func DownloadVFDB(dir string, force bool) ([]SeqRecord, error) {
	url := "https://www.mgc.ac.cn/VFs/Down/VFDB_setB_nt.fas.gz"
	gzFile := filepath.Join(dir, "vfdb.fa.gz")
	if err := download(url, gzFile, force); err != nil {
		return nil, err
	}
	if err := decompressGzip(gzFile, filepath.Join(dir, "vfdb.fa")); err != nil {
		return nil, fmt.Errorf("Failed to decompress vfdb.fa.gz (www.mgc.ac.cn may have returned a WAF/HTML page). Please download %s in a browser, save it to '%s', and re-run 'fuse-getdb --db vfdb' without --force.", url, gzFile)
	}

	seqs, err := loadFasta(filepath.Join(dir, "vfdb.fa"))
	if err != nil {
		return nil, err
	}

	// >VFG000676(gb|AAD32411) (lef) anthrax toxin lethal factor precursor [...]
	idRe := regexp.MustCompile(`^(\w+)\(\w+\|(\w+)(\.\d+)?\)$`)
	descRe := regexp.MustCompile(`^\((.*?)\)\s*`)
	geneRe := regexp.MustCompile(`(?i)\s+gene$`)
	for i := range seqs {
		if m := idRe.FindStringSubmatch(seqs[i].ID); m != nil {
			seqs[i].ACC = m[2]
		}
		if dm := descRe.FindStringSubmatch(seqs[i].DESC); dm != nil {
			gene := trimSpaces(dm[1])
			gene = geneRe.ReplaceAllString(gene, "")
			if gene != "" {
				seqs[i].ID = gene
			}
			seqs[i].DESC = seqs[i].DESC[len(dm[0]):]
		}
	}
	return seqs, nil
}

// DownloadEcoliVF downloads the E. coli virulence factor database.
func DownloadEcoliVF(dir string, force bool) ([]SeqRecord, error) {
	fastaFile := "ecoli_vf.ffn"
	if err := download("https://github.com/phac-nml/ecoli_vf/raw/master/data/repaired_ecoli_vfs_shortnames.ffn",
		filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}

	seqs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}

	idRe := regexp.MustCompile(`^(\w+)(?:\((.*?)\))?$`)
	strainRe := regexp.MustCompile(`\s\[.*?\]$`)
	descRe := regexp.MustCompile(`^(?:\((.*?)\)\s+)?(.*)$`)
	for i := range seqs {
		if m := idRe.FindStringSubmatch(seqs[i].ID); m != nil {
			seqs[i].ID = m[1]
			if m[2] != "" {
				seqs[i].ACC = m[2]
			} else {
				seqs[i].ACC = m[1]
			}
		}
		desc := strainRe.ReplaceAllString(seqs[i].DESC, "")
		if dm := descRe.FindStringSubmatch(desc); dm != nil {
			if dm[1] != "" {
				seqs[i].ID = dm[1]
			}
			seqs[i].DESC = dm[2]
		}
	}
	return seqs, nil
}

// DownloadUpecExpecVF downloads the UPEC/ExPEC VF database.
func DownloadUpecExpecVF(dir string, force bool) ([]SeqRecord, error) {
	tsvFile := "upec_expec_vf.tsv"
	if err := download("https://raw.githubusercontent.com/FordeGenomics/ST167_Code/refs/heads/main/UPEC-ExPEC_VF/UPEC_ExPEC_VF.tsv",
		filepath.Join(dir, tsvFile), force); err != nil {
		return nil, err
	}

	tsv, err := loadTabular(filepath.Join(dir, tsvFile), 0)
	if err != nil {
		return nil, err
	}

	var seqs []SeqRecord
	for _, row := range tsv {
		geneName, _ := row["Gene name"]
		acc, _ := row["Accession/Source"]
		begin, _ := row["Begin"]
		end, _ := row["End"]
		desc, _ := row["Description"]
		class, _ := row["Class"]
		seq, _ := row["Sequence"]

		if geneName == "" {
			continue
		}

		abx := []string{class}
		seqs = append(seqs, SeqRecord{
			ID:   geneName,
			ACC:  acc + ":" + begin + "-" + end,
			DESC: desc,
			SEQ:  strings.ToUpper(seq),
			ABX:  abx,
		})
	}
	return seqs, nil
}

// DownloadEcOH downloads the EcOH serotyping database.
func DownloadEcOH(dir string, force bool) ([]SeqRecord, error) {
	fastaFile := "EcOH.fa"
	if err := download("https://raw.githubusercontent.com/katholt/srst2/master/data/EcOH.fasta",
		filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}

	seqs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}

	// >1__fliC__fliC-H1__1 AB028471.1;flagellin;H1
	for i := range seqs {
		idParts := strings.Split(seqs[i].ID, "__")
		if len(idParts) >= 3 {
			seqs[i].ID = idParts[2]
		}
		descParts := strings.Split(seqs[i].DESC, ";")
		if len(descParts) > 0 {
			seqs[i].ACC = descParts[0]
			if len(descParts) > 1 {
				seqs[i].DESC = strings.Join(descParts[1:], " ")
			}
		}
	}
	return seqs, nil
}

// DownloadBacMet2 downloads the BacMet2 database.
func DownloadBacMet2(dir string, force bool) ([]SeqRecord, error) {
	fastaFile := "bacmet2.fa"
	if err := download("http://bacmet.biomedicine.gu.se/download/BacMet2_EXP_database.fasta",
		filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}

	seqs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}

	// >BAC0098|ctpC|sp|P0A502|CTPC_MYCTU Probable manganese/zinc-exporting
	for i := range seqs {
		parts := strings.Split(seqs[i].ID, "|")
		if len(parts) >= 4 {
			seqs[i].ID = parts[1] + "-" + parts[0]
			seqs[i].ACC = parts[2] + ":" + parts[3]
		}
	}
	return seqs, nil
}

// DownloadVictors downloads the VICTORS virulence factor protein database.
func DownloadVictors(dir string, force bool) ([]SeqRecord, error) {
	faaFile := "victors.faa"
	if err := download("https://phidias.us/victors/downloads/gen_downloads_protein.php",
		filepath.Join(dir, faaFile), force); err != nil {
		return nil, err
	}
	seqs, err := loadFasta(filepath.Join(dir, faaFile))
	if err != nil {
		return nil, err
	}
	giRe := regexp.MustCompile(`^gi\|\d+\|[^|]+\|([^|]+)\|`)
	for i := range seqs {
		acc := seqs[i].ID
		if m := giRe.FindStringSubmatch(seqs[i].ID); m != nil {
			acc = m[1]
		}
		seqs[i].ID = acc
		seqs[i].ACC = acc
		desc := trimSpaces(seqs[i].DESC)
		if desc == "" {
			desc = acc
		}
		seqs[i].DESC = desc
		seqs[i].TYPE = "prot"
	}
	return seqs, nil
}

// DownloadVirulenceFinder downloads the VirulenceFinder database.
func DownloadVirulenceFinder(dir string, force bool) ([]SeqRecord, error) {
	name := "virulencefinder_db"
	url := "https://bitbucket.org/genomicepidemiology/" + name + ".git"
	repoDir, err := cloneRepo(dir, name, url, force)
	if err != nil {
		return nil, err
	}

	// notes.txt: "gene:  description:"
	anno := make(map[string]string)
	notes, err := os.ReadFile(filepath.Join(repoDir, "notes.txt"))
	if err != nil {
		return nil, fmt.Errorf("can't read notes.txt: %w", err)
	}
	for _, line := range strings.Split(string(notes), "\n") {
		if strings.HasPrefix(strings.TrimSpace(line), "#") || !strings.Contains(line, ":") {
			continue
		}
		parts := strings.SplitN(line, ":", 3)
		gene := trimSpaces(parts[0])
		desc := ""
		if len(parts) > 1 {
			desc = trimSpaces(parts[1])
		}
		if gene == "" || desc == "" {
			continue
		}
		if _, ok := anno[gene]; !ok {
			anno[gene] = desc
		}
		if _, ok := anno[strings.ToLower(gene)]; !ok {
			anno[strings.ToLower(gene)] = desc
		}
	}
	fmt.Fprintf(os.Stderr, "get_virulencefinder: %s %d annotations\n", filepath.Join(repoDir, "notes.txt"), len(anno))

	var seqs []SeqRecord
	for _, fastaFile := range globSorted(filepath.Join(repoDir, "*.fsa")) {
		recs, err := loadFasta(fastaFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "WARNING: can't read %s: %v\n", fastaFile, err)
			continue
		}
		seqs = append(seqs, recs...)
	}

	// >aur:1:BA000018.3
	// >stx1:1:M24352:1
	// >estb-STb2:NEMH01000033
	for i := range seqs {
		x := strings.Split(seqs[i].ID, ":")
		var id, acc, copy string
		switch {
		case len(x) == 2:
			id, acc = x[0], x[1]
			seqs[i].ID = id
		case len(x) == 4 && x[3] == x[1]:
			id, copy, acc = x[0], x[1], x[2]
			seqs[i].ID = id + "_" + copy
		case len(x) >= 3:
			id, copy = x[0], x[1]
			acc = strings.Join(x[2:], ":")
			seqs[i].ID = id + "_" + copy
		default:
			id = seqs[i].ID
			acc = ""
		}
		seqs[i].ACC = acc
		if d, ok := anno[id]; ok {
			seqs[i].DESC = d
		} else if d, ok := anno[strings.ToLower(id)]; ok {
			seqs[i].DESC = d
		} else {
			seqs[i].DESC = id
		}
	}
	return seqs, nil
}

// DownloadSerotypeFinder downloads the SerotypeFinder database.
func DownloadSerotypeFinder(dir string, force bool) ([]SeqRecord, error) {
	name := "serotypefinder_db"
	url := "https://bitbucket.org/genomicepidemiology/" + name + ".git"
	repoDir, err := cloneRepo(dir, name, url, force)
	if err != nil {
		return nil, err
	}

	var seqs []SeqRecord
	for _, fastaFile := range globSorted(filepath.Join(repoDir, "*.fsa")) {
		recs, err := loadFasta(fastaFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "WARNING: can't read %s: %v\n", fastaFile, err)
			continue
		}
		seqs = append(seqs, recs...)
	}

	// >fliC_307_AY249994_H9
	// >wzx_1_GU299791_O1
	seroRe := regexp.MustCompile(`(?i)^([^_]+)_(\d+)_(.+)_([OH][^_]+)$`)
	plainRe := regexp.MustCompile(`^([^_]+)_(\d+)_(\S+)$`)
	for i := range seqs {
		seqs[i].ID = strings.ReplaceAll(seqs[i].ID, "\r", "")
		if m := seroRe.FindStringSubmatch(seqs[i].ID); m != nil {
			gene, acc, sero := m[1], m[3], m[4]
			seqs[i].ID = gene + "-" + sero
			seqs[i].ACC = acc
			seqs[i].DESC = gene + " " + sero + " antigen"
		} else if m := plainRe.FindStringSubmatch(seqs[i].ID); m != nil {
			gene, copy, acc := m[1], m[2], m[3]
			seqs[i].ID = gene + "_" + copy
			seqs[i].ACC = acc
			seqs[i].DESC = gene
		}
	}
	return seqs, nil
}

// DownloadDisinFinder downloads the DisinFinder database.
func DownloadDisinFinder(dir string, force bool) ([]SeqRecord, error) {
	name := "disinfinder_db"
	url := "https://bitbucket.org/genomicepidemiology/" + name + ".git"
	repoDir, err := cloneRepo(dir, name, url, force)
	if err != nil {
		return nil, err
	}

	type anno struct {
		DESC string
		ABX  []string
	}
	annoMap := make(map[string]anno)
	pheno, err := os.ReadFile(filepath.Join(repoDir, "phenotypes.txt"))
	if err != nil {
		return nil, fmt.Errorf("can't read phenotypes.txt: %w", err)
	}
	skipWord := regexp.MustCompile(`(?i)unknown|notes|^none`)
	for _, line := range strings.Split(string(pheno), "\n") {
		if strings.HasPrefix(line, "#") || strings.HasPrefix(line, "Gene_accession") {
			continue
		}
		x := strings.Split(line, "\t")
		if len(x) == 0 || trimSpaces(x[0]) == "" {
			continue
		}
		geneAcc := trimSpaces(x[0])
		class := ""
		if len(x) > 1 {
			class = trimSpaces(x[1])
		}
		mech := ""
		if len(x) > 4 {
			mech = trimSpaces(x[4])
		}
		var abx []string
		if len(x) > 2 {
			for _, a := range regexp.MustCompile(`,\s*`).Split(x[2], -1) {
				a = trimSpaces(a)
				if a != "" && !skipWord.MatchString(a) {
					abx = append(abx, a)
				}
			}
		}
		var descParts []string
		if class != "" {
			descParts = append(descParts, class)
		}
		if mech != "" {
			descParts = append(descParts, mech)
		}
		annoMap[geneAcc] = anno{DESC: strings.Join(descParts, " - "), ABX: abx}
	}
	fmt.Fprintf(os.Stderr, "get_disinfinder: %s %d records\n", filepath.Join(repoDir, "phenotypes.txt"), len(annoMap))

	var seqs []SeqRecord
	for _, fastaFile := range globSorted(filepath.Join(repoDir, "*.fsa")) {
		recs, err := loadFasta(fastaFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "WARNING: can't read %s: %v\n", fastaFile, err)
			continue
		}
		seqs = append(seqs, recs...)
	}

	idRe := regexp.MustCompile(`^(.*?)_(\d+)_(\S+)$`)
	for i := range seqs {
		orig := seqs[i].ID
		var id, copy, acc string
		matched := false
		if m := idRe.FindStringSubmatch(orig); m != nil {
			id, copy, acc = m[1], m[2], m[3]
			matched = true
			seqs[i].ID = id + "_" + copy
		}
		seqs[i].ACC = acc
		a, ok := annoMap[orig]
		if ok && a.DESC != "" {
			seqs[i].DESC = a.DESC
		} else if matched {
			seqs[i].DESC = id
		} else {
			seqs[i].DESC = orig
		}
		if ok && len(a.ABX) > 0 {
			seqs[i].ABX = append(seqs[i].ABX, a.ABX...)
		}
	}
	return seqs, nil
}

// DownloadFimTyper downloads the FimTyper database.
func DownloadFimTyper(dir string, force bool) ([]SeqRecord, error) {
	name := "fimtyper_db"
	url := "https://bitbucket.org/genomicepidemiology/" + name + ".git"
	repoDir, err := cloneRepo(dir, name, url, force)
	if err != nil {
		return nil, err
	}

	var seqs []SeqRecord
	for _, fastaFile := range globSorted(filepath.Join(repoDir, "*.fsa")) {
		recs, err := loadFasta(fastaFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "WARNING: can't read %s: %v\n", fastaFile, err)
			continue
		}
		seqs = append(seqs, recs...)
	}

	for i := range seqs {
		seqs[i].ID = strings.ReplaceAll(seqs[i].ID, "\r", "")
		seqs[i].ACC = seqs[i].ID
		seqs[i].DESC = "Type 1 fimbrial adhesin " + seqs[i].ID
	}
	return seqs, nil
}

// DownloadResFinderFG downloads the ResFinderFG database.
func DownloadResFinderFG(dir string, force bool) ([]SeqRecord, error) {
	fastaFile := "ResFinder_FG.fasta"
	if err := download(
		"https://raw.githubusercontent.com/RemiGSC/ResFinder_FG_Construction/main/output/RFG_db/ResFinder_FG.fasta",
		filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}
	seqs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}
	// >beta-lactamase|EU885954.1|larval_midguts|CAR
	abxSep := regexp.MustCompile(`[,;/]+`)
	for i := range seqs {
		seqs[i].ID = strings.ReplaceAll(seqs[i].ID, "\r", "")
		x := strings.Split(seqs[i].ID, "|")
		gene := x[0]
		acc, src, abx := "", "", ""
		if len(x) > 1 {
			acc = x[1]
		}
		if len(x) > 2 {
			src = strings.ReplaceAll(x[2], "_", " ")
		}
		if len(x) > 3 {
			abx = x[3]
		}
		seqs[i].ID = gene
		seqs[i].ACC = acc
		if src != "" {
			seqs[i].DESC = gene + " (" + src + ")"
		} else {
			seqs[i].DESC = gene
		}
		var abxList []string
		for _, a := range abxSep.Split(abx, -1) {
			if a != "" {
				abxList = append(abxList, a)
			}
		}
		seqs[i].ABX = abxList
	}
	return seqs, nil
}

// DownloadClever downloads the CLEVER database (protein).
func DownloadClever(dir string, force bool) ([]SeqRecord, error) {
	zipFile := "CLEVER_2.0.zip"
	if err := download("https://microbiology.se/clever_db/CLEVER_2.0.zip", filepath.Join(dir, zipFile), force); err != nil {
		return nil, err
	}
	if err := decompressZip(filepath.Join(dir, zipFile), dir); err != nil {
		return nil, err
	}
	fastaFile := filepath.Join(dir, "CLEVER_2.0", "CLEVER.families.faa")
	if _, err := os.Stat(fastaFile); err != nil {
		return nil, fmt.Errorf("Could not find CLEVER_2.0/CLEVER.families.faa in %s", zipFile)
	}
	seqs, err := loadFasta(fastaFile)
	if err != nil {
		return nil, err
	}

	// >C2|aac(6')-Ib|aac6p-25_4|EMV|ResFinder|M23634.1 aac6p E M V ResFinder ...
	for i := range seqs {
		seqs[i].ID = strings.ReplaceAll(seqs[i].ID, "\r", "")
		x := strings.Split(seqs[i].ID, "|")
		get := func(k int) string {
			if k < len(x) {
				return x[k]
			}
			return ""
		}
		gene, fam, code, src, acc := get(1), get(2), get(3), get(4), get(5)
		id := gene
		if id == "" {
			id = fam
		}
		if id == "" {
			id = seqs[i].ID
		}
		seqs[i].ID = id
		if acc == "" {
			acc = fam
		}
		seqs[i].ACC = acc
		var desc []string
		if fam != "" {
			desc = append(desc, fam)
		}
		if code != "" {
			desc = append(desc, "["+code+"]")
		}
		if src != "" {
			desc = append(desc, src)
		}
		seqs[i].DESC = strings.Join(desc, " ")
		seqs[i].TYPE = "prot"
	}
	return seqs, nil
}

// DownloadBagel4 downloads the BAGEL4 bacteriocin database (protein).
func DownloadBagel4(dir string, force bool) ([]SeqRecord, error) {
	base := "https://raw.githubusercontent.com/annejong/BAGEL4/master/db_proteins"
	var all []SeqRecord
	for _, cls := range []string{"1", "2", "3"} {
		f := "bagel4_class" + cls + "bacteriocin_db.fasta"
		if err := download(base+"/"+f, filepath.Join(dir, f), force); err != nil {
			return nil, err
		}
		seqs, err := loadFasta(filepath.Join(dir, f))
		if err != nil {
			return nil, err
		}
		// >1.1;Anacyclamide_(AcyE)
		for i := range seqs {
			seqs[i].ID = strings.ReplaceAll(seqs[i].ID, "\r", "")
			x := strings.SplitN(seqs[i].ID, ";", 2)
			bid := x[0]
			name := bid
			if len(x) > 1 {
				name = x[1]
			}
			name = strings.TrimRight(name, "_")
			name = regexp.MustCompile(`\s+`).ReplaceAllString(name, "_")
			if name == "" {
				name = "BAGEL4_" + bid
			}
			seqs[i].ID = name
			seqs[i].ACC = "BAGEL4:" + bid
			seqs[i].DESC = name + " (Class " + cls + " bacteriocin)"
			seqs[i].ABX = []string{"CLASS_" + cls}
			seqs[i].TYPE = "prot"
		}
		all = append(all, seqs...)
	}
	return all, nil
}

// DownloadISEScan downloads the ISEScan transposase database (protein).
func DownloadISEScan(dir string, force bool) ([]SeqRecord, error) {
	fastaFile := "clusters.single.faa"
	if err := download(
		"https://raw.githubusercontent.com/xiezhq/ISEScan/master/pHMMs/clusters.single.faa",
		filepath.Join(dir, fastaFile), force); err != nil {
		return nil, err
	}
	seqs, err := loadFasta(filepath.Join(dir, fastaFile))
	if err != nil {
		return nil, err
	}
	// >IS91_10|IS91||protein:plasmid:125550
	for i := range seqs {
		seqs[i].ID = strings.ReplaceAll(seqs[i].ID, "\r", "")
		x := strings.Split(seqs[i].ID, "|")
		cluster := x[0]
		fam, src := "IS", ""
		if len(x) > 1 && x[1] != "" {
			fam = x[1]
		}
		if len(x) > 3 {
			src = x[3]
		}
		seqs[i].ID = cluster
		seqs[i].ACC = src
		seqs[i].DESC = "IS family " + fam + " transposase"
		seqs[i].ABX = []string{fam}
		seqs[i].TYPE = "prot"
	}
	return seqs, nil
}

// DownloadCryptoGenotyper downloads the CryptoGenotyper reference database.
func DownloadCryptoGenotyper(dir string, force bool) ([]SeqRecord, error) {
	base := "https://raw.githubusercontent.com/phac-nml/CryptoGenotyper/master/CryptoGenotyper/reference_database"
	gp60File := "gp60_ref.fa"
	msrFile := "msr_ref.fa"
	if err := download(base+"/"+gp60File, filepath.Join(dir, gp60File), force); err != nil {
		return nil, err
	}
	if err := download(base+"/"+msrFile, filepath.Join(dir, msrFile), force); err != nil {
		return nil, err
	}

	var all []SeqRecord
	// >C.hominis|Ia(EU095263)
	// >C.hominis|Ib|a(DQ665688)
	gpRe := regexp.MustCompile(`^([^|]+)\|([^()]+)\(([^()]+)\)$`)
	gp60, err := loadFasta(filepath.Join(dir, gp60File))
	if err != nil {
		return nil, err
	}
	for i := range gp60 {
		gp60[i].ID = strings.TrimRight(gp60[i].ID, " \t\r\n")
		if m := gpRe.FindStringSubmatch(gp60[i].ID); m != nil {
			species, subtype, acc := m[1], m[2], m[3]
			gene := strings.ReplaceAll(subtype, "|", "_")
			gp60[i].ID = "gp60-" + gene
			gp60[i].ACC = acc
			gp60[i].DESC = species + " gp60 subtype " + subtype
		}
	}
	all = append(all, gp60...)

	// >C.fayeri|AF112570
	// >C.andersoni(TypeA)|LC012013.1
	msrRe := regexp.MustCompile(`^([^|]+)\|([^|]+)$`)
	msr, err := loadFasta(filepath.Join(dir, msrFile))
	if err != nil {
		return nil, err
	}
	for i := range msr {
		msr[i].ID = strings.TrimRight(msr[i].ID, " \t\r\n")
		if m := msrRe.FindStringSubmatch(msr[i].ID); m != nil {
			species, acc := m[1], m[2]
			msr[i].ID = "18S-" + species
			msr[i].ACC = acc
			msr[i].DESC = species + " 18S SSU rRNA"
		}
	}
	all = append(all, msr...)

	return all, nil
}
