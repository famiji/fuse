# Fuse

Fuse screens assembled genomes for antimicrobial resistance (AMR) genes and virulence factors.
It is a Go reimplementation of [ABRicate](https://github.com/tseemann/abricate) by Torsten Seemann.

It searches contigs against a database of reference sequences with NCBI BLAST+ and writes the
hits as a simple table (TSV by default; CSV, BED, GFF3, JSON and FASTA are also available).
Several reports can be combined into a presence/absence summary matrix.

## Features

- Detects acquired antimicrobial resistance genes and virulence factors
- 23 built-in databases (see `fuse-getdb --help`), plus custom FASTA databases
- Accepts FASTA, GenBank and EMBL input (plain, gzip or bzip2 compressed)
- Accepts FASTQ reads (single-end, paired-end, long reads) for nucleotide databases via KMA
- Output formats: TSV, CSV, BED, GFF3, GFF3+FASTA, JSON, FASTA
- Translated search (`--translated`) and ad-hoc FASTA databases (`--db-fasta`)
- Batch processing with `--fofn`; several files in parallel with `--jobs`
- Summary matrix with `--summary`, including counts, threshold filtering and 0-hit samples
- Only NCBI BLAST+ is required at runtime

## Requirements

- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-topics/) (`blastn`, `blastx`,
  `makeblastdb`, `blastdbcmd`) on your `PATH`
  — install with Homebrew (`brew install blast`) or bioconda (`conda install -c bioconda blast`)
- Optional: [KMA](https://github.com/tygk-assembly/kma) for FASTQ input
- Optional: `git` for downloading databases hosted as git repositories
- Go 1.21+ only when building from source

## Installation

### 1. Download a precompiled binary (recommended)

Go to the [Releases](https://github.com/famiji/fuse/releases) page and download the archive that
matches your OS and chip (for example `fuse_2.0.0_Darwin_arm64.tar.gz`). Unpack it and run:

```bash
tar xzf fuse_2.0.0_Darwin_arm64.tar.gz
./fuse --version
```

Move the two binaries into a directory that is on your `PATH`, e.g.:

```bash
sudo mv fuse fuse-getdb /usr/local/bin/
```

### 2. Install with `go install`

```bash
go install github.com/famiji/fuse/cmd/fuse@v2.0.0
go install github.com/famiji/fuse/cmd/fuse-getdb@v2.0.0
```

This installs `fuse` and `fuse-getdb` into `$(go env GOPATH)/bin` (make sure it is on your
`PATH`).

### 3. Build from source with `make`

```bash
make build     # compiles both binaries into ./bin/
./bin/fuse --version
```

(Optional) `make install` copies `./bin/fuse` and `./bin/fuse-getdb` into `~/go/bin`.

## Databases

Databases live in a folder (default: `db` next to the binary; override with `--datadir`).
Each database is a subfolder containing `sequences` (FASTA) and `metadata.json`.

```bash
# Download a database (run once per database)
fuse-getdb --dbdir db --db ncbi
fuse-getdb --dbdir db --db card

# Index all downloaded databases (BLAST, KMA when installed, translated search)
fuse --datadir db --setupdb

# Show what is installed
fuse --datadir db --list
```

Built-in databases for `fuse-getdb --db`:
`argannot`, `bacmet2`, `bagel4`, `card`, `clever`, `cryptogenotyper`, `disinfinder`, `ecoh`,
`ecoli_vf`, `fimtyper`, `isescan`, `megares`, `ncbi`, `ncbi_stress`, `ncbi_virulence`,
`plasmidfinder`, `resfinder`, `resfinderfg`, `serotypefinder`, `upec_expec_vf`, `vfdb`,
`victors`, `virulencefinder`.

### Custom databases

Use a FASTA file directly for one run:

```bash
fuse --datadir db --db-fasta my_genes.fasta assembly.fa
```

Or download a FASTA file from a URL and keep it as a named database:

```bash
fuse-getdb --dbdir db --db mydb --url https://example.org/my_genes.fasta
fuse --datadir db --db mydb assembly.fa
```

The FASTA header ID is used as the gene name; protein sequences are detected automatically.

## Usage

```bash
# Single file, default database (ncbi)
fuse --datadir db assembly.fa

# Specific database, CSV output
fuse --datadir db --db card --csv assembly.fa

# More speed for many inputs
fuse --datadir db --jobs 4 assembly1.fa assembly2.fa assembly3.fa assembly4.fa

# File of filenames
fuse --datadir db --fofn filelist.txt > out.tab

# Summary table (one column per gene, present/absent per sample)
fuse --summary sample1.tab sample2.tab

# Summary with 0-hit samples listed in a file of filenames
fuse --summary --fofn samples.txt sample1.tab sample2.tab

# Other output formats
fuse --datadir db --outfmt gff --scores assembly.fa
fuse --datadir db --outfmt json assembly.fa
fuse --datadir db --outfmt fasta assembly.fa
```

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `--db` | `ncbi` | Database to use |
| `--db-fasta` | | Custom FASTA file to use as a temporary BLAST database |
| `--datadir` | `db` | Databases folder |
| `--minid` | `80` | Minimum %identity |
| `--mincov` | `80` | Minimum %coverage |
| `--outfmt` | `tsv` | Output format: `tsv`, `csv`, `bed`, `gff`, `gffseq`, `json`, `fasta` |
| `--csv` | | Output CSV instead of TSV |
| `--scores` | | Append EVALUE and BITSCORE columns to output |
| `--noheader` | | Suppress column header row |
| `--nopath` | | Strip filename paths from FILE column |
| `--threads` | `1` | Number of BLAST+/KMA threads per file |
| `--jobs` | `1` | Number of input files processed in parallel |
| `--fofn` | | File of filenames to process |
| `--translated` | | Translate query and search the protein version of the database (blastx) |
| `--no-pairing` | | Do not auto-pair or consolidate R1/R2 FASTQ files for KMA |
| `--summary` | | Summarize reports into a presence/absence matrix |
| `--identity` | | Use %IDENTITY in summary instead of %COVERAGE |
| `--count` | | Use hit counts in summary instead of %COVERAGE |
| `--setupdb` | | Format all BLAST and KMA databases |
| `--list` | | List available databases |
| `--check` | | Check dependencies are installed |
| `--quiet` | | Suppress stderr messages |
| `--debug` | | Verbose debug output |
| `--version` | | Print version and exit |

## Output columns

| Column | Description |
|--------|-------------|
| FILE | Source filename |
| SEQUENCE | Contig/sequence name |
| START | Start coordinate on the query |
| END | End coordinate on the query |
| STRAND | `+` or `-` |
| GENE | Gene name |
| COVERAGE | Subject coverage range/length |
| COVERAGE_MAP | Visual coverage map (`.`, `=`; `/` for gaps, `*` for internal stop) |
| GAPS | Gap openings/gaps |
| %COVERAGE | Percentage coverage of the subject |
| %IDENTITY | Percentage identity |
| DATABASE | Database name |
| ACCESSION | Accession number |
| PRODUCT | Gene product |
| RESISTANCE | Resistance phenotype |
| EVALUE | BLAST E-value (with `--scores`) |
| BITSCORE | BLAST bit score (with `--scores`) |

## Project structure

```
.
├── cmd/
│   ├── fuse/              # Main CLI entry point (AMR/virulence gene screening)
│   └── fuse-getdb/        # Database downloader CLI
├── internal/
│   ├── blast/             # BLAST+ integration (system binaries)
│   ├── database/          # Database management and metadata
│   ├── fasta/             # FASTA I/O
│   ├── fastq/             # FASTQ detection and mate pairing
│   ├── getdb/             # Database downloaders
│   ├── kma/               # KMA integration for FASTQ input
│   ├── report/            # Result formatting and output formats
│   ├── seqio/             # Sequence file I/O and conversion
│   └── summary/           # Summary table generation
├── test/                  # Test files
└── Makefile
```

## Citation

If you use Fuse in your work, please cite ABRicate, the original software it reimplements:

* Seemann T, *ABRicate*, GitHub <https://github.com/tseemann/abricate>

Please also cite the database(s) you used; the `citation` field in each database's `metadata.json`
is printed when you run Fuse.

## Acknowledgements

Fuse is a Go reimplementation of [ABRicate](https://github.com/tseemann/abricate) by
[Torsten Seemann](https://github.com/tseemann), released under the same GPL-2.0 license.

## License

[GPL-2.0](LICENSE).
