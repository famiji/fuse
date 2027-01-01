# Changelog

## [2.0.0] - 2027-01-02

Feature and database update matching the ABRicate 2.13.0 feature set.

### Added
- Output formats BED, GFF3, GFF3 with FASTA (`gffseq`), JSON and FASTA via `--outfmt`.
- `--scores` to append `EVALUE` and `BITSCORE` columns.
- Summary improvements: `--count`, `--minid`/`--mincov` filtering, and 0-hit samples from `--fofn`.
- `--translated` (blastx against translated nucleotide databases) and `--db-fasta` (custom FASTA).
- FASTQ input for nucleotide databases via KMA, with R1/R2 auto-pairing and long-read support.
- `metadata.json` for each database: printed at run time, `VERSION` column in `--list`, and
  citation reminder after a search.
- New databases: virulencefinder, cryptogenotyper, serotypefinder, disinfinder, fimtyper,
  resfinderfg, clever, bagel4, isescan, ncbi_stress, ncbi_virulence.
- `fuse-getdb --url` to download a custom FASTA database from a URL.
- Translated (`.aa`) database indices built by `--setupdb`; KMA indices built when KMA is installed.

### Fixed
- Hit culling now runs after the identity/coverage filters, so a higher-scoring partial hit cannot
  discard a full-length hit (for example `AAC(6')-Ib'`).
- `--minid` is enforced for protein (blastx) searches.
- Reverse-strand blastx hits (`qstart > qend`) are normalised.
- BLAST is no longer called with `-culling_limit`.
- Fractional `--minid` values are passed to BLAST without rounding.
- bzip2 input no longer requires an external `bzip2` executable.

### Changed
- Updated downloaders for victors (protein sequences), vfdb (VFDB set B), NCBI (AMR, stress and
  virulence catalogs) and CARD (ARO accessions).
- `--list` now reports `DATABASE`, `VERSION`, `SEQUENCES`, `DBTYPE`.
- Module path is `github.com/famiji/fuse`.
- Test suite rewritten for the current CLI; added unit tests for filtering, output formats,
  FASTQ pairing and summaries.

### License
GPL-2.0.

## [1.0.0] - 2026-08-24

First release: a Go reimplementation of ABRicate.

### Notable differences from ABRicate
- `--jobs` parallel file processing (ABRicate processes inputs one at a time).
- Written in Go; no Perl / Bio::Perl dependency.

### License
GPL-2.0.
