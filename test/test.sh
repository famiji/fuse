#!/usr/bin/env bats

setup () {
  name="fuse"
  bats_require_minimum_version 1.5.0
  dir=$(dirname "$BATS_TEST_FILENAME")
  cd "$dir"
  exe="$dir/../bin/$name"
  cpus=$( (nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2) )
}

@test "Version" {
  run -0 $exe --version
  [[ "$output" =~ "$name " ]]
}
@test "Help" {
  run -0 $exe --help
  [[ "$output" =~ "identity" ]]
}
@test "Check deps" {
  run -0 $exe --check
  [[ "$output" =~ "OK." ]]
}
@test "No parameters" {
  run ! $exe
}
@test "Bad option" {
  run ! $exe --semmelweiss
  [[ "$output" =~ "not defined" ]]
}
@test "Set up databases" {
  run $exe --setupdb
}
@test "List databases" {
  run -0 $exe --list
  [[ "${lines[0]}" == $'DATABASE\tVERSION\tSEQUENCES\tDBTYPE' ]]
  [[ "$output" =~ "ncbi" ]]
  [[ "$output" =~ "card" ]]
}

@test "FASTA input" {
  run -0 $exe --quiet assembly.fa
  [[ "${lines[0]}" =~ "SEQUENCE" ]]
  [[ "$output" =~ "blaZ" ]]
  [[ "$output" =~ "FOSFOMYCIN" ]]
}
@test "GENBANK input" {
  run -0 $exe --quiet assembly.gbk
  [[ "${lines[0]}" =~ "SEQUENCE" ]]
  [[ "$output" =~ "blaZ" ]]
  [[ "$output" =~ "FOSFOMYCIN" ]]
}
@test "GZIP compressed" {
  run -0 $exe --quiet assembly.fa.gz
  [[ "${lines[0]}" =~ "SEQUENCE" ]]
  [[ "$output" =~ "blaZ" ]]
  [[ "$output" =~ "FOSFOMYCIN" ]]
}
@test "BZIP2 compressed" {
  run -0 $exe --quiet assembly.fa.bz2
  [[ "${lines[0]}" =~ "SEQUENCE" ]]
  [[ "$output" =~ "blaZ" ]]
  [[ "$output" =~ "FOSFOMYCIN" ]]
}
@test "Option --quiet" {
  run -0 $exe --quiet assembly.fa
  [[ ! "$output" =~ "Processing:" ]]
}
@test "Option --csv" {
  run -0 $exe --quiet --csv assembly.fa
  [[ "${lines[0]}" =~ "SEQUENCE,START,END" ]]
}
@test "Option --noheader" {
  run -0 $exe --quiet --noheader assembly.fa
  [[ ! "${lines[0]}" =~ "SEQUENCE" ]]
}
@test "Option --threads" {
  run -0 $exe --quiet --threads $cpus assembly.gbk.gz
  [[ "$output" =~ "START" ]]
}
@test "Option --scores" {
  run -0 $exe --quiet --scores assembly.fa
  [[ "${lines[0]}" =~ $'RESISTANCE\tEVALUE\tBITSCORE' ]]
  echo "$output" | awk -F'\t' 'NR>1 && NF != 17 { exit 1 }'
  run -0 $exe --quiet assembly.fa
  [[ ! "${lines[0]}" =~ "BITSCORE" ]]
}
@test "Option --nopath" {
  run -0 $exe --quiet --nopath assembly.fa
  echo "$output" | awk -F'\t' 'NR>1 && $1 != "assembly.fa" { exit 1 }'
}
@test "Option --outfmt bed, gff, json, csv, gffseq, fasta" {
  run -0 $exe --quiet --outfmt bed assembly.fa
  echo "$output" | awk -F'\t' 'NF != 6 { exit 1 }'
  [[ "${lines[0]}" =~ $'LGJG01000038\t62415\t62796\tblaI_of_Z\t' ]]

  run -0 $exe --quiet --outfmt gff assembly.fa
  [[ "${lines[0]}" == "##gff-version 3" ]]
  [[ "$output" =~ "fuse:" ]]
  [[ "$output" =~ $'\tregion\t' ]]
  [[ "$output" =~ "ID=assembly.fa_1" ]]
  [[ "$output" =~ "Name=blaZ" ]]
  echo "$output" | awk -F'\t' 'NR>1 && NF != 9 { exit 1 }'

  run -0 $exe --quiet --outfmt gffseq assembly.fa
  [[ "${lines[0]}" == "##gff-version 3" ]]
  [[ "$output" =~ "##sequence-region" ]]
  [[ "$output" =~ $'\tregion\t' ]]
  [[ "$output" =~ "##FASTA" ]]
  [[ "$output" =~ ">LGJG01000038" ]]

  run -0 $exe --quiet --outfmt json assembly.fa
  [[ "$output" =~ '"GENE"' ]]
  [[ "$output" =~ '"blaZ"' ]]

  run -0 $exe --quiet --outfmt csv assembly.fa
  [[ "${lines[0]}" =~ "SEQUENCE,START,END" ]]

  run -0 $exe --quiet --outfmt fasta assembly.fa
  [[ "${lines[0]}" =~ ^\>blaI_of_Z_LGJG01000038:62416-62796\(-\) ]]
  [[ "${lines[1]}" =~ ^ATG ]]
  [[ "$output" =~ ">blaZ_LGJG01000038:64650-65495(+)" ]]
}

@test "Bad --minid" {
  run ! $exe --minid BADNUMBER assembly.fa
}
@test "Bad --mincov" {
  run ! $exe --mincov BADNUMBER assembly.fa
}
@test "Bad --threads" {
  run ! $exe --threads -666 assembly.fa
}
@test "Bad --outfmt" {
  run ! $exe --outfmt xyz assembly.fa
}

@test "Protein DB --minid filtering and strand (bacmet2)" {
  run -0 $exe --quiet --db bacmet2 --minid 80 assembly.fa
  [[ "${lines[0]}" =~ "%IDENTITY" ]]
  echo "$output" | awk -F'\t' 'NR>1 && $11+0 < 80 { exit 1 }'
  echo "$output" | awk -F'\t' 'NR>1 && $3+0 > $4+0 { exit 1 }'
  echo "$output" | awk -F'\t' 'NR>1 && $5 == "-" { found=1 } END { exit !found }'
}
@test "Protein DB internal stop codon in minimap" {
  perl -0777 -ne 'if (/>LGJG01000028[^\n]*\n([^>]+)/) { my $s=$1; $s=~s/\s+//g; my $sub=substr($s,3300,900); substr($sub,468,3)="CTA"; print ">c28_stop\n$sub\n"; }' assembly.fa > "$BATS_TEST_TMPDIR/c28_stop.fa"
  run -0 $exe --quiet --db bacmet2 --minid 80 "$BATS_TEST_TMPDIR/c28_stop.fa"
  [[ "$output" =~ "sh-fabI-BAC0754" ]]
  [[ "$output" =~ "=======*=======" ]]
}
@test "Post-mincov culling does not drop AAC(6')-Ib'" {
  perl -0777 -ne 'if (/(>card~~~AAC\(6\x27\)-Ib\x27~~~[^\n]*\n[^>]+)/) { print $1 }' ../db/card/sequences > "$BATS_TEST_TMPDIR/aac6.fa"
  run -0 $exe --quiet --db card "$BATS_TEST_TMPDIR/aac6.fa"
  [[ "$output" =~ "AAC(6')-Ib'" ]]
  [[ "$output" =~ "100.00" ]]
}
@test "Option --translated" {
  perl -0777 -ne 'if (/>LGJG01000038[^\n]*\n([^>]+)/) { my $s=$1; $s=~s/\s+//g; my $sub=substr($s,62000,4000); print ">c38_bla\n$sub\n"; }' assembly.fa > "$BATS_TEST_TMPDIR/c38_bla.fa"
  run -0 $exe --quiet --translated --db ncbi "$BATS_TEST_TMPDIR/c38_bla.fa"
  [[ "$output" =~ "blaZ" ]]
  [[ "$output" =~ "blaR1" ]]
}
@test "Option --db-fasta nucl, prot, and --db exclusion" {
  perl -0777 -ne 'if (/(>ncbi~~~blaZ~~~[^\n]*\n[^>]+)/) { print $1; last }' ../db/ncbi/sequences > "$BATS_TEST_TMPDIR/custom_nucl.fa"
  run -0 $exe --quiet --db-fasta "$BATS_TEST_TMPDIR/custom_nucl.fa" assembly.fa
  [[ "$output" =~ "blaZ" ]]

  perl -0777 -ne 'if (/(>bacmet2~~~sh-fabI-BAC0754~~~[^\n]*\n[^>]+)/) { print $1; last }' ../db/bacmet2/sequences > "$BATS_TEST_TMPDIR/custom_prot.fa"
  perl -0777 -ne 'if (/>LGJG01000028[^\n]*\n([^>]+)/) { my $s=$1; $s=~s/\s+//g; my $sub=substr($s,3300,900); print ">c28\n$sub\n"; }' assembly.fa > "$BATS_TEST_TMPDIR/c28.fa"
  run -0 $exe --quiet --db-fasta "$BATS_TEST_TMPDIR/custom_prot.fa" "$BATS_TEST_TMPDIR/c28.fa"
  [[ "$output" =~ "sh-fabI-BAC0754" ]]

  run ! $exe --quiet --db ncbi --db-fasta "$BATS_TEST_TMPDIR/custom_nucl.fa" assembly.fa
}

@test "Summary --csv on TSV input and TSV on CSV input" {
  $exe --quiet assembly.fa > "$BATS_TEST_TMPDIR/report.tab"
  $exe --quiet --csv assembly.fa > "$BATS_TEST_TMPDIR/report.csv"
  run -0 $exe --summary --csv "$BATS_TEST_TMPDIR/report.tab"
  [[ "${lines[0]}" =~ "#FILE,NUM_FOUND," ]]
  [[ "${lines[0]}" =~ "blaZ" ]]
  [[ "${lines[1]}" =~ "100.00" ]]
  run -0 $exe --summary "$BATS_TEST_TMPDIR/report.csv"
  [[ "${lines[0]}" =~ $'#FILE\tNUM_FOUND\t' ]]
  [[ "${lines[0]}" =~ "blaZ" ]]
  [[ "${lines[1]}" =~ "100.00" ]]
}
@test "Summary --fofn includes 0-hit samples" {
  printf ">empty_contig\nACGTACGTACGTACGTACGTACGTACGTACGT\n" > "$BATS_TEST_TMPDIR/nohits.fa"
  printf "assembly.fa\n%s/nohits.fa\n" "$BATS_TEST_TMPDIR" > "$BATS_TEST_TMPDIR/samples.txt"
  $exe --quiet --fofn "$BATS_TEST_TMPDIR/samples.txt" > "$BATS_TEST_TMPDIR/all.tab"
  run -0 $exe --summary --nopath --fofn "$BATS_TEST_TMPDIR/samples.txt" "$BATS_TEST_TMPDIR/all.tab"
  [[ "$output" =~ $'assembly.fa\t5\t' ]]
  [[ "$output" =~ $'nohits.fa\t0\t' ]]
}
@test "Summary --minid and --mincov filtering" {
  $exe --quiet --minid 50 --mincov 50 assembly.fa > "$BATS_TEST_TMPDIR/all.tab"
  run -0 $exe --summary --minid 97 "$BATS_TEST_TMPDIR/all.tab"
  [[ "${lines[0]}" =~ "dfrS1" ]]
  [[ "${lines[0]}" =~ "fosB-Sepi" ]]
  [[ ! "${lines[0]}" =~ "blaR1" ]]
  [[ "$output" =~ $'assembly.fa\t2\t' ]]
  # Without explicit --minid, hits <80% in the report are preserved
  printf "s1.fa\tc1\t1\t100\t+\tlowgene\t1-70/100\t==========.....\t0/0\t70.00\t70.00\tncbi\tACC\tprod\tRES\n" >> "$BATS_TEST_TMPDIR/all.tab"
  run -0 $exe --summary "$BATS_TEST_TMPDIR/all.tab"
  [[ "${lines[0]}" =~ "lowgene" ]]
  run -0 $exe --summary --mincov 80 "$BATS_TEST_TMPDIR/all.tab"
  [[ ! "${lines[0]}" =~ "lowgene" ]]
  [[ "$output" =~ $'s1.fa\t0\t' ]]
}
@test "Summary --count" {
  local tmp=$(mktemp)
  cat << 'EOT' > "$tmp"
#FILE	SEQUENCE	START	END	STRAND	GENE	COVERAGE	COVERAGE_MAP	GAPS	%COVERAGE	%IDENTITY	DATABASE	ACCESSION	PRODUCT	RESISTANCE
s1.fa	c1	1	100	+	blaZ	1-100/100	===	0/0	100.00	99.00	ncbi	A1	p	R
s1.fa	c1	200	300	+	blaZ	1-100/100	===	0/0	100.00	98.00	ncbi	A1	p	R
s2.fa	c1	1	100	+	mecA	1-100/100	===	0/0	100.00	99.00	ncbi	A2	p	R
EOT
  run -0 $exe --summary --count "$tmp"
  rm -f "$tmp"
  [[ "${lines[0]}" == $'#FILE\tNUM_FOUND\tblaZ\tmecA' ]]
  [[ "${lines[1]}" == $'s1.fa\t1\t2\t0' ]]
  [[ "${lines[2]}" == $'s2.fa\t1\t0\t1' ]]
}
@test "Database metadata.json files and output" {
  [[ -r ../db/card/metadata.json ]] || skip "card metadata.json not present (run fuse-getdb --db card)"
  run -0 $exe --db card assembly.fa
  [[ "$output" =~ "fullname: Comprehensive Antibiotic Resistance Database" ]]
  [[ "$output" =~ "version:" ]]
  [[ "$output" =~ "license:" ]]
  [[ "$output" =~ "If you use the results of this search, please cite:" ]]
}

@test "FASTQ input via KMA (auto-pairing, --no-pairing, ONT, prot error)" {
  [[ -r ../db/ncbi/sequences.kma.comp.b ]] || skip "kma index not built (install kma and run fuse --setupdb)"
  local tmp=$(mktemp -d)
  $exe --quiet --outfmt fasta assembly.fa | awk '/^>blaZ/{f=1;next} /^>/{f=0} f{printf "%s",$0}' > "$tmp/blaz.seq"
  local seq=$(cat "$tmp/blaz.seq")
  local len=${#seq}
  : > "$tmp/sample_R1.fastq"
  : > "$tmp/sample_R2.fastq"
  for ((i=0; i<=len-150; i+=30)); do
    local s="${seq:i:150}"
    local q=$(printf 'I%.0s' $(seq 1 ${#s}))
    printf "@r%d/1\n%s\n+\n%s\n" "$i" "$s" "$q" >> "$tmp/sample_R1.fastq"
    local rc=$(echo "$s" | rev | tr 'ACGTacgt' 'TGCAtgca')
    printf "@r%d/2\n%s\n+\n%s\n" "$i" "$rc" "$q" >> "$tmp/sample_R2.fastq"
  done
  local qfull=$(printf 'I%.0s' $(seq 1 "$len"))
  : > "$tmp/ont_reads.fastq"
  for i in 1 2 3 4 5 6 7 8; do
    printf "@ont%d\n%s\n+\n%s\n" "$i" "$seq" "$qfull" >> "$tmp/ont_reads.fastq"
  done

  run -0 $exe --db ncbi "$tmp/sample_R1.fastq"
  [[ "$output" =~ "Auto-detected paired-end mate" ]]
  [[ "$output" =~ "blaZ" ]]

  run -0 $exe --db ncbi "$tmp/sample_R1.fastq" "$tmp/sample_R2.fastq"
  [[ "$output" =~ "Consolidated paired-end reads" ]]
  [[ "$output" =~ "blaZ" ]]

  run -0 $exe --no-pairing --db ncbi "$tmp/sample_R1.fastq"
  [[ ! "$output" =~ "Auto-detected paired-end mate" ]]
  [[ "$output" =~ "mapping single-end Illumina reads" ]]

  run -0 $exe --db ncbi "$tmp/ont_reads.fastq"
  [[ "$output" =~ "detected long/ONT reads" ]]
  [[ "$output" =~ "blaZ" ]]

  run -1 $exe --db bacmet2 "$tmp/sample_R1.fastq"
  [[ "$output" =~ "only supported for nucleotide databases" ]]

  rm -rf "$tmp"
}
