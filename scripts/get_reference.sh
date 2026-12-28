#!/usr/bin/env bash
# Reference genome (same GRCh38 build PacBio aligned to) and TRGT's disease-locus catalog.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p resources/reference && cd resources/reference

if [ ! -s GRCh38_no_alt.fa.fai ]; then
  wget -c https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
  gunzip -c GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz > GRCh38_no_alt.fa
  samtools faidx GRCh38_no_alt.fa
  rm GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
fi
wget -q -O pathogenic_repeats.hg38.bed "https://zenodo.org/records/8329210/files/pathogenic_repeats.hg38.bed?download=1"
echo "06ff62717cad4320878c9f209c01b253  pathogenic_repeats.hg38.bed" | md5sum -c

# chrX must be 156040895 bp, as in the PacBio BAM headers
awk '$1=="chrX"{print "chrX length:", $2, ($2==156040895 ? "OK" : "WRONG REFERENCE")}' GRCh38_no_alt.fa.fai
cut -f4 pathogenic_repeats.hg38.bed | cut -d';' -f1 | tr '\n' ' '; echo
