#!/usr/bin/env bash
# Size the repeat in every on-target Nanopore read. usage: size_ont.sh > results/ont/sizes.tsv
set -euo pipefail
catalog=resources/reference/pathogenic_repeats.hg38.bed
first=1
for bam in results/ont/SRR*.bam; do
  case $bam in *.all.bam) continue;; esac   # leftovers of an older version
  name=$(basename "$bam" .bam); run=${name%%.*}; locus=${name##*.}
  sample=$(awk -v r="$run" '$2==r{print $1; exit}' resources/ont_archive_contents.tsv)
  python bin/select_locus.py "$catalog" "$locus" > "${TMPDIR:-/tmp}/$name.bed"
  python bin/size_reads.py --bam "$bam" --locus "${TMPDIR:-/tmp}/$name.bed" --platform "nanopore:$run" \
    --genome resources/reference/GRCh38_no_alt.fa --sample "$sample" |
    if [ $first = 1 ]; then cat; else tail -n +2; fi
  first=0
done
