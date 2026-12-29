#!/usr/bin/env bash
# Align the new basecalls, size the repeat and join it with 5mC, one row per read.
# Same code and same columns as the PacBio branch.
# usage: ont_methylation.sh [CHUNKSIZE]    (default 10000)
#   -> results/ont/per_read.tsv (model v3.3, with methylation), results/ont/sizes_v3.6.tsv
#      with _chunkN before .tsv for another chunk size
set -euo pipefail
ref=${REF:-resources/reference/GRCh38_no_alt.fa}
catalog=${CATALOG:-resources/reference/pathogenic_repeats.hg38.bed}
contents=${CONTENTS:-resources/ont_archive_contents.tsv}
chunk=${1:-10000}; tag=; [ "$chunk" = 10000 ] || tag=_chunk$chunk
tmp=$(mktemp -d); mkdir -p "results/ont/aligned$tag"
add() { if [ -s "$2" ]; then tail -n +2 "$1" >> "$2"; else cat "$1" > "$2"; fi; }
: > "$tmp/reads"; : > "$tmp/sizes"
for calls in "results/ont/calls$tag"/*.bam; do
  name=$(basename "$calls" .bam); IFS=. read -r run locus _ <<< "$name"
  sample=$(awk -F'\t' -v r="$run" '$2==r{print $1; exit}' "$contents")
  python bin/select_locus.py "$catalog" "$locus" > "$tmp/$locus.bed"
  chrom=$(cut -f1 "$tmp/$locus.bed")
  [ -s "$tmp/$chrom.fa" ] || samtools faidx "$ref" "$chrom" > "$tmp/$chrom.fa"
  bam=results/ont/aligned$tag/$name.bam
  samtools fastq -T MM,ML "$calls" 2>/dev/null |
    minimap2 -a -Y -y -x map-ont --secondary=no -t 4 "$tmp/$chrom.fa" - 2>/dev/null | samtools sort -o "$bam" -
  samtools index "$bam"
  if [[ $name == *.v3.3 ]]; then
    modkit extract full "$bam" - 2> "$tmp/modkit.log" | gzip > "$tmp/mods.gz"
    python bin/join_reads.py --sample "$sample.$run" --bam "$bam" --locus "$tmp/$locus.bed" --genome "$ref" \
      --mods "$tmp/mods.gz" > "$tmp/one"
    add "$tmp/one" "$tmp/reads"
  else
    python bin/size_reads.py --sample "$sample" --platform "nanopore:$run:sup_v3.6" --bam "$bam" \
      --locus "$tmp/$locus.bed" --genome "$ref" > "$tmp/one"
    add "$tmp/one" "$tmp/sizes"
  fi
  echo "$name $sample: $(($(wc -l < "$tmp/one") - 1)) reads"
done
cp "$tmp/reads" results/ont/per_read$tag.tsv; cp "$tmp/sizes" results/ont/sizes_v3.6$tag.tsv
