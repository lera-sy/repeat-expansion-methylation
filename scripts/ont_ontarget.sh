#!/usr/bin/env bash
# Stream the basecalled reads of one Nanopore run out of NCBI's archive, map them, and keep
# only those overlapping one repeat locus. Nothing but the on-target reads is stored.
#
# usage: ont_ontarget.sh RUN LOCUS        e.g. ont_ontarget.sh SRR17859109 FMR1
set -euo pipefail
run=$1; locus=$2
repo=${REPO:-$PWD}; cd "$repo"
contents=${CONTENTS:-resources/ont_archive_contents.tsv}
ref=${REF:-resources/reference/GRCh38_no_alt.fa}
catalog=${CATALOG:-resources/reference/pathogenic_repeats.hg38.bed}
threads=${SLURM_CPUS_PER_TASK:-4}
min_len=1000     # adaptive sampling ejects off-target reads after a few hundred bases
pad=5000

out=results/ont/$run.$locus; mkdir -p results/ont
region=$(python bin/select_locus.py "$catalog" "$locus" |
         awk -v p=$pad '{s=$2-p; if(s<1)s=1; print $1":"s"-"$3+p}')
echo "$run $locus $region"
echo "$region" | tr ":-" "\t\t" > "$out.region.bed"

stream() {
  awk -F'\t' -v r="$run" '$2==r && $5 ~ /fastq_pass\/.*\.fastq$/ {print $4, $4+$3-1, $6}' "$contents" |
  while read -r from to url; do
    curl -sSf --retry 5 -r "$from-$to" "$url" < /dev/null
  done
}
[ -n "$(awk -F'\t' -v r="$run" '$2==r' "$contents")" ] || { echo "$run is not in $contents" >&2; exit 1; }

stream |
  awk -v m=$min_len -v log_file="$out.reads.txt" '
    NR%4==1{h=$0} NR%4==2{s=$0}
    NR%4==0{n++; b+=length(s); if(length(s)>=m){k++; print h"\n"s"\n+\n"$0}}
    END{printf "reads\t%d\nbases\t%d\nkept_for_mapping\t%d\n",n,b,k > log_file}' |
  minimap2 -a -Y -x map-ont --secondary=no -t "$threads" "$ref" - 2> "$out.minimap2.log" |
  samtools view -u -L "$out.region.bed" - |      # off-target reads are dropped here, never written
  samtools sort -T "${TMPDIR:-/tmp}/$run" -o "$out.partial" -
mv "$out.partial" "$out.bam"; samtools index "$out.bam"
rm "$out.region.bed"
samtools view -F 2308 "$out.bam" | cut -f1 | sort -u > "$out.read_ids.txt"
cat "$out.reads.txt"; echo "on_target $(wc -l < "$out.read_ids.txt")"
