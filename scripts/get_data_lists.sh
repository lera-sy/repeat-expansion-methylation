#!/usr/bin/env bash
# Download the PacBio BAMs, and list the matching Nanopore runs and where NCBI keeps them.
set -euo pipefail
cd "$(dirname "$0")/.."; mkdir -p resources/pacbio
url=https://downloads.pacbcloud.com/public/dataset/PureTargetRE/RevioSPRQ/Coriell24/PBMM2-BAM-Input-For-IGV-And-TRGT
tail -n +2 config/samples.tsv | cut -f5 | while read -r bam; do
  for f in "$bam" "$bam.bai"; do wget -q -c -P resources/pacbio "$url/$f"; done
done

fields=run_accession,sample_title,sample_alias,library_name,instrument_model,read_count,fastq_bytes
curl -sSf "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA786382&result=read_run&fields=$fields&format=tsv" > resources/ont_runs.tsv
grep -E "NA(06905|04026|05131|16215|15850|03697)" resources/ont_runs.tsv > resources/ont_overlap.tsv
grep slow5 resources/ont_overlap.tsv | cut -f1 | while read -r run; do
  curl -sSf "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$run&accept-alternate-locations=yes" > "resources/sdl_$run.json"
done
python scripts/list_remote_tars.py NA06905 NA04026 NA05131 NA16215 NA15850 NA03697 > resources/ont_archive_contents.tsv
wc -l resources/ont_archive_contents.tsv
