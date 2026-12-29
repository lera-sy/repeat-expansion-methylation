#!/usr/bin/env bash
# Healthy controls: size every catalog repeat in HG002 and KSA001, in three ways:
# the HiFi reads (TRGT and bin/size_reads.py), the hifiasm assemblies, and the published haplotypes.
# Input is the work folder of github.com/lera-sy/hifiasm-vs-truth. Submit from the repo with:
#   sbatch --clusters=wice --account=<your-account> scripts/controls.slurm
#SBATCH --job-name=controls
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=80G
#SBATCH --time=16:00:00
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
if [ -n "${SLURM_JOB_ID:-}" ]; then
  source ~/miniconda3/etc/profile.d/conda.sh
  conda activate "$VSC_DATA/conda-envs/repeats"
  cd "$SLURM_SUBMIT_DIR"
fi
task=${SLURM_ARRAY_TASK_ID:-${1:-0}}
samples=(HG002 KSA001); karyotypes=(XY XX)
sample=${samples[$task]}; karyotype=${karyotypes[$task]}
threads=${SLURM_CPUS_PER_TASK:-4}
hvt=${HVT:-${VSC_SCRATCH_GPFS1:-}/hvt/work}/$sample
ref=${REF:-resources/reference/GRCh38_no_alt.fa}
catalog=${CATALOG:-resources/reference/pathogenic_repeats.hg38.bed}
out=${OUT:-results/controls}; mkdir -p "$out"
[ -s "$hvt/reads/child.hifi.fq.gz" ] || { echo "no reads in $hvt" >&2; exit 1; }
tmp=$(mktemp -d)

# 1. assemblies and published haplotypes
if [ ! -s "$out/$sample.contigs.tsv" ]; then
  : > "$tmp/contigs"
  for fa in "$hvt"/reference/{maternal,paternal}.fa.gz "$hvt"/assembly/{trio,hic,hifi_only}.hap{1,2}.fa.gz; do
    source_name=$(basename "$(dirname "$fa")").$(basename "$fa" .fa.gz)
    python bin/size_contigs.py --fasta "$fa" --catalog "$catalog" --genome "$ref" --threads "$threads" \
      --sample "$sample" --source "$source_name" > "$tmp/one"
    if [ -s "$tmp/contigs" ]; then tail -n +2 "$tmp/one"; else cat "$tmp/one"; fi >> "$tmp/contigs"
    echo "$(date +%T) $source_name $(cut -f5 "$tmp/one" | tail -n +2 | sort | uniq -c | tr -s ' \n' ' ')"
  done
  mv "$tmp/contigs" "$out/$sample.contigs.tsv"
fi

# 2. reads: map all, store only those at a catalog locus
if [ ! -s "$out/$sample.bam.bai" ]; then
  awk -v p=5000 'BEGIN{OFS="\t"} !/^#/ && NF {s=$2-p; if(s<0)s=0; print $1,s,$3+p}' "$catalog" > "$tmp/regions.bed"
  minimap2 -a -Y -x map-hifi --secondary=no -t "$threads" -R "@RG\tID:$sample\tSM:$sample" \
      "$ref" "$hvt/reads/child.hifi.fq.gz" 2> "$out/$sample.minimap2.log" |
    samtools view -u -L "$tmp/regions.bed" - |
    samtools sort -m 1G -T "$tmp/sort" -o "$tmp/reads.bam" -
  mv "$tmp/reads.bam" "$out/$sample.bam"; samtools index "$out/$sample.bam"
fi
echo "$(date +%T) reads at a locus: $(samtools view -c -F 2308 "$out/$sample.bam")"

# 3. reads: size with TRGT and with this repo's own sizer
trgt genotype --threads "$threads" --genome "$ref" --reads "$out/$sample.bam" --repeats "$catalog" \
  --karyotype "$karyotype" --sample-name "$sample" --output-prefix "$tmp/trgt"
mv "$tmp/trgt.vcf.gz" "$out/$sample.trgt.vcf.gz"

: > "$tmp/sizes"
grep -v '^#' "$catalog" | while IFS= read -r line; do
  printf '%s\n' "$line" > "$tmp/locus.bed"
  samtools view -b -L "$tmp/locus.bed" "$out/$sample.bam" > "$tmp/locus.bam"
  python bin/size_reads.py --bam "$tmp/locus.bam" --locus "$tmp/locus.bed" --platform "pacbio:wgs" \
    --genome "$ref" --sample "$sample" > "$tmp/one"
  if [ -s "$tmp/sizes" ]; then tail -n +2 "$tmp/one"; else cat "$tmp/one"; fi >> "$tmp/sizes"
done
mv "$tmp/sizes" "$out/$sample.reads.tsv"
echo "$(date +%T) DONE $sample: $(tail -n +2 "$out/$sample.reads.tsv" | cut -f3 | sort -u | wc -l) loci with reads"
