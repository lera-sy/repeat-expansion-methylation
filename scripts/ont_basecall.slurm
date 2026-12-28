#!/usr/bin/env bash
# Basecall the on-target signal again, twice:
#   v3.3  with 5mC/5hmC calls (the newest R9.4.1 model that has them)
#   v3.6  the newest R9.4.1 model, without methylation: does a better model still garble the repeat?
#   sbatch --clusters=wice --account=<your-account> scripts/ont_basecall.slurm
#SBATCH --job-name=ont_basecall
#SBATCH --partition=gpu_a100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH --gpus-per-node=1
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
cd "$SLURM_SUBMIT_DIR"
dorado=$VSC_SCRATCH/dorado-0.9.6-linux-x64/bin/dorado
models=$VSC_SCRATCH/dorado-models
mkdir -p results/ont/pod5 results/ont/calls

conda activate "$VSC_DATA/conda-envs/pod5"
for b in results/ont/signal/*.blow5; do
  p=results/ont/pod5/$(basename "$b" .blow5).pod5
  [ -s "$p" ] || blue-crab s2p "$b" -o "$p"
done
for id in $(basename -a results/ont/signal/*.blow5 | cut -d. -f1,2 | sort -u); do
  in=${TMPDIR:-/tmp}/$id; mkdir -p "$in"; cp results/ont/pod5/"$id".*.pod5 "$in"/
  "$dorado" basecaller "$models/dna_r9.4.1_e8_sup@v3.3" "$in" --no-trim \
    --modified-bases-models "$models/$(cat "$models/mods.txt")" > "results/ont/calls/$id.v3.3.bam"
  "$dorado" basecaller "$models/dna_r9.4.1_e8_sup@v3.6" "$in" --no-trim > "results/ont/calls/$id.v3.6.bam"
done
ls -l results/ont/calls
echo "basecalling done"
