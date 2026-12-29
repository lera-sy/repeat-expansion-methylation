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
cd "${SLURM_SUBMIT_DIR:-$PWD}"
device=${1:-cuda:all}      # "cpu" works too: slow, but the on-target signal is only ~23 MB
chunk=${2:-10000}          # samples per chunk; 10,000 (~1.1 kb of DNA) is Dorado's default for these models
calls=results/ont/calls; [ "$chunk" = 10000 ] || calls=results/ont/calls_chunk$chunk
opts=(--device "$device" --chunksize "$chunk")
[ "$device" != cpu ] || opts+=(--batchsize $(( 320000 / chunk )))
dorado=$VSC_SCRATCH/dorado-0.9.6-linux-x64/bin/dorado
models=$VSC_SCRATCH/dorado-models
mkdir -p results/ont/pod5 "$calls"

conda activate "$VSC_DATA/conda-envs/pod5"
for b in results/ont/signal/*.blow5; do
  p=results/ont/pod5/$(basename "$b" .blow5).pod5
  [ -s "$p" ] || blue-crab s2p "$b" -o "$p"
done
for id in $(basename -a results/ont/signal/*.blow5 | cut -d. -f1,2 | sort -u); do
  in=${TMPDIR:-/tmp}/$id; mkdir -p "$in"; cp results/ont/pod5/"$id".*.pod5 "$in"/
  call() {   # finished files are kept, so a rerun continues where the last one stopped
    local out=$calls/$id.$1.bam; shift
    [ -s "$out" ] && return
    "$dorado" basecaller "$@" "$in" --no-trim "${opts[@]}" > "$out.partial"
    mv "$out.partial" "$out"; echo "$(date +%H:%M) $out"
  }
  call v3.3 --modified-bases-models "$models/$(cat "$models/mods.txt")" "$models/dna_r9.4.1_e8_sup@v3.3"
  call v3.6 "$models/dna_r9.4.1_e8_sup@v3.6"
done
ls -l "$calls"
echo "basecalling done"
