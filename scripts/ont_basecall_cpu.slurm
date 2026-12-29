#!/usr/bin/env bash
# The same basecalling on a normal compute node, for when the GPU queue is long.
#   sbatch --clusters=wice --account=<your-account> scripts/ont_basecall_cpu.slurm [CHUNKSIZE]
# A repeat longer than a chunk leaves chunks with no unique sequence in them. Han et al. 2026
# (doi:10.1038/s12276-026-01683-6) use 80000 for long DMPK repeats.
#SBATCH --job-name=ont_basecall_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
bash scripts/ont_basecall.slurm cpu "${1:-10000}"
