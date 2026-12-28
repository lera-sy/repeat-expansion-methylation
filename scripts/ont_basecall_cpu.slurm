#!/usr/bin/env bash
# The same basecalling on a normal compute node, for when the GPU queue is long.
#   sbatch --clusters=wice --account=<your-account> scripts/ont_basecall_cpu.slurm
#SBATCH --job-name=ont_basecall_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
bash scripts/ont_basecall.slurm cpu
