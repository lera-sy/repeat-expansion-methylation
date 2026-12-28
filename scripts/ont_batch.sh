#!/usr/bin/env bash
# One Slurm array task = one Nanopore run. Submit from the repo with:
#   sbatch --clusters=wice --account=<your-account> scripts/ont_batch.sh
#SBATCH --job-name=ont_ontarget
#SBATCH --array=0-5
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate "$VSC_DATA/conda-envs/repeats"
cd "$SLURM_SUBMIT_DIR"
jobs=("SRR17859101 FMR1"    # NA06905, second run
      "SRR17859098 FMR1"    # NA04026
      "SRR17859107 FMR1"    # NA05131
      "SRR17859093 FXN"     # NA16215
      "SRR17859094 FXN"     # NA15850
      "SRR17859095 DMPK")   # NA03697
bash scripts/ont_ontarget.sh ${jobs[$SLURM_ARRAY_TASK_ID]}
