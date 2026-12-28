#!/usr/bin/env bash
# One Slurm array task = the raw signal of one Nanopore run. Submit from the repo with:
#   sbatch --clusters=wice --account=<your-account> scripts/ont_signal_batch.sh
#SBATCH --job-name=ont_signal
#SBATCH --array=0-6
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate "$VSC_DATA/conda-envs/repeats"
cd "$SLURM_SUBMIT_DIR"
jobs=("SRR17859109 FMR1"    # NA06905, first run
      "SRR17859101 FMR1"    # NA06905, second run
      "SRR17859098 FMR1"    # NA04026
      "SRR17859107 FMR1"    # NA05131
      "SRR17859093 FXN"     # NA16215
      "SRR17859094 FXN"     # NA15850
      "SRR17859095 DMPK")   # NA03697
python -u scripts/ont_signal.py ${jobs[$SLURM_ARRAY_TASK_ID]}
