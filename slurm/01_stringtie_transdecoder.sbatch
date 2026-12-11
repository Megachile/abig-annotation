#!/usr/bin/env bash
#SBATCH --job-name=abig_01_td
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
set -euo pipefail
REPO_DIR="$1"
CONFIG="$2"
"$REPO_DIR/bin/run_pipeline.sh" --config "$CONFIG" --stage transdecoder --threads "${SLURM_CPUS_PER_TASK:-4}"
