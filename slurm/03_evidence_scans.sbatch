#!/usr/bin/env bash
#SBATCH --job-name=abig_03_evid
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
set -euo pipefail
REPO_DIR="$1"
CONFIG="$2"
"$REPO_DIR/bin/run_pipeline.sh" --config "$CONFIG" --stage evidence_scans --threads "${SLURM_CPUS_PER_TASK:-8}"
