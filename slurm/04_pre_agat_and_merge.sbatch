#!/usr/bin/env bash
#SBATCH --job-name=abig_04_merge
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
set -euo pipefail
REPO_DIR="$1"
CONFIG="$2"
# shellcheck source=/dev/null
source "$CONFIG"
if [[ -n "${APPTAINER_MODULE:-}" ]]; then
    module load "$APPTAINER_MODULE"
fi
mkdir -p "$WORK_DIR/cache"
export APPTAINER_TMPDIR="$WORK_DIR/cache"
export APPTAINER_CACHEDIR="$WORK_DIR/cache"
export SINGULARITY_TMPDIR="$WORK_DIR/cache"
export SINGULARITY_CACHEDIR="$WORK_DIR/cache"
"$REPO_DIR/bin/run_pipeline.sh" --config "$CONFIG" --stage pre_agat_and_merge --threads "${SLURM_CPUS_PER_TASK:-4}"
