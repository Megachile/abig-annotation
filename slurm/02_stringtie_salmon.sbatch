#!/usr/bin/env bash
#SBATCH --job-name=abig_02_st_sal
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=04:00:00
set -euo pipefail
REPO_DIR="$1"
CONFIG="$2"
MODE="$3"
# shellcheck source=/dev/null
source "$CONFIG"
SAMPLE_GROUPS_TSV="${SAMPLE_GROUPS_TSV:-configs/abig_bc_bs_groups.tsv}"
if [[ "$SAMPLE_GROUPS_TSV" != /* ]]; then
    SAMPLE_GROUPS_TSV="$REPO_DIR/$SAMPLE_GROUPS_TSV"
fi
case "$MODE" in
    index)
        "$REPO_DIR/bin/run_pipeline.sh" --config "$CONFIG" --stage stringtie_index --threads "${SLURM_CPUS_PER_TASK:-16}"
        ;;
    quant)
        mapfile -t SAMPLES < <(awk -F'\t' 'NR>1 && $1!="" {print $1}' "$SAMPLE_GROUPS_TSV")
        SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
        "$REPO_DIR/bin/run_pipeline.sh" --config "$CONFIG" --stage stringtie_quant --sample "$SAMPLE" --threads "${SLURM_CPUS_PER_TASK:-16}"
        ;;
    filter)
        "$REPO_DIR/bin/run_pipeline.sh" --config "$CONFIG" --stage stringtie_filter --threads 2
        ;;
    *)
        echo "Usage: $0 <repo_dir> <config> <index|quant|filter>" >&2
        exit 2
        ;;
esac
