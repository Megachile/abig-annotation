#!/usr/bin/env bash
# Submit the full abig-annotation pipeline as a dependency-chained SLURM workflow.
# Usage: slurm/submit_all.sh <config.env> [log_dir]
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <config.env> [log_dir]" >&2
    exit 2
fi

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="$(realpath "$1")"
LOG_DIR="${2:-$REPO_DIR/logs}"
mkdir -p "$LOG_DIR"

# shellcheck source=/dev/null
source "$CONFIG"
SAMPLE_GROUPS_TSV="${SAMPLE_GROUPS_TSV:-configs/abig_bc_bs_groups.tsv}"
if [[ "$SAMPLE_GROUPS_TSV" != /* ]]; then
    SAMPLE_GROUPS_TSV="$REPO_DIR/$SAMPLE_GROUPS_TSV"
fi

N_SAMPLES="$(awk -F'\t' 'NR>1 && $1!="" {c++} END{print c+0}' "$SAMPLE_GROUPS_TSV")"
if (( N_SAMPLES <= 0 )); then
    echo "ERROR: No samples found in $SAMPLE_GROUPS_TSV" >&2
    exit 1
fi
MAX_IDX=$((N_SAMPLES - 1))

SBATCH_BIN="${SBATCH_CMD:-sbatch}"
COMMON_ARGS=()
[[ -n "${SLURM_ACCOUNT:-}" ]] && COMMON_ARGS+=(--account="$SLURM_ACCOUNT")
[[ -n "${SLURM_PARTITION:-}" ]] && COMMON_ARGS+=(--partition="$SLURM_PARTITION")

sub() {
    local raw
    raw="$("$SBATCH_BIN" --parsable "${COMMON_ARGS[@]}" "$@")"
    printf '%s\n' "${raw%%;*}"
}

J_TD="$(sub -o "$LOG_DIR/01_td_%j.out" -e "$LOG_DIR/01_td_%j.err" \
    "$REPO_DIR/slurm/01_stringtie_transdecoder.sbatch" "$REPO_DIR" "$CONFIG")"

J_ST_IDX="$(sub -o "$LOG_DIR/02_st_idx_%j.out" -e "$LOG_DIR/02_st_idx_%j.err" \
    "$REPO_DIR/slurm/02_stringtie_salmon.sbatch" "$REPO_DIR" "$CONFIG" index)"

J_ST_Q="$(sub --dependency="afterok:$J_ST_IDX" --array="0-${MAX_IDX}%10" \
    -o "$LOG_DIR/02_st_q_%A_%a.out" -e "$LOG_DIR/02_st_q_%A_%a.err" \
    "$REPO_DIR/slurm/02_stringtie_salmon.sbatch" "$REPO_DIR" "$CONFIG" quant)"

J_ST_FILT="$(sub --dependency="afterok:$J_ST_Q" --cpus-per-task=2 --mem=16G --time=00:30:00 \
    -o "$LOG_DIR/02_st_filt_%j.out" -e "$LOG_DIR/02_st_filt_%j.err" \
    "$REPO_DIR/slurm/02_stringtie_salmon.sbatch" "$REPO_DIR" "$CONFIG" filter)"

J_EVID="$(sub -o "$LOG_DIR/03_evid_%j.out" -e "$LOG_DIR/03_evid_%j.err" \
    "$REPO_DIR/slurm/03_evidence_scans.sbatch" "$REPO_DIR" "$CONFIG")"

J_MERGE="$(sub --dependency="afterok:${J_TD}:${J_ST_FILT}:${J_EVID}" \
    -o "$LOG_DIR/04_merge_%j.out" -e "$LOG_DIR/04_merge_%j.err" \
    "$REPO_DIR/slurm/04_pre_agat_and_merge.sbatch" "$REPO_DIR" "$CONFIG")"

J_FIN_IDX="$(sub --dependency="afterok:$J_MERGE" \
    -o "$LOG_DIR/05_fin_idx_%j.out" -e "$LOG_DIR/05_fin_idx_%j.err" \
    "$REPO_DIR/slurm/05_final_salmon_and_qa.sbatch" "$REPO_DIR" "$CONFIG" index)"

J_FIN_Q="$(sub --dependency="afterok:$J_FIN_IDX" --array="0-${MAX_IDX}%10" \
    -o "$LOG_DIR/05_fin_q_%A_%a.out" -e "$LOG_DIR/05_fin_q_%A_%a.err" \
    "$REPO_DIR/slurm/05_final_salmon_and_qa.sbatch" "$REPO_DIR" "$CONFIG" quant)"

J_QA="$(sub --dependency="afterok:$J_FIN_Q" --cpus-per-task=8 --mem=32G --time=02:00:00 \
    -o "$LOG_DIR/05_qa_%j.out" -e "$LOG_DIR/05_qa_%j.err" \
    "$REPO_DIR/slurm/05_final_salmon_and_qa.sbatch" "$REPO_DIR" "$CONFIG" qa)"

printf 'Submitted pipeline chain (%d samples):\n' "$N_SAMPLES"
printf '  01 TransDecoder:      %s\n' "$J_TD"
printf '  02 StringTie index:   %s\n' "$J_ST_IDX"
printf '  02 StringTie quant:   %s (array 0-%d)\n' "$J_ST_Q" "$MAX_IDX"
printf '  02 StringTie filter:  %s\n' "$J_ST_FILT"
printf '  03 Evidence scans:    %s\n' "$J_EVID"
printf '  04 Pre-AGAT & merge:  %s\n' "$J_MERGE"
printf '  05 Final index:       %s\n' "$J_FIN_IDX"
printf '  05 Final quant:       %s (array 0-%d)\n' "$J_FIN_Q" "$MAX_IDX"
printf '  05 QA summary:        %s\n' "$J_QA"
