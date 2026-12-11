#!/usr/bin/env bash
# End-to-end driver for the four-stage, non-circular abig-annotation pipeline.
# Usage:
#   bin/run_pipeline.sh --config configs/local.env [--stage <stage>] [--sample <id>] [--threads N]
#
# Stages:
#   all                  Run all stages sequentially on one node
#   transdecoder         Run TransDecoder 7 on the full merged StringTie GTF
#   stringtie_index      Build decoy-aware Salmon index for full StringTie transcripts
#   stringtie_quant      Quantify one sample (--sample ID) or all samples against full StringTie
#   stringtie_filter     Apply symmetric replicate-cohort TPM filter to StringTie quants
#   evidence_scans       Run (or verify precomputed) HMMER + SignalP6 scans on Helixer & Tiberius
#   pre_agat_and_merge   Run pre-AGAT filters, 4-stage AGAT complement, readback, and quant FASTA
#   final_index          Build decoy-aware Salmon index for canonical_quant.mrna.fasta
#   final_quant          Quantify one sample (--sample ID) or all samples against canonical index
#   qa                   Run final domain scan (optional) and write QA tables + QA_SUMMARY.md

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

CONFIG=""
STAGE="all"
SAMPLE=""
THREADS="${SLURM_CPUS_PER_TASK:-8}"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)  CONFIG="$2"; shift 2 ;;
        --stage)   STAGE="$2"; shift 2 ;;
        --sample)  SAMPLE="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        -h|--help)
            sed -n '2,18p' "$0"
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 2
            ;;
    esac
done

if [[ -z "$CONFIG" || ! -f "$CONFIG" ]]; then
    echo "ERROR: --config <path.env> is required and must exist." >&2
    exit 2
fi

# shellcheck source=/dev/null
source "$CONFIG"

export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$REPO_DIR/src${PYTHONPATH:+:$PYTHONPATH}"

# Resolve relative SAMPLE_GROUPS_TSV against repo root
SAMPLE_GROUPS_TSV="${SAMPLE_GROUPS_TSV:-configs/abig_bc_bs_groups.tsv}"
if [[ "$SAMPLE_GROUPS_TSV" != /* ]]; then
    SAMPLE_GROUPS_TSV="$REPO_DIR/$SAMPLE_GROUPS_TSV"
fi

# Defaults for optional variables
PYTHON_BIN="${PYTHON_BIN:-python3}"
GFFREAD_BIN="${GFFREAD_BIN:-gffread}"
SALMON_BIN="${SALMON_BIN:-salmon}"
SALMON_LD_LIBRARY_PATH="${SALMON_LD_LIBRARY_PATH:-}"
HMMSEARCH_BIN="${HMMSEARCH_BIN:-hmmsearch}"
# Use single-hyphen default so setting SIGNALP6_CMD="" explicitly disables SignalP 6
SIGNALP6_CMD="${SIGNALP6_CMD-signalp6}"
TRANSDECODER_BIN="${TRANSDECODER_BIN:-TransDecoder}"
AGAT_COMPLEMENT_CMD="${AGAT_COMPLEMENT_CMD:-agat_sp_complement_annotations.pl}"

STRINGTIE_MIN_TPM="${STRINGTIE_MIN_TPM:-5.0}"
STRINGTIE_MIN_GROUP_REPS="${STRINGTIE_MIN_GROUP_REPS:-3}"
TRANSDECODER_MIN_AA="${TRANSDECODER_MIN_AA:-70}"
BRIDGE_INTRON_BP="${BRIDGE_INTRON_BP:-10000}"
MULTI_LOCUS_INTRON_BP="${MULTI_LOCUS_INTRON_BP:-5000}"
ONE_SIDED_INTRON_BP="${ONE_SIDED_INTRON_BP:-10000}"
COMPACT_MAX_INTRON_BP="${COMPACT_MAX_INTRON_BP:-5000}"
COMPACT_MAX_SPAN_BP="${COMPACT_MAX_SPAN_BP:-5000}"
TE_FRACTION_CUTOFF="${TE_FRACTION_CUTOFF:-0.5}"
DOMAIN_EVALUE="${DOMAIN_EVALUE:-1e-5}"
DOMAIN_Z="${DOMAIN_Z:-161819}"
DOMAIN_QA_MIN_HMM_LEN="${DOMAIN_QA_MIN_HMM_LEN:-110}"
HELIXER_MIN_RATIO="${HELIXER_MIN_RATIO:-1.5}"
HELIXER_MIN_DIFF_BP="${HELIXER_MIN_DIFF_BP:-300}"
QUANT_EXCLUDE_MODE="${QUANT_EXCLUDE_MODE:-all_zero_cds}"
SALMON_K="${SALMON_K:-31}"
SALMON_LIBTYPE="${SALMON_LIBTYPE:-ISR}"
SALMON_MAX_READ_OCC="${SALMON_MAX_READ_OCC:-1000}"
SALMON_EXTRA_FLAGS="${SALMON_EXTRA_FLAGS:---recoverOrphans --seqBias --gcBias}"

mkdir -p "$OUT_DIR" "$OUT_DIR/ledgers" "$OUT_DIR/qa" "$WORK_DIR"

run_salmon() {
    if [[ -n "$SALMON_LD_LIBRARY_PATH" ]]; then
        LD_LIBRARY_PATH="${SALMON_LD_LIBRARY_PATH}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" "$SALMON_BIN" "$@"
    else
        "$SALMON_BIN" "$@"
    fi
}

list_samples() {
    awk -F'\t' 'NR>1 && $1!="" {print $1}' "$SAMPLE_GROUPS_TSV"
}

find_td_gff() {
    local td_dir="$WORK_DIR/transdecoder/out"
    local found=""
    if [[ -d "$td_dir" ]]; then
        IFS= read -r found < <(find "$td_dir" -maxdepth 2 \( -name '*.transdecoder.genome.gff3' -o -name '*.transdecoder.genome.gff3.gz' \) | sort) || true
    fi
    if [[ -z "$found" || ! -s "$found" ]]; then
        echo "ERROR: TransDecoder genome GFF3 not found under $td_dir" >&2
        exit 1
    fi
    printf '%s\n' "$found"
}

stage_transdecoder() {
    local td_work="$WORK_DIR/transdecoder"
    local td_out="$td_work/out"
    mkdir -p "$td_work"
    local existing=""
    if [[ -d "$td_out" ]]; then
        IFS= read -r existing < <(find "$td_out" -maxdepth 2 \( -name '*.transdecoder.genome.gff3' -o -name '*.transdecoder.genome.gff3.gz' \) | sort) || true
    fi
    if [[ -n "$existing" && -s "$existing" ]]; then
        echo "[SKIP] TransDecoder output already exists: $existing"
        return 0
    fi
    echo "[RUN] TransDecoder on $STRINGTIE_RAW_GTF"
    (
        cd "$td_work"
        "$TRANSDECODER_BIN" \
            --genome "$GENOME_FASTA" \
            --gtf "$STRINGTIE_RAW_GTF" \
            -m "$TRANSDECODER_MIN_AA" \
            -S \
            --complete_orfs_only \
            --single_best_only \
            --sensitive \
            -O "$td_out"
    ) > "$td_work/transdecoder.log" 2>&1
    local produced
    produced="$(find_td_gff)"
    echo "[DONE] TransDecoder genome GFF3: $produced"
}

build_decoy_index() {
    local fasta="$1"
    local idx_dir="$2"
    local work_dir="$3"
    mkdir -p "$work_dir"
    if [[ -s "$idx_dir/pos.bin" && -s "$idx_dir/info.json" ]]; then
        echo "[SKIP] Salmon index already exists: $idx_dir"
        return 0
    fi
    local decoys="$work_dir/decoys.txt"
    local gentrome="$work_dir/gentrome.fasta.tmp.$$"
    local tmp_idx="$idx_dir.tmp.$$"
    trap 'rm -rf "$gentrome" "$tmp_idx"' RETURN
    awk '/^>/ {print substr($1, 2)}' "$GENOME_FASTA" > "$decoys.tmp.$$"
    mv "$decoys.tmp.$$" "$decoys"
    { cat "$fasta"; printf '\n'; cat "$GENOME_FASTA"; } > "$gentrome"
    rm -rf "$tmp_idx"
    run_salmon index \
        -t "$gentrome" \
        -d "$decoys" \
        -i "$tmp_idx" \
        -k "$SALMON_K" \
        --keepDuplicates \
        -p "$THREADS" > "$work_dir/salmon_index.log" 2>&1
    rm -rf "$idx_dir"
    mv "$tmp_idx" "$idx_dir"
    rm -f "$gentrome"
    trap - RETURN
    echo "[DONE] Salmon decoy index built: $idx_dir"
}

quant_one_sample() {
    local idx_dir="$1"
    local quant_root="$2"
    local sid="$3"
    local out_s="$quant_root/$sid"
    if [[ -s "$out_s/quant.sf" && -s "$out_s/aux_info/meta_info.json" ]]; then
        echo "[SKIP] Salmon quant already complete: $sid"
        return 0
    fi
    local r1="$READS_DIR/${sid}${READS_R1_SUFFIX}"
    local r2="$READS_DIR/${sid}${READS_R2_SUFFIX}"
    test -s "$r1"
    test -s "$r2"
    mkdir -p "$quant_root"
    local tmp_s="$out_s.tmp.$$"
    rm -rf "$tmp_s"
    # shellcheck disable=SC2086
    run_salmon quant \
        -i "$idx_dir" \
        -l "$SALMON_LIBTYPE" \
        -1 "$r1" \
        -2 "$r2" \
        -p "$THREADS" \
        --maxReadOcc "$SALMON_MAX_READ_OCC" \
        $SALMON_EXTRA_FLAGS \
        -o "$tmp_s" > "$quant_root/${sid}.salmon.log" 2>&1
    test -s "$tmp_s/quant.sf"
    rm -rf "$out_s"
    mv "$tmp_s" "$out_s"
    echo "[DONE] Salmon quant complete: $sid"
}

stage_stringtie_index() {
    local st_dir="$WORK_DIR/stringtie_salmon"
    mkdir -p "$st_dir"
    local st_fa="$st_dir/stringtie_raw.fasta"
    if [[ ! -s "$st_fa" ]]; then
        "$GFFREAD_BIN" -w "$st_fa.tmp.$$" -g "$GENOME_FASTA" "$STRINGTIE_RAW_GTF" > "$st_dir/gffread.log" 2>&1
        mv "$st_fa.tmp.$$" "$st_fa"
    fi
    build_decoy_index "$st_fa" "$st_dir/index" "$st_dir"
}

stage_stringtie_quant() {
    local st_dir="$WORK_DIR/stringtie_salmon"
    if [[ -n "$SAMPLE" ]]; then
        quant_one_sample "$st_dir/index" "$st_dir/quant" "$SAMPLE"
    else
        while IFS= read -r sid; do
            quant_one_sample "$st_dir/index" "$st_dir/quant" "$sid"
        done < <(list_samples)
    fi
}

stage_stringtie_filter() {
    local st_dir="$WORK_DIR/stringtie_salmon"
    "$PYTHON_BIN" -m abig_annotation.filter_stringtie_salmon \
        --quant-dir "$st_dir/quant" \
        --groups "$SAMPLE_GROUPS_TSV" \
        --min-tpm "$STRINGTIE_MIN_TPM" \
        --min-group-reps "$STRINGTIE_MIN_GROUP_REPS" \
        --out-ids "$OUT_DIR/ledgers/stringtie_positive.ids" \
        --out-ledger "$OUT_DIR/ledgers/stringtie_salmon_filter.tsv.gz" \
        --out-summary "$OUT_DIR/ledgers/stringtie_salmon_summary.tsv"
    echo "[DONE] StringTie cohort Salmon filter complete"
}

resolve_evidence_paths() {
    local ev="$WORK_DIR/evidence"
    mkdir -p "$ev"
    for var in PRECOMPUTED_TIBERIUS_FAA PRECOMPUTED_TIBERIUS_DOMAIN_DOMTBL PRECOMPUTED_TIBERIUS_SIGNALP PRECOMPUTED_HELIXER_FAA PRECOMPUTED_HELIXER_DOMAIN_DOMTBL; do
        local val="${!var:-}"
        if [[ -n "$val" && ! -s "$val" ]]; then
            echo "ERROR: $var is set to '$val' but the file does not exist or is empty." >&2
            exit 1
        fi
    done
    TIB_FAA="${PRECOMPUTED_TIBERIUS_FAA:-$ev/tiberius.faa}"
    TIB_DOM="${PRECOMPUTED_TIBERIUS_DOMAIN_DOMTBL:-$ev/tiberius.domain.domtbl}"
    TIB_SP="${PRECOMPUTED_TIBERIUS_SIGNALP:-$ev/tiberius_signalp/prediction_results.txt}"
    HEL_FAA="${PRECOMPUTED_HELIXER_FAA:-$ev/helixer.faa}"
    HEL_DOM="${PRECOMPUTED_HELIXER_DOMAIN_DOMTBL:-$ev/helixer.domain.domtbl}"
}

stage_evidence_scans() {
    resolve_evidence_paths
    local ev="$WORK_DIR/evidence"

    if [[ ! -s "$TIB_FAA" ]]; then
        "$GFFREAD_BIN" -S -y "$TIB_FAA.tmp.$$" -g "$GENOME_FASTA" "$TIBERIUS_GFF" > "$ev/tiberius.gffread.log" 2>&1
        mv "$TIB_FAA.tmp.$$" "$TIB_FAA"
    fi
    if [[ ! -s "$HEL_FAA" ]]; then
        "$GFFREAD_BIN" -S -y "$HEL_FAA.tmp.$$" -g "$GENOME_FASTA" "$HELIXER_GFF" > "$ev/helixer.gffread.log" 2>&1
        mv "$HEL_FAA.tmp.$$" "$HEL_FAA"
    fi
    if [[ -n "${DOMAIN_HMM:-}" && -s "${DOMAIN_HMM:-}" ]]; then
        if [[ ! -s "$TIB_DOM" ]]; then
            "$HMMSEARCH_BIN" --cpu "$THREADS" -Z "$DOMAIN_Z" -E "$DOMAIN_EVALUE" --domE "$DOMAIN_EVALUE" \
                --noali --domtblout "$TIB_DOM.tmp.$$" "$DOMAIN_HMM" "$TIB_FAA" > "$ev/tiberius.hmmsearch.log" 2>&1
            mv "$TIB_DOM.tmp.$$" "$TIB_DOM"
        fi
        if [[ ! -s "$HEL_DOM" ]]; then
            "$HMMSEARCH_BIN" --cpu "$THREADS" -Z "$DOMAIN_Z" -E "$DOMAIN_EVALUE" --domE "$DOMAIN_EVALUE" \
                --noali --domtblout "$HEL_DOM.tmp.$$" "$DOMAIN_HMM" "$HEL_FAA" > "$ev/helixer.hmmsearch.log" 2>&1
            mv "$HEL_DOM.tmp.$$" "$HEL_DOM"
        fi
    fi
    if [[ ! -s "$TIB_SP" ]]; then
        if [[ -z "$SIGNALP6_CMD" ]]; then
            echo "[SKIP] SIGNALP6_CMD is empty; skipping SignalP 6 scan"
        else
            local sp_dir="$ev/tiberius_signalp"
            local sp_tmp="$ev/tiberius_signalp.tmp.$$"
            local sp_fa="$ev/tiberius.nostop.tmp.$$.faa"
            rm -rf "$sp_tmp"
            mkdir -p "$sp_tmp"
            # Strip trailing stop symbols (*) for clean SignalP 6 compatibility
            awk '/^>/{print; next}{gsub(/\*$/, ""); print}' "$TIB_FAA" > "$sp_fa"
            # shellcheck disable=SC2086
            OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
                $SIGNALP6_CMD --fastafile "$sp_fa" --output_dir "$sp_tmp" \
                --organism eukarya --mode fast --write_procs 1 > "$ev/tiberius.signalp.log" 2>&1
            rm -f "$sp_fa"
            test -s "$sp_tmp/prediction_results.txt"
            rm -rf "$sp_dir"
            mv "$sp_tmp" "$sp_dir"
        fi
    fi
    echo "[DONE] Evidence scans ready"
}

run_agat_complement() {
    local ref="$1"
    local add="$2"
    local out_gff="$3"
    local log_file="$4"
    # shellcheck disable=SC2086
    $AGAT_COMPLEMENT_CMD --ref "$ref" --add "$add" --out "$out_gff" > "$log_file" 2>&1
    test -s "$out_gff"
}

stage_pre_agat_and_merge() {
    resolve_evidence_paths
    local td_gff
    td_gff="$(find_td_gff)"
    local st_ids="$OUT_DIR/ledgers/stringtie_positive.ids"
    test -s "$st_ids"

    local mdir="$WORK_DIR/merge"
    mkdir -p "$mdir"

    echo "[RUN] Step 1: Non-circular Tiberius pre-filter"
    local tib_args=(
        --tiberius "$TIBERIUS_GFF"
        --egapx "$EGAPX_GFF"
        --repeats "$REPEATS_GFF"
        --raw-stringtie "$STRINGTIE_RAW_GTF"
        --te-cutoff "$TE_FRACTION_CUTOFF"
        --domain-evalue "$DOMAIN_EVALUE"
        --out-gff "$mdir/tiberius_filtered.gff3"
        --out-ledger "$OUT_DIR/ledgers/tiberius_filter_ledger.tsv.gz"
        --out-summary "$OUT_DIR/ledgers/tiberius_filter_summary.tsv"
    )
    [[ -s "$TIB_DOM" ]] && tib_args+=(--domain-domtbl "$TIB_DOM")
    [[ -s "$TIB_SP"  ]] && tib_args+=(--signalp "$TIB_SP")
    [[ -s "$TIB_FAA" ]] && tib_args+=(--proteins "$TIB_FAA")
    "$PYTHON_BIN" -m abig_annotation.filter_tiberius "${tib_args[@]}"

    echo "[RUN] Step 2: StringTie locus splitting and distal UTR trimming"
    "$PYTHON_BIN" -m abig_annotation.prep_stringtie \
        --gff "$td_gff" \
        --keep-ids "$st_ids" \
        --bridge-intron-bp "$BRIDGE_INTRON_BP" \
        --trim-distal-utrs \
        --out-gff "$mdir/stringtie_split.gff3" \
        --out-summary "$OUT_DIR/ledgers/stringtie_split_summary.tsv"

    echo "[RUN] Step 3: Non-circular Helixer pre-adjudication"
    local hel_args=(
        --helixer "$HELIXER_GFF"
        --tiberius-filtered "$mdir/tiberius_filtered.gff3"
        --egapx "$EGAPX_GFF"
        --split-stringtie "$mdir/stringtie_split.gff3"
        --raw-stringtie "$STRINGTIE_RAW_GTF"
        --min-ratio "$HELIXER_MIN_RATIO"
        --min-diff-bp "$HELIXER_MIN_DIFF_BP"
        --domain-evalue "$DOMAIN_EVALUE"
        --out-gff "$mdir/helixer_adjudicated.gff3"
        --out-ledger "$OUT_DIR/ledgers/helixer_adjudication_ledger.tsv"
        --out-split-ledger "$OUT_DIR/ledgers/helixer_split_locus_ledger.tsv"
        --out-summary "$OUT_DIR/ledgers/helixer_adjudication_summary.tsv"
    )
    [[ -s "$HEL_DOM" ]] && hel_args+=(--helixer-domain-domtbl "$HEL_DOM")
    [[ -s "$TIB_DOM" ]] && hel_args+=(--tiberius-domain-domtbl "$TIB_DOM")
    [[ -s "$HEL_FAA" ]] && hel_args+=(--helixer-proteins "$HEL_FAA")
    "$PYTHON_BIN" -m abig_annotation.adjudicate_helixer "${hel_args[@]}"

    echo "[RUN] Step 4: AGAT Stage 1->2 (EGAPx + adjudicated Helixer)"
    run_agat_complement "$EGAPX_GFF" "$mdir/helixer_adjudicated.gff3" "$mdir/stage2.gff3" "$mdir/stage2.agat.log"

    echo "[RUN] Step 5: StringTie chimeric tandem-bridge demotion"
    "$PYTHON_BIN" -m abig_annotation.filter_bridges \
        --split-stringtie "$mdir/stringtie_split.gff3" \
        --stage2 "$mdir/stage2.gff3" \
        --tiberius-filtered "$mdir/tiberius_filtered.gff3" \
        --multi-locus-intron-bp "$MULTI_LOCUS_INTRON_BP" \
        --one-sided-intron-bp "$ONE_SIDED_INTRON_BP" \
        --compact-max-intron-bp "$COMPACT_MAX_INTRON_BP" \
        --compact-max-span-bp "$COMPACT_MAX_SPAN_BP" \
        --out-gff "$mdir/stringtie_bridge_filtered.gff3" \
        --out-ledger "$OUT_DIR/ledgers/stringtie_bridge_ledger.tsv.gz" \
        --out-summary "$OUT_DIR/ledgers/stringtie_bridge_summary.tsv"

    echo "[RUN] Step 6: AGAT Stage 2->3 (Stage 2 + bridge-filtered StringTie)"
    run_agat_complement "$mdir/stage2.gff3" "$mdir/stringtie_bridge_filtered.gff3" "$mdir/stage3.gff3" "$mdir/stage3.agat.log"

    echo "[RUN] Step 7: AGAT Stage 3->4 (Stage 3 + filtered Tiberius)"
    run_agat_complement "$mdir/stage3.gff3" "$mdir/tiberius_filtered.gff3" "$mdir/stage4.gff3" "$mdir/stage4.agat.log"

    echo "[RUN] Step 8: Extract transcripts, verify invariants, and build collision-free Salmon FASTA"
    "$GFFREAD_BIN" -w "$mdir/all_transcripts.fasta.tmp.$$" -g "$GENOME_FASTA" "$mdir/stage4.gff3" > "$mdir/gffread.log" 2>&1
    mv "$mdir/all_transcripts.fasta.tmp.$$" "$mdir/all_transcripts.fasta"

    "$PYTHON_BIN" -m abig_annotation.build_quant_fasta \
        --egapx "$EGAPX_GFF" \
        --stage2 "$mdir/stage2.gff3" \
        --stage3 "$mdir/stage3.gff3" \
        --final "$mdir/stage4.gff3" \
        --helixer-offered "$mdir/helixer_adjudicated.gff3" \
        --stringtie-offered "$mdir/stringtie_bridge_filtered.gff3" \
        --tiberius-offered "$mdir/tiberius_filtered.gff3" \
        --all-transcripts-fasta "$mdir/all_transcripts.fasta" \
        --exclude-mode "$QUANT_EXCLUDE_MODE" \
        --out-quant-fasta "$OUT_DIR/canonical_quant.mrna.fasta.tmp.$$" \
        --out-stage-counts "$OUT_DIR/ledgers/stage_catalog_counts.tsv" \
        --out-caller-map "$OUT_DIR/ledgers/gene_caller_map.tsv" \
        --out-collisions "$OUT_DIR/ledgers/egapx_noncoding_collisions.tsv" \
        --out-roster "$OUT_DIR/ledgers/salmon_target_roster.tsv"

    # Promote canonical deliverables only after stage readback and cross-caller checks pass
    cp "$mdir/stage4.gff3" "$OUT_DIR/canonical.gff3.tmp.$$"
    mv "$OUT_DIR/canonical.gff3.tmp.$$" "$OUT_DIR/canonical.gff3"
    mv "$OUT_DIR/canonical_quant.mrna.fasta.tmp.$$" "$OUT_DIR/canonical_quant.mrna.fasta"
    "$GFFREAD_BIN" -S -y "$OUT_DIR/canonical.proteins.faa.tmp.$$" -g "$GENOME_FASTA" "$OUT_DIR/canonical.gff3" > "$mdir/gffread_prot.log" 2>&1
    mv "$OUT_DIR/canonical.proteins.faa.tmp.$$" "$OUT_DIR/canonical.proteins.faa"

    echo "[DONE] Canonical GFF3 and collision-free Salmon FASTA ready under $OUT_DIR"
}

stage_final_index() {
    local fdir="$WORK_DIR/final_salmon"
    build_decoy_index "$OUT_DIR/canonical_quant.mrna.fasta" "$fdir/index" "$fdir"
}

stage_final_quant() {
    local fdir="$WORK_DIR/final_salmon"
    if [[ -n "$SAMPLE" ]]; then
        quant_one_sample "$fdir/index" "$fdir/quant" "$SAMPLE"
    else
        while IFS= read -r sid; do
            quant_one_sample "$fdir/index" "$fdir/quant" "$sid"
        done < <(list_samples)
    fi
}

stage_qa() {
    local fdir="$WORK_DIR/final_salmon"
    local qa_dom=""
    if [[ -n "${DOMAIN_HMM:-}" && -s "${DOMAIN_HMM:-}" ]]; then
        qa_dom="$WORK_DIR/qa_final.domain.domtbl"
        if [[ ! -s "$qa_dom" || "$OUT_DIR/canonical.proteins.faa" -nt "$qa_dom" ]]; then
            "$HMMSEARCH_BIN" --cpu "$THREADS" -Z "$DOMAIN_Z" -E "$DOMAIN_EVALUE" --domE "$DOMAIN_EVALUE" \
                --noali --domtblout "$qa_dom.tmp.$$" "$DOMAIN_HMM" "$OUT_DIR/canonical.proteins.faa" \
                > "$WORK_DIR/qa_final.hmmsearch.log" 2>&1
            mv "$qa_dom.tmp.$$" "$qa_dom"
        fi
    fi
    local qa_args=(
        --final-gff "$OUT_DIR/canonical.gff3"
        --caller-map "$OUT_DIR/ledgers/gene_caller_map.tsv"
        --repeats "$REPEATS_GFF"
        --quant-dir "$fdir/quant"
        --groups "$SAMPLE_GROUPS_TSV"
        --domain-evalue "$DOMAIN_EVALUE"
        --min-hmm-len "$DOMAIN_QA_MIN_HMM_LEN"
        --te-cutoff "$TE_FRACTION_CUTOFF"
        --min-tpm "$STRINGTIE_MIN_TPM"
        --out-dir "$OUT_DIR/qa"
    )
    [[ -n "$qa_dom" && -s "$qa_dom" ]] && qa_args+=(--domain-domtbl "$qa_dom")
    "$PYTHON_BIN" -m abig_annotation.qa_report "${qa_args[@]}"
    echo "[DONE] QA report written to $OUT_DIR/qa/QA_SUMMARY.md"
}

case "$STAGE" in
    all)
        stage_transdecoder
        stage_stringtie_index
        stage_stringtie_quant
        stage_stringtie_filter
        stage_evidence_scans
        stage_pre_agat_and_merge
        stage_final_index
        stage_final_quant
        stage_qa
        ;;
    transdecoder)        stage_transdecoder ;;
    stringtie_index)     stage_stringtie_index ;;
    stringtie_quant)     stage_stringtie_quant ;;
    stringtie_filter)    stage_stringtie_filter ;;
    evidence_scans)      stage_evidence_scans ;;
    pre_agat_and_merge)  stage_pre_agat_and_merge ;;
    final_index)         stage_final_index ;;
    final_quant)         stage_final_quant ;;
    qa)                  stage_qa ;;
    *)
        echo "ERROR: Unknown stage '$STAGE'" >&2
        exit 2
        ;;
esac
