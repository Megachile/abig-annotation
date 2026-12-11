"""Non-circular pre-AGAT adjudication of Helixer genes against filtered Tiberius and StringTie.

Because agat_sp_complement_annotations.pl never overwrites Stage 2 (Helixer) models
when later stages are added, obvious Helixer defects outside EGAPx CDS must be
withheld *before* Stage 2 AGAT runs. Three bounded, non-circular rules apply:

  - Rule A (domain rescue): Helixer gene is assayed and fails the target domain
    screen (e.g., PF00089), while an overlapping filtered Tiberius gene passes.
  - Rule B (major spliced disagreement): Helixer and filtered Tiberius CDS union
    lengths disagree by >= 1.5x AND >= 300 bp, zero raw StringTie transcripts
    match Helixer's CDS exon-intron chain, and >= 1 raw StringTie transcript
    fully matches a spliced overlapping split-StringTie or filtered-Tiberius chain.
  - Rule C (unified split-locus rescue): a single multi-exon filtered Tiberius
    gene overlaps >= 2 distinct non-EGAPx Helixer genes, a single raw StringTie
    transcript matches all CDS junctions of the unified Tiberius gene, and at
    least one Helixer half lacks any full compatible raw StringTie transcript.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .gff import (
    GFFRecord,
    IntervalIndex,
    cds_blocks,
    coding_models,
    interval_bp,
    read_fasta,
    read_gtf_exons,
    read_hmmer_domtbl,
    subset_gff3_by_genes,
    union_intervals,
    write_tsv,
)


def splice_chain_matches(tx: GFFRecord, raw_exons: Sequence[Tuple[int, int]]) -> bool:
    """True iff raw_exons cover every CDS base with identical internal CDS junctions."""
    cds = union_intervals(cds_blocks(tx))
    if not cds:
        return False
    left, right = cds[0][0], cds[-1][1]
    clipped = [(max(a, left), min(b, right)) for a, b in raw_exons if a <= right and b >= left]
    return clipped == cds


def matching_raw_transcripts(
    tx: GFFRecord,
    raw_exons_map: Dict[Tuple[str, str, str], List[Tuple[int, int]]],
    raw_span_index: IntervalIndex,
) -> Set[str]:
    cds = union_intervals(cds_blocks(tx))
    if not cds:
        return set()
    cand_ids = raw_span_index.query_interval(tx.site, cds[0][0], cds[-1][1])
    return {tid for tid in cand_ids if splice_chain_matches(tx, raw_exons_map[(*tx.site, tid)])}


def adjudicate_helixer(
    helixer_gff: Path,
    tiberius_filtered_gff: Path,
    egapx_gff: Path,
    split_stringtie_gff: Path,
    raw_stringtie_gtfs: Sequence[Path],
    out_gff: Path,
    out_ledger: Path,
    out_split_ledger: Path,
    out_summary: Path,
    helixer_domain_domtbl: Optional[Path] = None,
    tiberius_domain_domtbl: Optional[Path] = None,
    helixer_proteins_faa: Optional[Path] = None,
    min_ratio: float = 1.5,
    min_diff_bp: int = 300,
    domain_evalue: float = 1e-5,
) -> Dict[str, int]:
    _, egapx_coding = coding_models(egapx_gff)
    egapx_index = IntervalIndex(
        (tx.site, a, b, gid)
        for gid, txs in egapx_coding.items()
        for _, tx in txs
        for a, b in cds_blocks(tx)
    )

    hel_genes, hel_coding = coding_models(helixer_gff)
    _, tib_coding = coding_models(tiberius_filtered_gff)
    _, st_coding = coding_models(split_stringtie_gff)

    hel_index = IntervalIndex(
        (tx.site, a, b, gid)
        for gid, txs in hel_coding.items()
        for _, tx in txs
        for a, b in cds_blocks(tx)
    )
    st_txs: Dict[str, GFFRecord] = {tid: tx for txs in st_coding.values() for tid, tx in txs}
    st_index = IntervalIndex(
        (tx.site, a, b, tid)
        for tid, tx in st_txs.items()
        for a, b in cds_blocks(tx)
    )

    # Load raw StringTie exon tracks (union across provided raw GTFs; prefix tid by track index to avoid collision)
    raw_exons: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = {}
    for idx_i, gtf_path in enumerate(raw_stringtie_gtfs):
        for (contig, strand, tid), blocks in read_gtf_exons(gtf_path).items():
            raw_exons[(contig, strand, f"t{idx_i}:{tid}")] = blocks
    raw_span_index = IntervalIndex(
        ((c, s), blocks[0][0], blocks[-1][1], tid)
        for (c, s, tid), blocks in raw_exons.items()
        if blocks
    )

    h_dom = (
        set(read_hmmer_domtbl(helixer_domain_domtbl, evalue=domain_evalue, dom_evalue=domain_evalue).keys())
        if helixer_domain_domtbl
        else set()
    )
    t_dom = (
        set(read_hmmer_domtbl(tiberius_domain_domtbl, evalue=domain_evalue, dom_evalue=domain_evalue).keys())
        if tiberius_domain_domtbl
        else set()
    )
    h_assayed: Optional[Set[str]] = (
        {rid for rid, _ in read_fasta(helixer_proteins_faa)} if helixer_proteins_faa else None
    )

    # Precompute union CDS per non-EGAPx Helixer gene
    hel_cds_union: Dict[str, List[Tuple[int, int]]] = {}
    hel_non_egapx: Set[str] = set()
    for gid, txs in hel_coding.items():
        u = union_intervals(b for _, tx in txs for b in cds_blocks(tx))
        hel_cds_union[gid] = u
        if not egapx_index.query_blocks(hel_genes[gid].site, u):
            hel_non_egapx.add(gid)

    # Discover all non-EGAPx (Helixer, filtered Tiberius) overlapping pairs
    pairs: List[Tuple[str, str, int, int]] = []
    tib_to_hel: Dict[str, List[str]] = defaultdict(list)
    for t_gid in sorted(tib_coding):
        t_txs = tib_coding[t_gid]
        site = t_txs[0][1].site
        t_u = union_intervals(b for _, tx in t_txs for b in cds_blocks(tx))
        if egapx_index.query_blocks(site, t_u):
            continue
        t_bp = interval_bp(t_u)
        for h_gid in sorted(hel_index.query_blocks(site, t_u)):
            if h_gid not in hel_non_egapx:
                continue
            h_bp = interval_bp(hel_cds_union[h_gid])
            pairs.append((h_gid, t_gid, h_bp, t_bp))
            tib_to_hel[t_gid].append(h_gid)

    withhold_rules: Dict[str, Set[str]] = defaultdict(set)
    pair_rows = []
    pair_decisions: Counter = Counter()

    def tx_support(
        tx_list: Sequence[Tuple[str, GFFRecord]],
        require_spliced: bool = False,
        exclude_raw_ids: Optional[Set[str]] = None,
    ) -> Dict[str, Set[str]]:
        out: Dict[str, Set[str]] = {}
        for tid, tx in tx_list:
            if require_spliced and len(union_intervals(cds_blocks(tx))) < 2:
                continue
            hits = matching_raw_transcripts(tx, raw_exons, raw_span_index)
            if exclude_raw_ids:
                hits = hits - exclude_raw_ids
            if hits:
                out[tid] = hits
        return out

    def fmt_support(sup: Dict[str, Set[str]]) -> str:
        return ";".join(f"{tid}:{len(hits)}" for tid, hits in sorted(sup.items())) or "none"

    # Rules A & B over pairs
    for h_gid, t_gid, h_bp, t_bp in pairs:
        h_txs = hel_coding[h_gid]
        t_txs = tib_coding[t_gid]
        h_tids = {tid for tid, _ in h_txs}
        t_tids = {tid for tid, _ in t_txs}

        if helixer_domain_domtbl is None:
            h_dom_state = "unassayed"
        elif h_tids & h_dom:
            h_dom_state = "pass"
        elif h_assayed is None or h_tids <= h_assayed:
            h_dom_state = "fail"
        else:
            h_dom_state = "unassayed"
        t_dom_pass = bool(t_tids & t_dom)

        ratio = max(h_bp, t_bp) / min(h_bp, t_bp) if min(h_bp, t_bp) > 0 else 0.0
        diff_bp = abs(h_bp - t_bp)
        major_disagreement = (ratio >= min_ratio) and (diff_bp >= min_diff_bp)

        h_sup_str = t_sup_str = s_sup_str = "not_evaluated"
        splice_rec = "not_evaluated"
        if major_disagreement:
            h_sup = tx_support(h_txs, require_spliced=False)
            t_sup = tx_support(t_txs, require_spliced=True)
            t_near = {tid for _, tx in t_txs for tid in st_index.query_blocks(tx.site, cds_blocks(tx))}
            h_near = {tid for _, tx in h_txs for tid in st_index.query_blocks(tx.site, cds_blocks(tx))}
            s_cand = [(tid, st_txs[tid]) for tid in sorted(t_near & h_near)]
            s_sup = tx_support(s_cand, require_spliced=True)
            h_sup_str, t_sup_str, s_sup_str = fmt_support(h_sup), fmt_support(t_sup), fmt_support(s_sup)
            if h_sup:
                splice_rec = "ambiguous_helixer_matches"
            elif s_sup:
                splice_rec = "split_StringTie"
            elif t_sup:
                splice_rec = "Tiberius"
            else:
                splice_rec = "ambiguous_no_spliced_match"

        if t_dom_pass and h_dom_state == "fail":
            decision = "Rule_A_domain_withhold"
        elif major_disagreement and splice_rec in {"split_StringTie", "Tiberius"}:
            decision = f"Rule_B_prefer_{splice_rec}"
        else:
            decision = "retain_Helixer"

        if decision.startswith(("Rule_A", "Rule_B")):
            withhold_rules[h_gid].add(decision)
        pair_decisions[decision] += 1
        pair_rows.append(
            [
                h_gid,
                t_gid,
                h_bp,
                t_bp,
                f"{ratio:.4f}",
                diff_bp,
                int(major_disagreement),
                h_dom_state,
                int(t_dom_pass),
                h_sup_str,
                t_sup_str,
                s_sup_str,
                splice_rec,
                decision,
            ]
        )

    # Rule C: unified split-locus rescue (single multi-exon Tiberius isoform spanning >=2 non-EGAPx Helixer genes)
    split_rows = []
    n_split_candidates = 0
    n_split_unified = 0
    for t_gid, h_list in sorted(tib_to_hel.items()):
        h_unique = sorted(set(h_list))
        if len(h_unique) < 2:
            continue
        # Only consider spliced Tiberius isoforms that themselves overlap >=2 distinct non-EGAPx Helixer genes
        spanning_txs: List[Tuple[str, GFFRecord]] = []
        tx_spanned_hel: Dict[str, Set[str]] = {}
        for tid, tx in tib_coding[t_gid]:
            if len(union_intervals(cds_blocks(tx))) < 2:
                continue
            touched = {h for h in hel_index.query_blocks(tx.site, cds_blocks(tx)) if h in hel_non_egapx}
            if len(touched) >= 2:
                spanning_txs.append((tid, tx))
                tx_spanned_hel[tid] = touched
        if not spanning_txs:
            continue
        t_sup = tx_support(spanning_txs, require_spliced=True)
        if not t_sup:
            continue
        # Restrict evaluation to the Helixer halves actually spanned by the raw-ST-supported unified isoform(s)
        spanned_halves = sorted(set().union(*(tx_spanned_hel[tid] for tid in t_sup)))
        unified_raw_ids = set().union(*t_sup.values())
        n_split_candidates += 1
        # Exclude unified raw transcripts matching the full Tiberius model when checking independent half support
        half_sups = {
            h_gid: tx_support(hel_coding[h_gid], require_spliced=False, exclude_raw_ids=unified_raw_ids)
            for h_gid in spanned_halves
        }
        choose_unified = any(not half_sups[h_gid] for h_gid in spanned_halves)
        if choose_unified:
            n_split_unified += 1
            for h_gid in spanned_halves:
                withhold_rules[h_gid].add("Rule_C_unified_split_locus")
        for h_gid in spanned_halves:
            split_rows.append(
                [
                    t_gid,
                    h_gid,
                    len(spanned_halves),
                    fmt_support(t_sup),
                    fmt_support(half_sups[h_gid]),
                    "withhold_all_halves" if choose_unified else "retain_halves",
                ]
            )

    kept_genes = set(hel_genes.keys()) - set(withhold_rules.keys())
    subset_gff3_by_genes(helixer_gff, out_gff, kept_genes)

    # Append final per-Helixer-gene disposition to pair rows
    final_pair_rows = [
        [
            *row,
            "withheld" if row[0] in withhold_rules else "retained",
            ";".join(sorted(withhold_rules.get(row[0], ()))) or "none",
        ]
        for row in pair_rows
    ]
    write_tsv(
        out_ledger,
        [
            "Helixer_gene",
            "Tiberius_gene",
            "Helixer_CDS_bp",
            "Tiberius_CDS_bp",
            "CDS_ratio",
            "CDS_diff_bp",
            "major_disagreement",
            "Helixer_domain",
            "Tiberius_domain",
            "Helixer_raw_ST_match",
            "Tiberius_raw_ST_match",
            "SplitST_raw_ST_match",
            "splice_recommendation",
            "pair_decision",
            "Helixer_final_disposition",
            "Helixer_withhold_rules",
        ],
        final_pair_rows,
    )
    write_tsv(
        out_split_ledger,
        [
            "Tiberius_gene",
            "Helixer_half_gene",
            "overlapped_Helixer_genes",
            "Tiberius_raw_ST_match",
            "Helixer_half_raw_ST_match",
            "decision",
        ],
        split_rows,
    )

    summary_rows = [
        ("raw_helixer_genes", len(hel_genes)),
        ("retained_helixer_genes", len(kept_genes)),
        ("withheld_helixer_genes", len(withhold_rules)),
        ("evaluated_pairs", len(pairs)),
        ("split_locus_candidates", n_split_candidates),
        ("split_locus_unified_rescues", n_split_unified),
    ]
    for rule_combo, n in sorted(Counter(";".join(sorted(v)) for v in withhold_rules.values()).items()):
        summary_rows.append((f"withheld_by_{rule_combo}", n))
    write_tsv(out_summary, ["metric", "count"], summary_rows)

    return {"raw": len(hel_genes), "retained": len(kept_genes), "withheld": len(withhold_rules)}


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--helixer", type=Path, required=True, help="Raw Helixer GFF3")
    ap.add_argument("--tiberius-filtered", type=Path, required=True, help="Filtered Tiberius GFF3")
    ap.add_argument("--egapx", type=Path, required=True, help="Anchor EGAPx GFF3")
    ap.add_argument("--split-stringtie", type=Path, required=True, help="Split StringTie GFF3")
    ap.add_argument(
        "--raw-stringtie",
        type=Path,
        action="append",
        required=True,
        help="Raw merged StringTie GTF (repeatable)",
    )
    ap.add_argument("--helixer-domain-domtbl", type=Path, default=None, help="Optional HMMER domtbl on Helixer proteins")
    ap.add_argument("--tiberius-domain-domtbl", type=Path, default=None, help="Optional HMMER domtbl on Tiberius proteins")
    ap.add_argument("--helixer-proteins", type=Path, default=None, help="Optional Helixer protein FASTA for assay check")
    ap.add_argument("--min-ratio", type=float, default=1.5, help="Minimum CDS length ratio for Rule B (default: 1.5)")
    ap.add_argument("--min-diff-bp", type=int, default=300, help="Minimum CDS length diff bp for Rule B (default: 300)")
    ap.add_argument("--domain-evalue", type=float, default=1e-5, help="HMMER E-value cutoff (default: 1e-5)")
    ap.add_argument("--out-gff", type=Path, required=True, help="Output adjudicated Helixer GFF3")
    ap.add_argument("--out-ledger", type=Path, required=True, help="Output pair adjudication ledger TSV")
    ap.add_argument("--out-split-ledger", type=Path, required=True, help="Output split-locus ledger TSV")
    ap.add_argument("--out-summary", type=Path, required=True, help="Output summary TSV")
    args = ap.parse_args(argv)
    adjudicate_helixer(
        helixer_gff=args.helixer,
        tiberius_filtered_gff=args.tiberius_filtered,
        egapx_gff=args.egapx,
        split_stringtie_gff=args.split_stringtie,
        raw_stringtie_gtfs=args.raw_stringtie,
        out_gff=args.out_gff,
        out_ledger=args.out_ledger,
        out_split_ledger=args.out_split_ledger,
        out_summary=args.out_summary,
        helixer_domain_domtbl=args.helixer_domain_domtbl,
        tiberius_domain_domtbl=args.tiberius_domain_domtbl,
        helixer_proteins_faa=args.helixer_proteins,
        min_ratio=args.min_ratio,
        min_diff_bp=args.min_diff_bp,
        domain_evalue=args.domain_evalue,
    )


if __name__ == "__main__":
    main()
