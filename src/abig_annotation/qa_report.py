"""Generate comprehensive QA summary tables for the canonical complemented annotation.

Computes:
  1. Per-library and pooled mapping / decoy rates from Salmon aux_info/meta_info.json.
  2. Gene-level TPM and estimated fragment matrices across replicate cohorts.
  3. Named-TE >= 50% CDS burden per caller.
  4. Non-overlapping representative target-domain (e.g., PF00089) genomic spans.
  5. Compact markdown summary report (QA_SUMMARY.md) for human and downstream review.
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .filter_stringtie_salmon import load_groups
from .gff import (
    cds_blocks,
    coding_models,
    interval_bp,
    read_gff3,
    read_hmmer_domtbl,
    read_repeats_gff,
    read_tsv,
    repeat_overlap_bp,
    union_intervals,
    write_tsv,
)


def project_domain_to_genome(tx, aa_start: int, aa_end: int) -> Tuple[int, int]:
    """Project 1-based amino-acid coordinates onto genomic (start, end) CDS bounds."""
    ordered = tx.cds if tx.strand == "+" else tx.cds[::-1]
    phase = ordered[0][2]
    before, after = phase + 3 * (aa_start - 1), phase + 3 * aa_end
    offset = 0
    coords: List[Tuple[int, int]] = []
    for left, right, _ in ordered:
        n = right - left + 1
        a, b = max(offset, before), min(offset + n, after)
        if b > a:
            if tx.strand == "+":
                coords.append((left + a - offset, left + b - offset - 1))
            else:
                coords.append((right - b + offset + 1, right - a + offset))
        offset += n
    if not coords:
        raise ValueError(f"Domain coordinates {aa_start}-{aa_end} out of CDS range for transcript {tx.attrs.get('ID', '?')}")
    return min(x for x, _ in coords), max(y for _, y in coords)


def nonoverlapping_domain_spans(
    domtbl_path: Path,
    txs: Dict,
    gene_caller: Dict[str, str],
    evalue: float = 1e-5,
    min_hmm_len: int = 110,
) -> Tuple[int, int, Counter, List[List[object]]]:
    """Count greedy non-overlapping same-strand representative domain spans."""
    raw_hits = read_hmmer_domtbl(domtbl_path, evalue=evalue, dom_evalue=evalue, min_hmm_len=min_hmm_len)
    best_by_gene: Dict[str, Tuple[float, str, int, int]] = {}
    for tid, hits in raw_hits.items():
        if tid not in txs or not txs[tid].cds:
            continue
        tx = txs[tid]
        parent = tx.attrs.get("Parent", "").split(",")[0]
        # Pick highest-bitscore domain hit per gene
        best = max(hits, key=lambda h: (h[2], -(h[0])))
        g_left, g_right = project_domain_to_genome(tx, best[5], best[6])
        prev = best_by_gene.get(parent)
        if prev is None or best[2] > prev[0]:
            best_by_gene[parent] = (best[2], tid, g_left, g_right)

    by_site: Dict[Tuple[str, str], List[Tuple[int, int, str, str, float]]] = defaultdict(list)
    for parent, (bits, tid, left, right) in best_by_gene.items():
        by_site[txs[tid].site].append((right, left, parent, tid, bits))

    nonov_genes: Set[str] = set()
    rows: List[List[object]] = []
    caller_nonov: Counter = Counter()

    for (contig, strand), entries in sorted(by_site.items()):
        rightmost = 0
        for right, left, parent, tid, bits in sorted(entries):
            selected = left > rightmost
            if selected:
                nonov_genes.add(parent)
                rightmost = right
                caller_nonov[gene_caller.get(parent, "unknown")] += 1
            rows.append([parent, gene_caller.get(parent, "unknown"), tid, contig, strand, left, right, f"{bits:.1f}", int(selected)])

    return len(best_by_gene), len(nonov_genes), caller_nonov, rows


def qa_report(
    final_gff: Path,
    caller_map_tsv: Path,
    repeats_gff: Path,
    quant_dir: Path,
    groups_tsv: Path,
    out_dir: Path,
    domain_domtbl: Optional[Path] = None,
    domain_evalue: float = 1e-5,
    min_hmm_len: int = 110,
    te_fraction_cutoff: float = 0.5,
    min_tpm: float = 5.0,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    genes, txs = read_gff3(final_gff)
    coding: Dict[str, List[Tuple[str, object]]] = defaultdict(list)
    for tid, tx in txs.items():
        if tx.cds:
            parent = tx.attrs.get("Parent", "").split(",")[0]
            if parent in genes:
                coding[parent].append((tid, tx))
    gene_caller = {r["gene_id"]: r["caller"] for r in read_tsv(caller_map_tsv)}

    group_names, groups = load_groups(groups_tsv)
    all_samples = [s for g in group_names for s in groups[g]]

    # 1. Per-library mapping and decoy rates from Salmon meta_info.json
    map_rows = []
    tissue_totals: Dict[str, Counter] = defaultdict(Counter)
    tx_to_gene = {tid: tx.attrs.get("Parent", "").split(",")[0] for tid, tx in txs.items()}
    gene_tpm: Dict[str, Dict[str, float]] = defaultdict(lambda: defaultdict(float))
    gene_reads: Dict[str, Dict[str, float]] = defaultdict(lambda: defaultdict(float))

    for group in group_names:
        prefix = group[:2]
        for sample in groups[group]:
            sdir = quant_dir / sample
            meta = json.loads((sdir / "aux_info/meta_info.json").read_text(encoding="utf-8"))
            n_proc = int(meta["num_processed"])
            n_map = int(meta["num_mapped"])
            n_decoy = int(meta.get("num_decoy_fragments", 0))
            map_pct = 100.0 * n_map / n_proc if n_proc else 0.0
            decoy_pct = 100.0 * n_decoy / n_proc if n_proc else 0.0
            map_rows.append([sample, group, prefix, n_proc, n_map, n_decoy, f"{map_pct:.4f}", f"{decoy_pct:.4f}"])
            tissue_totals[prefix]["processed"] += n_proc
            tissue_totals[prefix]["mapped"] += n_map
            tissue_totals[prefix]["decoy"] += n_decoy

            with (sdir / "quant.sf").open("rt", encoding="utf-8") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    tid = row["Name"]
                    gid = tx_to_gene.get(tid, tid)
                    gene_tpm[gid][sample] += float(row["TPM"])
                    gene_reads[gid][sample] += float(row["NumReads"])

    write_tsv(
        out_dir / "mapping_per_library.tsv",
        ["sample", "group", "tissue_prefix", "num_processed", "num_mapped", "num_decoy", "mapped_pct", "decoy_pct"],
        map_rows,
    )

    pooled_map_rows = []
    for prefix, c in sorted(tissue_totals.items()):
        mp = 100.0 * c["mapped"] / c["processed"] if c["processed"] else 0.0
        dp = 100.0 * c["decoy"] / c["processed"] if c["processed"] else 0.0
        pooled_map_rows.append([prefix, c["processed"], c["mapped"], c["decoy"], f"{mp:.4f}", f"{dp:.4f}"])
    write_tsv(
        out_dir / "mapping_pooled.tsv",
        ["tissue_prefix", "num_processed", "num_mapped", "num_decoy", "mapped_pct", "decoy_pct"],
        pooled_map_rows,
    )

    # 2. Named-TE burden per caller on coding genes
    repeat_track, _ = read_repeats_gff(repeats_gff)
    te_rows = []
    te_by_caller: Dict[str, Counter] = defaultdict(Counter)
    gene_is_te: Dict[str, bool] = {}

    for gid in sorted(coding):
        txs_g = coding[gid]
        blocks = union_intervals(b for _, tx in txs_g for b in cds_blocks(tx))
        cds_bp = interval_bp(blocks)
        named_bp = repeat_overlap_bp(repeat_track, genes[gid].contig, "named_TE", blocks)
        is_te = cds_bp > 0 and (named_bp >= te_fraction_cutoff * cds_bp)
        gene_is_te[gid] = is_te
        cl = gene_caller.get(gid, "unknown")
        te_by_caller[cl]["coding_genes"] += 1
        te_by_caller[cl]["named_te_ge50"] += int(is_te)
        te_frac = (named_bp / cds_bp) if cds_bp else 0.0
        te_rows.append([gid, cl, genes[gid].contig, genes[gid].strand, cds_bp, named_bp, f"{te_frac:.4f}", int(is_te)])

    write_tsv(
        out_dir / "repeat_by_coding_gene.tsv.gz",
        ["gene_id", "caller", "contig", "strand", "CDS_union_bp", "named_TE_bp", "named_TE_fraction", "named_TE_ge50"],
        te_rows,
    )
    te_summary = []
    tot_added_genes = tot_added_te = 0
    for cl in ("EGAPx", "Helixer", "StringTie", "Tiberius"):
        n_g = te_by_caller[cl]["coding_genes"]
        n_te = te_by_caller[cl]["named_te_ge50"]
        pct = 100.0 * n_te / n_g if n_g else 0.0
        te_summary.append([cl, n_g, n_te, f"{pct:.2f}"])
        if cl != "EGAPx":
            tot_added_genes += n_g
            tot_added_te += n_te
    te_summary.append(["ALL_ADDED", tot_added_genes, tot_added_te, f"{100.0*tot_added_te/tot_added_genes:.2f}" if tot_added_genes else "0.00"])
    write_tsv(out_dir / "repeat_summary.tsv", ["caller", "coding_genes", "named_TE_ge50", "named_TE_pct"], te_summary)

    # 3. Gene-level expression summary across cohorts
    expr_rows = []
    expressed_non_te_added = Counter()
    silent_added = Counter()
    for gid in sorted(genes):
        cl = gene_caller.get(gid, "unknown")
        g_tpms = gene_tpm.get(gid, {})
        g_rds = gene_reads.get(gid, {})
        max_tpm = max((g_tpms.get(s, 0.0) for s in all_samples), default=0.0)
        med_tpms = [statistics.median(g_tpms.get(s, 0.0) for s in groups[g]) for g in group_names]
        med_rds = [statistics.median(g_rds.get(s, 0.0) for s in groups[g]) for g in group_names]
        is_coding = gid in coding
        is_te = gene_is_te.get(gid, False)
        if cl != "EGAPx" and is_coding:
            if not is_te and any(m >= min_tpm for m in med_tpms):
                expressed_non_te_added[cl] += 1
            if max_tpm < 1.0:
                silent_added[cl] += 1
        expr_rows.append(
            [
                gid,
                cl,
                genes[gid].kind,
                int(is_coding),
                int(is_te),
                f"{max_tpm:.4f}",
                *[f"{m:.4f}" for m in med_tpms],
                *[f"{r:.2f}" for r in med_rds],
            ]
        )

    write_tsv(
        out_dir / "gene_expression_summary.tsv.gz",
        ["gene_id", "caller", "gene_kind", "is_coding", "named_TE_ge50", "max_TPM"]
        + [f"median_TPM_{g}" for g in group_names]
        + [f"median_reads_{g}" for g in group_names],
        expr_rows,
    )

    # 4. Optional target-domain span census
    n_dom_genes = n_dom_nonov = 0
    dom_by_caller: Counter = Counter()
    if domain_domtbl is not None and domain_domtbl.is_file():
        n_dom_genes, n_dom_nonov, dom_by_caller, dom_rows = nonoverlapping_domain_spans(
            domain_domtbl, txs, gene_caller, evalue=domain_evalue, min_hmm_len=min_hmm_len
        )
        write_tsv(
            out_dir / "domain_spans.tsv",
            ["gene_id", "caller", "transcript_id", "contig", "strand", "start", "end", "bitscore", "in_nonoverlap_set"],
            dom_rows,
        )

    # 5. Compact Markdown QA summary
    md = ["# Canonical Annotation Complement QA Summary", ""]
    md.append("## Pooled Salmon mapping and decoy rates")
    md.append("")
    md.append("| Tissue | Processed fragments | Mapped (%) | Decoy (%) |")
    md.append("| --- | ---: | ---: | ---: |")
    for row in pooled_map_rows:
        md.append(f"| {row[0]} | {row[1]:,} | {row[4]}% | {row[5]}% |")
    md.append("")
    md.append("## Coding gene counts, named-TE burden, and expression")
    md.append("")
    md.append("| Caller | Coding genes | Named TE >=50% | Expressed non-TE (group median TPM >=5) | Silent (max TPM <1) |")
    md.append("| --- | ---: | ---: | ---: | ---: |")
    for cl in ("EGAPx", "Helixer", "StringTie", "Tiberius"):
        n_g = te_by_caller[cl]["coding_genes"]
        n_te = te_by_caller[cl]["named_te_ge50"]
        pct = f"{100.0*n_te/n_g:.2f}%" if n_g else "0.00%"
        exp_str = str(expressed_non_te_added[cl]) if cl != "EGAPx" else "—"
        sil_str = str(silent_added[cl]) if cl != "EGAPx" else "—"
        md.append(f"| {cl} | {n_g:,} | {n_te:,} ({pct}) | {exp_str} | {sil_str} |")
    tot_added_pct = f"{100.0*tot_added_te/tot_added_genes:.2f}%" if tot_added_genes else "0.00%"
    md.append(
        f"| **ALL ADDED** | **{tot_added_genes:,}** | **{tot_added_te:,} ({tot_added_pct})** | **{sum(expressed_non_te_added.values()):,}** | **{sum(silent_added.values()):,}** |"
    )
    if domain_domtbl is not None and domain_domtbl.is_file():
        md.append("")
        md.append("## Target domain non-overlapping genomic spans")
        md.append("")
        md.append(f"- Passing genes: **{n_dom_genes:,}**")
        md.append(f"- Non-overlapping representative spans: **{n_dom_nonov:,}**")
        for cl in ("EGAPx", "Helixer", "StringTie", "Tiberius"):
            md.append(f"  - {cl}: {dom_by_caller[cl]:,}")
    md.append("")
    (out_dir / "QA_SUMMARY.md").write_text("\n".join(md), encoding="utf-8")


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--final-gff", type=Path, required=True)
    ap.add_argument("--caller-map", type=Path, required=True)
    ap.add_argument("--repeats", type=Path, required=True)
    ap.add_argument("--quant-dir", type=Path, required=True)
    ap.add_argument("--groups", type=Path, required=True)
    ap.add_argument("--domain-domtbl", type=Path, default=None)
    ap.add_argument("--domain-evalue", type=float, default=1e-5)
    ap.add_argument("--min-hmm-len", type=int, default=110)
    ap.add_argument("--te-cutoff", type=float, default=0.5)
    ap.add_argument("--min-tpm", type=float, default=5.0)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    qa_report(
        final_gff=args.final_gff,
        caller_map_tsv=args.caller_map,
        repeats_gff=args.repeats,
        quant_dir=args.quant_dir,
        groups_tsv=args.groups,
        out_dir=args.out_dir,
        domain_domtbl=args.domain_domtbl,
        domain_evalue=args.domain_evalue,
        min_hmm_len=args.min_hmm_len,
        te_fraction_cutoff=args.te_cutoff,
        min_tpm=args.min_tpm,
    )


if __name__ == "__main__":
    main()
