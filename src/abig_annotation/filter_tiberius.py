"""Non-circular pre-AGAT filter for unmasked ab initio (Tiberius) gene predictions.

Because Tiberius was run without genome softmasking, raw predictions contain tens
of thousands of transposable-element (TE) ORFs and unsupported ab initio calls.
This module filters raw Tiberius predictions strictly from genomic and sequence
evidence (zero prior-Salmon circularity):

  - EGAPx_CDS_overlap: overlaps same-strand EGAPx CDS (excluded; EGAPx is anchor).
  - no_CDS: no coding exons (excluded).
  - tier_A_domain: passes target HMMER domain screen (e.g., PF00089, E <= 1e-5,
    domE <= 1e-5) — retained regardless of repeat overlap to rescue tandem
    effectors mis-masked as repeats.
  - tier_A_signalp_nonTE: SignalP 6 eukaryotic SP positive and <50% named-TE CDS.
  - tier_A_signalp_TE_supported: SignalP 6 SP positive, >=50% named-TE CDS, AND
    same-strand exon overlap with raw merged StringTie transcripts.
  - tier_B_nonTE_stringtie: <50% named-TE CDS AND same-strand exon overlap with
    raw merged StringTie transcripts.
  - Excluded dispositions: excluded_named_TE_signalp_unsupported,
    excluded_named_TE, excluded_nonTE_no_stringtie.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .gff import (
    IntervalIndex,
    cds_blocks,
    coding_models,
    interval_bp,
    read_fasta,
    read_gtf_exons,
    read_hmmer_domtbl,
    read_repeats_gff,
    read_signalp6,
    repeat_overlap_bp,
    subset_gff3_by_genes,
    union_intervals,
    write_tsv,
)

KEPT_DISPOSITIONS = {
    "tier_A_domain",
    "tier_A_signalp_nonTE",
    "tier_A_signalp_TE_supported",
    "tier_B_nonTE_stringtie",
}


def classify_tiberius_gene(
    egapx_overlap: bool,
    cds_bp: int,
    named_te_bp: int,
    raw_stringtie_overlap: bool,
    domain_pass: bool,
    signalp_pass: bool,
    te_fraction_cutoff: float = 0.5,
) -> str:
    if egapx_overlap:
        return "EGAPx_CDS_overlap"
    if cds_bp <= 0:
        return "no_CDS"
    repeat_heavy = named_te_bp >= te_fraction_cutoff * cds_bp
    if domain_pass:
        return "tier_A_domain"
    if signalp_pass:
        if not repeat_heavy:
            return "tier_A_signalp_nonTE"
        if raw_stringtie_overlap:
            return "tier_A_signalp_TE_supported"
        return "excluded_named_TE_signalp_unsupported"
    if repeat_heavy:
        return "excluded_named_TE"
    if raw_stringtie_overlap:
        return "tier_B_nonTE_stringtie"
    return "excluded_nonTE_no_stringtie"


def filter_tiberius(
    tiberius_gff: Path,
    egapx_gff: Path,
    repeats_gff: Path,
    raw_stringtie_gtfs: Sequence[Path],
    out_gff: Path,
    out_ledger: Path,
    out_summary: Path,
    domain_domtbl: Optional[Path] = None,
    signalp_txt: Optional[Path] = None,
    proteins_faa: Optional[Path] = None,
    te_fraction_cutoff: float = 0.5,
    domain_evalue: float = 1e-5,
) -> Dict[str, int]:
    _, egapx_coding = coding_models(egapx_gff)
    egapx_index = IntervalIndex(
        (tx.site, a, b, gid)
        for gid, txs in egapx_coding.items()
        for _, tx in txs
        for a, b in cds_blocks(tx)
    )

    tib_genes, tib_coding = coding_models(tiberius_gff)

    # Index raw StringTie exons (same-strand union across supplied GTFs)
    st_exons: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
    for gtf_path in raw_stringtie_gtfs:
        for (contig, strand, _tid), blocks in read_gtf_exons(gtf_path).items():
            st_exons[(contig, strand)].extend(blocks)
    st_index = IntervalIndex(
        (site, a, b, "raw_st")
        for site, blocks in st_exons.items()
        for a, b in union_intervals(blocks)
    )

    repeat_track, _ = read_repeats_gff(repeats_gff)

    domain_hits: Set[str] = set()
    if domain_domtbl is not None:
        domain_hits = set(
            read_hmmer_domtbl(domain_domtbl, evalue=domain_evalue, dom_evalue=domain_evalue).keys()
        )

    signalp_calls: Dict[str, str] = {}
    if signalp_txt is not None:
        signalp_calls = read_signalp6(signalp_txt)

    assayed_proteins: Optional[Set[str]] = None
    if proteins_faa is not None:
        protein_lens = {rid: len(seq.rstrip("*")) for rid, seq in read_fasta(proteins_faa)}
        assayed_proteins = set(protein_lens.keys())
        if signalp_calls:
            # SignalP 6 skips sequences shorter than 10 aa
            eligible = {rid for rid, length in protein_lens.items() if length >= 10}
            if not (eligible <= signalp_calls.keys()):
                missing = len(eligible - signalp_calls.keys())
                raise ValueError(f"SignalP output missing {missing} protein IDs (>=10 aa) from {proteins_faa}")

    counts: Counter = Counter()
    kept_genes: Set[str] = set()
    rows = []

    for gid in sorted(tib_genes):
        gene = tib_genes[gid]
        txs = tib_coding.get(gid, [])
        tids = [tid for tid, _ in txs]
        blocks = union_intervals(block for _, tx in txs for block in cds_blocks(tx))
        cds_bp = interval_bp(blocks)

        egapx_hits = egapx_index.query_blocks(gene.site, blocks) if blocks else set()
        named_te_bp = 0
        if blocks:
            named_te_bp = repeat_overlap_bp(repeat_track, gene.contig, "named_TE", blocks)
            assert 0 <= named_te_bp <= cds_bp, f"{gid}: named_te_bp={named_te_bp} > cds_bp={cds_bp}"

        raw_st = bool(st_index.query_blocks(gene.site, blocks)) if blocks else False
        dom_tids = sorted(tid for tid in tids if tid in domain_hits)
        sp_tids = sorted(tid for tid in tids if signalp_calls.get(tid) == "SP")
        n_assayed = len(set(tids) & assayed_proteins) if assayed_proteins is not None else len(tids)

        disp = classify_tiberius_gene(
            egapx_overlap=bool(egapx_hits),
            cds_bp=cds_bp,
            named_te_bp=named_te_bp,
            raw_stringtie_overlap=raw_st,
            domain_pass=bool(dom_tids),
            signalp_pass=bool(sp_tids),
            te_fraction_cutoff=te_fraction_cutoff,
        )
        counts[disp] += 1
        if disp in KEPT_DISPOSITIONS:
            kept_genes.add(gid)

        te_frac = (named_te_bp / cds_bp) if cds_bp else 0.0
        rows.append(
            [
                gid,
                gene.contig,
                gene.strand,
                gene.start,
                gene.end,
                ";".join(tids) or "none",
                cds_bp,
                named_te_bp,
                f"{te_frac:.4f}",
                int(bool(egapx_hits)),
                ";".join(sorted(egapx_hits)) or "none",
                int(raw_st),
                ";".join(dom_tids) or "none",
                ";".join(sp_tids) or "none",
                len(tids),
                n_assayed,
                disp,
            ]
        )

    subset_gff3_by_genes(tiberius_gff, out_gff, kept_genes)
    _, verified_coding = coding_models(out_gff)
    if set(verified_coding.keys()) != kept_genes:
        raise RuntimeError(
            f"Filtered Tiberius GFF3 mismatch: expected {len(kept_genes)} genes, got {len(verified_coding)}"
        )

    write_tsv(
        out_ledger,
        [
            "gene",
            "contig",
            "strand",
            "start",
            "end",
            "CDS_transcripts",
            "CDS_union_bp",
            "named_TE_bp",
            "named_TE_fraction",
            "EGAPx_CDS_overlap",
            "EGAPx_CDS_ids",
            "raw_StringTie_overlap",
            "domain_hit_transcripts",
            "SignalP_positive_transcripts",
            "CDS_transcripts_total",
            "CDS_transcripts_assayed",
            "disposition",
        ],
        rows,
    )

    summary_rows = [("raw_tiberius_genes", len(tib_genes)), ("retained_tiberius_genes", len(kept_genes))]
    for disp, n in sorted(counts.items()):
        summary_rows.append((disp, n))
    write_tsv(out_summary, ["metric", "count"], summary_rows)

    return {"raw": len(tib_genes), "retained": len(kept_genes)}


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tiberius", type=Path, required=True, help="Raw Tiberius GFF3")
    ap.add_argument("--egapx", type=Path, required=True, help="Anchor EGAPx GFF3")
    ap.add_argument("--repeats", type=Path, required=True, help="Earl Grey / RepeatMasker GFF")
    ap.add_argument(
        "--raw-stringtie",
        type=Path,
        action="append",
        required=True,
        help="Raw merged StringTie GTF (repeatable)",
    )
    ap.add_argument("--domain-domtbl", type=Path, default=None, help="Optional HMMER --domtblout on Tiberius proteins")
    ap.add_argument("--signalp", type=Path, default=None, help="Optional SignalP 6 prediction_results.txt")
    ap.add_argument("--proteins", type=Path, default=None, help="Optional Tiberius protein FASTA for assay check")
    ap.add_argument("--te-cutoff", type=float, default=0.5, help="Named-TE CDS fraction cutoff (default: 0.5)")
    ap.add_argument("--domain-evalue", type=float, default=1e-5, help="HMMER full & domain E-value cutoff (default: 1e-5)")
    ap.add_argument("--out-gff", type=Path, required=True, help="Output filtered Tiberius GFF3")
    ap.add_argument("--out-ledger", type=Path, required=True, help="Output filter ledger TSV(.gz)")
    ap.add_argument("--out-summary", type=Path, required=True, help="Output summary TSV")
    args = ap.parse_args(argv)
    filter_tiberius(
        tiberius_gff=args.tiberius,
        egapx_gff=args.egapx,
        repeats_gff=args.repeats,
        raw_stringtie_gtfs=args.raw_stringtie,
        out_gff=args.out_gff,
        out_ledger=args.out_ledger,
        out_summary=args.out_summary,
        domain_domtbl=args.domain_domtbl,
        signalp_txt=args.signalp,
        proteins_faa=args.proteins,
        te_fraction_cutoff=args.te_cutoff,
        domain_evalue=args.domain_evalue,
    )


if __name__ == "__main__":
    main()
