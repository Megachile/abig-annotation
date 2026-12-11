"""Verify sequential AGAT stage invariants and build the collision-free Salmon FASTA.

1. Stage readback verification:
   - Confirms every gene and transcript from Stage N is preserved bit-for-bit
     (coordinates, strand, feature kind, exons, phased CDS) in Stage N+1.
   - Confirms zero cross-caller same-strand CDS overlaps exist in the final GFF3.
   - Records deterministic per-stage caller counts from the exact offered gene IDs
     (no brittle ID-prefix heuristics).

2. Post-merge zero-CDS anchor collision filter for Salmon:
   - AGAT compares only CDS intervals, so it inserts added coding models directly
     on top of zero-CDS anchor features (EGAPx pseudogenes, lncRNAs, and other
     non-coding transcripts). Keeping both in the Salmon index causes 50/50 read
     splitting or complete read theft from short secreted effectors.
   - All anchor features stay 100% intact in the canonical GFF3.
   - For the Salmon quantification FASTA, any zero-CDS anchor transcript whose
     exons overlap a same-strand added coding gene's **CDS** is excluded and
     logged in a collision ledger pointing to the replacing coding gene(s).
   - Anchor coding mRNAs are never excluded, and minor UTR-only touches that do
     not overlap an added gene's CDS are left untouched.
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .gff import (
    GFFRecord,
    IntervalIndex,
    cds_blocks,
    open_text,
    read_fasta,
    read_gff3,
    write_tsv,
)


def tx_signature(tx: GFFRecord):
    return (tx.site, tx.kind, tx.start, tx.end, tuple(tx.exons), tuple(tx.cds))


def verify_stages(
    egapx_gff: Path,
    stage2_gff: Path,
    stage3_gff: Path,
    final_gff: Path,
    helixer_offered_gff: Path,
    stringtie_offered_gff: Path,
    tiberius_offered_gff: Path,
    out_stage_counts: Path,
    out_caller_map: Path,
) -> Tuple[Dict[str, GFFRecord], Dict[str, GFFRecord], Dict[str, str]]:
    stage_specs = [
        ("1_EGAPx", egapx_gff, None, "EGAPx"),
        ("2_Helixer", stage2_gff, helixer_offered_gff, "Helixer"),
        ("3_StringTie", stage3_gff, stringtie_offered_gff, "StringTie"),
        ("4_Tiberius", final_gff, tiberius_offered_gff, "Tiberius"),
    ]

    prev_genes: Dict[str, GFFRecord] = {}
    prev_txs: Dict[str, GFFRecord] = {}
    gene_caller: Dict[str, str] = {}
    count_rows = []

    for stage_name, path, offered_path, stage_caller in stage_specs:
        genes, txs = read_gff3(path)
        if not (prev_genes.keys() <= genes.keys()):
            missing = sorted(prev_genes.keys() - genes.keys())[:5]
            raise RuntimeError(f"{stage_name}: lost earlier genes: {missing}")
        if not (prev_txs.keys() <= txs.keys()):
            missing = sorted(prev_txs.keys() - txs.keys())[:5]
            raise RuntimeError(f"{stage_name}: lost earlier transcripts: {missing}")

        for gid, old in prev_genes.items():
            cur = genes[gid]
            if (old.site, old.kind, old.start, old.end) != (cur.site, cur.kind, cur.start, cur.end):
                raise RuntimeError(f"{stage_name}: anchor/earlier gene {gid} was modified")
        for tid, old in prev_txs.items():
            if tx_signature(old) != tx_signature(txs[tid]):
                raise RuntimeError(f"{stage_name}: anchor/earlier transcript {tid} was modified")

        new_genes = set(genes.keys()) - set(prev_genes.keys())
        new_txs = set(txs.keys()) - set(prev_txs.keys())
        if offered_path is not None:
            off_genes, off_txs = read_gff3(offered_path)
            if not (new_genes <= off_genes.keys()):
                extra = sorted(new_genes - off_genes.keys())[:5]
                raise RuntimeError(f"{stage_name}: unexpected genes not in offered input: {extra}")
            if not (new_txs <= off_txs.keys()):
                extra = sorted(new_txs - off_txs.keys())[:5]
                raise RuntimeError(f"{stage_name}: unexpected transcripts not in offered input: {extra}")
            for tid in new_txs:
                if tx_signature(txs[tid]) != tx_signature(off_txs[tid]):
                    raise RuntimeError(f"{stage_name}: inserted transcript {tid} differs from offered input")

        for gid in new_genes:
            gene_caller[gid] = stage_caller

        g_counts = Counter(gene_caller[gid] for gid in genes)
        coding_g_counts = Counter()
        coding_parents = {tx.attrs.get("Parent", "").split(",")[0] for tx in txs.values() if tx.cds}
        for gid in coding_parents:
            if gid in gene_caller:
                coding_g_counts[gene_caller[gid]] += 1
        tx_counts = Counter()
        mrna_counts = Counter()
        for tid, tx in txs.items():
            p = tx.attrs.get("Parent", "").split(",")[0]
            cl = gene_caller.get(p, "unparented")
            tx_counts[cl] += 1
            if tx.kind == "mRNA":
                mrna_counts[cl] += 1

        for cl in ("EGAPx", "Helixer", "StringTie", "Tiberius"):
            if g_counts[cl] or tx_counts[cl]:
                count_rows.append([stage_name, cl, g_counts[cl], coding_g_counts[cl], tx_counts[cl], mrna_counts[cl]])

        prev_genes, prev_txs = genes, txs

    # Strict cross-caller CDS non-overlap invariant on final GFF3
    cds_by_caller: Dict[str, IntervalIndex] = {}
    for cl in ("EGAPx", "Helixer", "StringTie", "Tiberius"):
        cds_by_caller[cl] = IntervalIndex(
            (tx.site, a, b, tid)
            for tid, tx in prev_txs.items()
            if tx.cds and gene_caller.get(tx.attrs.get("Parent", "").split(",")[0]) == cl
            for a, b in cds_blocks(tx)
        )
    cross_overlaps = []
    for tid, tx in prev_txs.items():
        if not tx.cds:
            continue
        cl = gene_caller.get(tx.attrs.get("Parent", "").split(",")[0], "")
        if cl == "EGAPx":
            continue
        for other_cl, idx in cds_by_caller.items():
            if other_cl == cl:
                continue
            hits = idx.query_blocks(tx.site, cds_blocks(tx))
            if hits:
                cross_overlaps.append((cl, tid, other_cl, sorted(hits)[0]))
    if cross_overlaps:
        raise RuntimeError(
            f"Final GFF3 has {len(cross_overlaps)} cross-caller same-strand CDS overlaps; first={cross_overlaps[0]}"
        )

    write_tsv(
        out_stage_counts,
        ["stage", "caller", "total_genes", "coding_genes", "total_transcripts", "mRNAs"],
        count_rows,
    )
    write_tsv(
        out_caller_map,
        ["gene_id", "caller", "gene_kind", "contig", "strand", "start", "end"],
        [
            [gid, gene_caller[gid], prev_genes[gid].kind, prev_genes[gid].contig, prev_genes[gid].strand,
             prev_genes[gid].start, prev_genes[gid].end]
            for gid in sorted(prev_genes)
        ],
    )
    return prev_genes, prev_txs, gene_caller


def filter_quant_fasta(
    genes: Dict[str, GFFRecord],
    txs: Dict[str, GFFRecord],
    gene_caller: Dict[str, str],
    all_transcripts_fasta: Path,
    out_quant_fasta: Path,
    out_collisions: Path,
    out_roster: Path,
    exclude_modes: str = "all_zero_cds",
) -> Dict[str, int]:
    """Filter zero-CDS anchor transcripts colliding with added coding gene CDSs."""
    added_coding = {
        tid: tx
        for tid, tx in txs.items()
        if tx.cds and gene_caller.get(tx.attrs.get("Parent", "").split(",")[0]) in {"Helixer", "StringTie", "Tiberius"}
    }
    added_cds_index = IntervalIndex(
        (tx.site, a, b, tid)
        for tid, tx in added_coding.items()
        for a, b in cds_blocks(tx)
    )

    fasta_ids = {rid for rid, _ in read_fasta(all_transcripts_fasta)}

    excluded_ids: Set[str] = set()
    collision_rows = []
    by_kind: Counter = Counter()

    for tid in sorted(txs):
        tx = txs[tid]
        parent = tx.attrs.get("Parent", "").split(",")[0]
        if parent not in genes or gene_caller.get(parent) != "EGAPx":
            continue
        if tx.cds:
            continue  # Never exclude coding EGAPx mRNAs
        parent_kind = genes[parent].kind
        if exclude_modes == "pseudogene_only" and parent_kind != "pseudogene":
            continue

        tx_blocks = tx.exons if tx.exons else [(tx.start, tx.end)]
        hits = added_cds_index.query_blocks(tx.site, tx_blocks)
        if not hits:
            continue

        excluded_ids.add(tid)
        by_kind[(parent_kind, tx.kind)] += 1
        hit_callers = sorted({gene_caller[added_coding[h].attrs["Parent"].split(",")[0]] for h in hits})
        hit_parents = sorted({added_coding[h].attrs["Parent"].split(",")[0] for h in hits})
        collision_rows.append(
            [
                parent,
                parent_kind,
                tid,
                tx.kind,
                tx.contig,
                tx.strand,
                tx.start,
                tx.end,
                int(tid in fasta_ids),
                ";".join(hit_callers),
                ";".join(hit_parents),
                ";".join(sorted(hits)),
            ]
        )

    out_quant_fasta.parent.mkdir(parents=True, exist_ok=True)
    n_in = 0
    n_out = 0
    n_excluded_in_fasta = 0
    with open_text(all_transcripts_fasta, "rt") as src, open_text(out_quant_fasta, "wt") as dst:
        keep = False
        for line in src:
            if line.startswith(">"):
                n_in += 1
                rid = line[1:].split()[0]
                keep = rid not in excluded_ids
                if keep:
                    n_out += 1
                else:
                    n_excluded_in_fasta += 1
            if keep:
                dst.write(line)

    assert n_in == n_out + n_excluded_in_fasta

    write_tsv(
        out_collisions,
        [
            "anchor_gene",
            "anchor_gene_kind",
            "anchor_transcript",
            "anchor_tx_kind",
            "contig",
            "strand",
            "start",
            "end",
            "present_in_gffread_fasta",
            "replacing_callers",
            "replacing_genes",
            "replacing_transcripts",
        ],
        collision_rows,
    )

    roster_rows = [
        ("exclude_mode", exclude_modes),
        ("gffread_fasta_targets", n_in),
        ("salmon_quant_targets", n_out),
        ("colliding_zero_cds_anchor_transcripts", len(excluded_ids)),
        ("excluded_from_salmon_fasta", n_excluded_in_fasta),
        ("collision_absent_from_gffread", len(excluded_ids) - n_excluded_in_fasta),
    ]
    for (gkind, tkind), n in sorted(by_kind.items()):
        roster_rows.append((f"excluded_{gkind}_{tkind}", n))
    write_tsv(out_roster, ["metric", "value"], roster_rows)

    return {"gffread": n_in, "salmon": n_out, "excluded": n_excluded_in_fasta}


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--egapx", type=Path, required=True)
    ap.add_argument("--stage2", type=Path, required=True)
    ap.add_argument("--stage3", type=Path, required=True)
    ap.add_argument("--final", type=Path, required=True)
    ap.add_argument("--helixer-offered", type=Path, required=True)
    ap.add_argument("--stringtie-offered", type=Path, required=True)
    ap.add_argument("--tiberius-offered", type=Path, required=True)
    ap.add_argument("--all-transcripts-fasta", type=Path, required=True)
    ap.add_argument(
        "--exclude-mode",
        choices=("all_zero_cds", "pseudogene_only"),
        default="all_zero_cds",
        help="Exclude all colliding zero-CDS EGAPx transcripts (default) or pseudogenes only",
    )
    ap.add_argument("--out-quant-fasta", type=Path, required=True)
    ap.add_argument("--out-stage-counts", type=Path, required=True)
    ap.add_argument("--out-caller-map", type=Path, required=True)
    ap.add_argument("--out-collisions", type=Path, required=True)
    ap.add_argument("--out-roster", type=Path, required=True)
    args = ap.parse_args(argv)

    genes, txs, gene_caller = verify_stages(
        egapx_gff=args.egapx,
        stage2_gff=args.stage2,
        stage3_gff=args.stage3,
        final_gff=args.final,
        helixer_offered_gff=args.helixer_offered,
        stringtie_offered_gff=args.stringtie_offered,
        tiberius_offered_gff=args.tiberius_offered,
        out_stage_counts=args.out_stage_counts,
        out_caller_map=args.out_caller_map,
    )
    filter_quant_fasta(
        genes=genes,
        txs=txs,
        gene_caller=gene_caller,
        all_transcripts_fasta=args.all_transcripts_fasta,
        out_quant_fasta=args.out_quant_fasta,
        out_collisions=args.out_collisions,
        out_roster=args.out_roster,
        exclude_modes=args.exclude_mode,
    )


if __name__ == "__main__":
    main()
