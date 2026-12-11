"""Demote chimeric StringTie tandem-bridging isoforms before Stage 3 AGAT complement.

StringTie frequently stitches neighboring tandem paralogs (such as S1A trypsin arrays)
into a single transcript via long (5-450 kb) chimeric introns. Because Stage 3
(StringTie) runs before Stage 4 (Tiberius), these chimeric models block compact
Tiberius gene calls across the bridged array.

An input split-StringTie mRNA is demoted if it triggers either rule:
  (a) multi_locus_5kb: has a CDS intron >= 5,000 bp AND its CDS exons overlap >= 2
      distinct compact (max CDS intron < 5,000 bp) coding genes in Stage 2
      (EGAPx + adjudicated Helixer) union filtered Tiberius.
  (b) one_sided_tiberius_10kb: has a CDS intron >= 10,000 bp AND its CDS exons
      overlap >= 1 compact filtered Tiberius gene whose entire CDS genomic span
      is < 5,000 bp and falls strictly on one side of that >= 10,000 bp intron.

Non-bridging sibling isoforms and genuine large-intron StringTie transcripts
overlapping zero compact coding models are preserved untouched.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Set, Tuple

from .gff import (
    IntervalIndex,
    cds_blocks,
    coding_models,
    intron_gaps,
    max_intron_bp,
    open_text,
    parse_gff3_attrs,
    phased_cds_text,
    read_gff3,
    union_intervals,
    write_tsv,
)


def compact_genes(coding_map, max_compact_intron: int) -> List[Tuple[str, Tuple[str, str], List[Tuple[int, int]]]]:
    out = []
    for gid, txs in coding_map.items():
        all_blocks = [cds_blocks(tx) for _, tx in txs]
        if all(max_intron_bp(b) < max_compact_intron for b in all_blocks):
            merged = union_intervals(iv for b in all_blocks for iv in b)
            if merged:
                out.append((gid, txs[0][1].site, merged))
    return out


def write_filtered_split_gff(source: Path, dest: Path, dropped_mrnas: Set[str]) -> Tuple[int, int]:
    """Emit GFF3 dropping removed mRNAs and updating remaining parent gene bounds."""
    gene_rows: Dict[str, List[str]] = {}
    gene_order: List[str] = []
    tx_rows: Dict[str, List[str]] = {}
    tx_parent: Dict[str, str] = {}
    tx_children: Dict[str, List[List[str]]] = defaultdict(list)

    with open_text(source, "rt") as handle:
        for raw in handle:
            if not raw or raw.startswith("#"):
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            attrs = parse_gff3_attrs(parts[8])
            kind = parts[2]
            if kind == "gene":
                gid = attrs["ID"]
                gene_rows[gid] = parts
                gene_order.append(gid)
            elif kind == "mRNA":
                tid = attrs["ID"]
                tx_rows[tid] = parts
                tx_parent[tid] = attrs["Parent"]
            else:
                pid = attrs.get("Parent", "")
                if pid:
                    tx_children[pid].append(parts)

    siblings: Dict[str, List[str]] = defaultdict(list)
    for tid, gid in tx_parent.items():
        if tid not in dropped_mrnas:
            siblings[gid].append(tid)

    dest.parent.mkdir(parents=True, exist_ok=True)
    kept_genes = 0
    kept_mrnas = 0
    with open_text(dest, "wt") as out:
        out.write("##gff-version 3\n")
        for gid in gene_order:
            kept = siblings.get(gid, [])
            if not kept:
                continue
            grow = list(gene_rows[gid])
            grow[3] = str(min(int(tx_rows[tid][3]) for tid in kept))
            grow[4] = str(max(int(tx_rows[tid][4]) for tid in kept))
            out.write("\t".join(grow) + "\n")
            kept_genes += 1
            for tid in kept:
                out.write("\t".join(tx_rows[tid]) + "\n")
                kept_mrnas += 1
                for child in tx_children[tid]:
                    out.write("\t".join(child) + "\n")

    return kept_genes, kept_mrnas


def filter_bridges(
    split_stringtie_gff: Path,
    stage2_gff: Path,
    tiberius_filtered_gff: Path,
    out_gff: Path,
    out_ledger: Path,
    out_summary: Path,
    multi_locus_intron_bp: int = 5000,
    one_sided_intron_bp: int = 10000,
    compact_max_intron_bp: int = 5000,
    compact_max_span_bp: int = 5000,
) -> Dict[str, int]:
    _, stage2_coding = coding_models(stage2_gff)
    _, tib_coding = coding_models(tiberius_filtered_gff)

    # Exclude filtered Tiberius genes already overlapped by Stage 2 CDS so a single
    # Helixer+Tiberius locus is never double-counted as two compact genes.
    stage2_all_cds_index = IntervalIndex(
        (tx.site, a, b, gid)
        for gid, txs in stage2_coding.items()
        for _, tx in txs
        for a, b in cds_blocks(tx)
    )
    tib_outside_stage2 = {
        gid: txs
        for gid, txs in tib_coding.items()
        if not stage2_all_cds_index.query_blocks(
            txs[0][1].site, union_intervals(b for _, tx in txs for b in cds_blocks(tx))
        )
    }

    compact_s2 = compact_genes(stage2_coding, compact_max_intron_bp)
    compact_tib = compact_genes(tib_outside_stage2, compact_max_intron_bp)

    # Namespace keys cleanly in case Stage 2 and Tiberius ever share a gene ID
    all_compact: List[Tuple[str, Tuple[str, str], List[Tuple[int, int]], bool]] = [
        (f"S2:{gid}", site, blocks, False) for gid, site, blocks in compact_s2
    ] + [
        (f"TIB:{gid}", site, blocks, True) for gid, site, blocks in compact_tib
    ]
    compact_index = IntervalIndex(
        (site, a, b, key)
        for key, site, blocks, _ in all_compact
        for a, b in blocks
    )
    tib_spans: Dict[str, Tuple[int, int]] = {
        key: (blocks[0][0], blocks[-1][1])
        for key, _, blocks, is_tib in all_compact
        if is_tib
    }
    compact_by_key = {key: blocks for key, _, blocks, _ in all_compact}

    _, st_txs = read_gff3(split_stringtie_gff)
    dropped: Set[str] = set()
    rows = []
    rule_counts: Counter = Counter()
    long_no_overlap = 0

    for tid in sorted(st_txs):
        tx = st_txs[tid]
        if tx.kind != "mRNA" or not tx.cds:
            continue
        blocks = union_intervals(cds_blocks(tx))
        gaps = intron_gaps(blocks)
        max_gap = max((b - a + 1 for a, b in gaps), default=0)
        big_gaps = [(a, b) for a, b in gaps if (b - a + 1) >= multi_locus_intron_bp]
        one_sided_gaps = [(a, b) for a, b in gaps if (b - a + 1) >= one_sided_intron_bp]
        any_long_gaps = big_gaps or one_sided_gaps

        hits = compact_index.query_blocks(tx.site, blocks) if any_long_gaps else set()
        if big_gaps and not hits:
            long_no_overlap += 1

        one_sided = [
            (key, a, b)
            for a, b in one_sided_gaps
            for key in sorted(hits & tib_spans.keys())
            for left, right in [tib_spans[key]]
            if (right - left + 1) < compact_max_span_bp and (right < a or left > b)
        ]

        rules: List[str] = []
        if big_gaps and len(hits) >= 2:
            rules.append("multi_locus_5kb")
        if one_sided:
            rules.append("one_sided_tiberius_10kb")

        if rules:
            dropped.add(tid)
            rule_counts[";".join(rules)] += 1

        rows.append(
            [
                tid,
                tx.attrs.get("Parent", "none"),
                tx.contig,
                tx.strand,
                phased_cds_text(tx.cds),
                max_gap,
                ";".join(f"{a}-{b}" for a, b in big_gaps) or "none",
                len(hits),
                ";".join(
                    f"{k}=" + ",".join(f"{a}-{b}" for a, b in compact_by_key[k])
                    for k in sorted(hits)
                )
                or "none",
                ";".join(f"{k}:{a}-{b}" for k, a, b in one_sided) or "none",
                ";".join(rules) or "none",
                "drop" if rules else "keep",
            ]
        )

    kept_genes, kept_mrnas = write_filtered_split_gff(split_stringtie_gff, out_gff, dropped)
    assert kept_mrnas == len(rows) - len(dropped)

    write_tsv(
        out_ledger,
        [
            "transcript",
            "split_gene",
            "contig",
            "strand",
            "phased_CDS",
            "max_CDS_intron_bp",
            "CDS_introns_ge_cutoff",
            "compact_gene_count",
            "compact_gene_CDS",
            "one_sided_Tiberius_gene_and_intron",
            "rules",
            "disposition",
        ],
        rows,
    )

    summary_rows = [
        ("input_mrnas", len(rows)),
        ("demoted_mrnas", len(dropped)),
        ("retained_mrnas", kept_mrnas),
        ("retained_split_genes", kept_genes),
        ("long_intron_without_compact_overlap", long_no_overlap),
    ]
    for combo, n in sorted(rule_counts.items()):
        summary_rows.append((f"demoted_by_{combo}", n))
    write_tsv(out_summary, ["metric", "count"], summary_rows)

    return {"input": len(rows), "demoted": len(dropped), "retained": kept_mrnas, "genes": kept_genes}


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--split-stringtie", type=Path, required=True, help="Split StringTie GFF3")
    ap.add_argument("--stage2", type=Path, required=True, help="Stage 2 GFF3 (EGAPx + adjudicated Helixer)")
    ap.add_argument("--tiberius-filtered", type=Path, required=True, help="Filtered Tiberius GFF3")
    ap.add_argument("--multi-locus-intron-bp", type=int, default=5000, help="Multi-locus bridge cutoff (default: 5000)")
    ap.add_argument("--one-sided-intron-bp", type=int, default=10000, help="One-sided Tiberius bridge cutoff (default: 10000)")
    ap.add_argument("--compact-max-intron-bp", type=int, default=5000, help="Max CDS intron for compact gene (default: 5000)")
    ap.add_argument("--compact-max-span-bp", type=int, default=5000, help="Max CDS span for one-sided Tiberius gene (default: 5000)")
    ap.add_argument("--out-gff", type=Path, required=True, help="Output bridge-filtered StringTie GFF3")
    ap.add_argument("--out-ledger", type=Path, required=True, help="Output mRNA bridge ledger TSV(.gz)")
    ap.add_argument("--out-summary", type=Path, required=True, help="Output summary TSV")
    args = ap.parse_args(argv)
    filter_bridges(
        split_stringtie_gff=args.split_stringtie,
        stage2_gff=args.stage2,
        tiberius_filtered_gff=args.tiberius_filtered,
        out_gff=args.out_gff,
        out_ledger=args.out_ledger,
        out_summary=args.out_summary,
        multi_locus_intron_bp=args.multi_locus_intron_bp,
        one_sided_intron_bp=args.one_sided_intron_bp,
        compact_max_intron_bp=args.compact_max_intron_bp,
        compact_max_span_bp=args.compact_max_span_bp,
    )


if __name__ == "__main__":
    main()
