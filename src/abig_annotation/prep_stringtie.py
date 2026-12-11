"""Prepare a TransDecoder genome GFF3 (from StringTie) for AGAT complementation.

Fixes two structural mismatches between StringTie/TransDecoder GFF3s and
agat_sp_complement_annotations.pl:
1. AGAT drops an entire Level-1 (gene) feature if ANY single isoform CDS touches
   a reference CDS. StringTie often merges adjacent tandem paralogs under one
   MSTRG gene_id, causing AGAT to wipe out valid paralogs. We discard MSTRG
   gene grouping and re-cluster retained mRNAs strictly by same-strand CDS overlap.
2. Chimeric read-through isoforms splicing across tandem loci via long introns
   (>= bridge_intron_bp) are held out of initial CDS clustering so they cannot
   fuse disjoint loci into one Level-1 gene.
3. Optional --trim-distal-utrs strips UTR-only exons beyond an outer intron
   >= bridge_intron_bp on either side of the CDS.
"""

from __future__ import annotations

import argparse
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .gff import format_gff3_attrs, max_intron_bp, open_text, parse_gff3_attrs, union_intervals, write_tsv

UTR_TYPES = {"five_prime_UTR", "three_prime_UTR"}


def normalize_tx_id(raw_id: str) -> str:
    return re.sub(r"\.p\d+$", "", raw_id.strip())


def load_keep_ids(paths: Sequence[Path]) -> Optional[Set[str]]:
    if not paths:
        return None
    keep: Optional[Set[str]] = None
    for path in paths:
        cur: Set[str] = set()
        with open_text(path, "rt") as handle:
            for line in handle:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                cur.add(normalize_tx_id(s.split()[0]))
        keep = cur if keep is None else (keep & cur)
    return keep


def blocks_overlap(blocks_a: Sequence[Tuple[int, int]], blocks_b: Sequence[Tuple[int, int]]) -> bool:
    i = j = 0
    while i < len(blocks_a) and j < len(blocks_b):
        a0, a1 = blocks_a[i]
        b0, b1 = blocks_b[j]
        if a1 < b0:
            i += 1
        elif b1 < a0:
            j += 1
        else:
            return True
    return False


def trim_distal_utrs(
    mid: str,
    features: List[List[str]],
    cds: Sequence[Tuple[int, int]],
    gap_bp: int,
) -> Tuple[List[List[str]], int, int, int]:
    exons = sorted((int(row[3]), int(row[4])) for row in features if row[2] == "exon")
    if not exons or any(not any(a <= s <= e <= b for a, b in exons) for s, e in cds):
        raise ValueError(f"{mid}: CDS outside exon coverage")
    left = next(i for i, exon in enumerate(exons) if blocks_overlap([exon], cds))
    right = max(i for i, exon in enumerate(exons) if blocks_overlap([exon], cds))
    while left > 0 and exons[left][0] - exons[left - 1][1] - 1 < gap_bp:
        left -= 1
    while right + 1 < len(exons) and exons[right + 1][0] - exons[right][1] - 1 < gap_bp:
        right += 1
    kept = exons[left : right + 1]
    removed = len(exons) - len(kept)
    if not removed:
        return features, kept[0][0], kept[-1][1], 0

    kept_set = set(kept)
    trimmed: List[List[str]] = []
    for row in features:
        start, end = int(row[3]), int(row[4])
        if row[2] in UTR_TYPES:
            for ex_s, ex_e in kept:
                cs, ce = max(start, ex_s), min(end, ex_e)
                if cs <= ce:
                    trimmed.append(row[:3] + [str(cs), str(ce)] + row[5:])
        elif row[2] != "exon" or (start, end) in kept_set:
            trimmed.append(row)
    return trimmed, kept[0][0], kept[-1][1], removed


def prep_stringtie(
    gff_path: Path,
    out_gff: Path,
    out_summary: Path,
    keep_id_paths: Sequence[Path] = (),
    bridge_intron_bp: int = 10000,
    trim_utrs: bool = True,
    gene_prefix: str = "STG",
) -> Dict[str, int]:
    keep_ids = load_keep_ids(keep_id_paths)

    mrnas: Dict[str, List[str]] = {}
    children: Dict[str, List[List[str]]] = defaultdict(list)
    cds_by_mrna: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    orig_parent: Dict[str, str] = {}
    n_input_genes = 0

    with open_text(gff_path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            ftype = parts[2]
            attrs = parse_gff3_attrs(parts[8])
            if ftype == "gene":
                n_input_genes += 1
            elif ftype == "mRNA":
                mid = attrs.get("ID")
                if not mid:
                    continue
                mrnas[mid] = parts
                orig_parent[mid] = attrs.get("Parent", "")
            elif ftype in {"exon", "CDS", "five_prime_UTR", "three_prime_UTR"}:
                pid = attrs.get("Parent")
                if not pid:
                    continue
                children[pid].append(parts)
                if ftype == "CDS":
                    cds_by_mrna[pid].append((int(parts[3]), int(parts[4])))

    retained: List[str] = []
    n_dropped_id = 0
    n_dropped_nocds = 0
    n_utr_trimmed_tx = 0
    n_utr_trimmed_exons = 0

    for mid in sorted(mrnas):
        if keep_ids is not None and normalize_tx_id(mid) not in keep_ids:
            n_dropped_id += 1
            continue
        blocks = sorted(cds_by_mrna.get(mid, []))
        if not blocks:
            n_dropped_nocds += 1
            continue
        cds_by_mrna[mid] = blocks
        if trim_utrs and bridge_intron_bp > 0:
            trimmed_feats, new_s, new_e, removed = trim_distal_utrs(mid, children[mid], blocks, bridge_intron_bp)
            if removed:
                children[mid] = trimmed_feats
                mrnas[mid][3] = str(new_s)
                mrnas[mid][4] = str(new_e)
                n_utr_trimmed_tx += 1
                n_utr_trimmed_exons += removed
        retained.append(mid)

    by_site: Dict[Tuple[str, str], List[str]] = defaultdict(list)
    for mid in retained:
        row = mrnas[mid]
        by_site[(row[0], row[6])].append(mid)

    clusters: List[Tuple[str, str, List[str]]] = []
    n_long_intron_holdout = 0
    n_bridge_singletons = 0
    n_long_intron_attached = 0

    for (contig, strand), mids in sorted(by_site.items()):
        core: List[str] = []
        holdout: List[str] = []
        for mid in mids:
            if bridge_intron_bp > 0 and max_intron_bp(cds_by_mrna[mid]) >= bridge_intron_bp:
                holdout.append(mid)
            else:
                core.append(mid)
        n_long_intron_holdout += len(holdout)

        # Sweep-line CDS-overlap clustering of core (non-bridge) transcripts
        core.sort(key=lambda m: (cds_by_mrna[m][0][0], cds_by_mrna[m][-1][1], m))
        core_loci: List[List[str]] = []
        core_cds: List[List[Tuple[int, int]]] = []
        core_max_end: List[int] = []

        for mid in core:
            m_blocks = cds_by_mrna[mid]
            m_start, m_end = m_blocks[0][0], m_blocks[-1][1]
            matched_idx: List[int] = []
            for idx in range(len(core_loci) - 1, -1, -1):
                if core_max_end[idx] < m_start:
                    continue
                if blocks_overlap(core_cds[idx], m_blocks):
                    matched_idx.append(idx)
            if not matched_idx:
                core_loci.append([mid])
                core_cds.append(list(m_blocks))
                core_max_end.append(m_end)
            else:
                matched_idx.sort()
                primary = matched_idx[0]
                core_loci[primary].append(mid)
                merged_blocks = list(core_cds[primary]) + list(m_blocks)
                merged_end = max(core_max_end[primary], m_end)
                for other in reversed(matched_idx[1:]):
                    core_loci[primary].extend(core_loci.pop(other))
                    merged_blocks.extend(core_cds.pop(other))
                    merged_end = max(merged_end, core_max_end.pop(other))
                core_cds[primary] = union_intervals(merged_blocks)
                core_max_end[primary] = merged_end

        # Place long-intron transcripts: attach if touching 1 core locus, singleton otherwise
        singleton_loci: List[List[str]] = []
        for mid in sorted(holdout):
            m_blocks = cds_by_mrna[mid]
            touched = [idx for idx, locus_blocks in enumerate(core_cds) if blocks_overlap(locus_blocks, m_blocks)]
            if len(touched) == 1:
                core_loci[touched[0]].append(mid)
                n_long_intron_attached += 1
            else:
                singleton_loci.append([mid])
                n_bridge_singletons += 1

        all_loci = core_loci + singleton_loci
        all_loci.sort(key=lambda locus: (min(int(mrnas[m][3]) for m in locus), min(locus)))
        for locus in all_loci:
            clusters.append((contig, strand, sorted(locus)))

    out_gff.parent.mkdir(parents=True, exist_ok=True)
    with open_text(out_gff, "wt") as out:
        out.write("##gff-version 3\n")
        for g_idx, (contig, strand, mids) in enumerate(clusters, start=1):
            gid = f"{gene_prefix}_{g_idx:06d}"
            g_start = min(int(mrnas[m][3]) for m in mids)
            g_end = max(int(mrnas[m][4]) for m in mids)
            orig_genes = sorted({orig_parent[m] for m in mids if orig_parent[m]})
            g_attrs = format_gff3_attrs(
                [
                    ("ID", gid),
                    ("Name", gid),
                    ("orig_parent", ",".join(orig_genes) if orig_genes else "none"),
                ]
            )
            out.write(f"{contig}\tStringTie_TD\tgene\t{g_start}\t{g_end}\t.\t{strand}\t.\t{g_attrs}\n")
            for mid in mids:
                mrow = list(mrnas[mid])
                mattrs = parse_gff3_attrs(mrow[8])
                new_mattrs = [
                    ("ID", mid),
                    ("Parent", gid),
                    ("orig_parent", orig_parent[mid] or "none"),
                ]
                for k, v in mattrs.items():
                    if k not in {"ID", "Parent", "orig_parent"}:
                        new_mattrs.append((k, v))
                mrow[8] = format_gff3_attrs(new_mattrs)
                out.write("\t".join(mrow) + "\n")
                for crow in sorted(children[mid], key=lambda r: (int(r[3]), int(r[4]), r[2])):
                    out.write("\t".join(crow) + "\n")

    summary = [
        ("input_gff", str(gff_path)),
        ("input_genes", n_input_genes),
        ("input_mrnas", len(mrnas)),
        ("dropped_by_keep_ids", n_dropped_id),
        ("dropped_no_cds", n_dropped_nocds),
        ("retained_mrnas_with_cds", len(retained)),
        ("output_split_genes", len(clusters)),
        ("long_intron_holdout_mrnas", n_long_intron_holdout),
        ("long_intron_attached_single_locus", n_long_intron_attached),
        ("long_intron_singleton_loci", n_bridge_singletons),
        ("distal_utr_trimmed_mrnas", n_utr_trimmed_tx),
        ("distal_utr_removed_exons", n_utr_trimmed_exons),
        ("bridge_intron_bp", bridge_intron_bp),
    ]
    write_tsv(out_summary, ["metric", "value"], summary)
    return {"retained_mrnas": len(retained), "output_genes": len(clusters)}


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gff", type=Path, required=True, help="TransDecoder genome GFF3 (.gff3 or .gff3.gz)")
    ap.add_argument("--keep-ids", type=Path, action="append", default=[], help="ID whitelist (repeatable; intersected)")
    ap.add_argument("--out-gff", type=Path, required=True, help="Output split AGAT-ready GFF3")
    ap.add_argument("--out-summary", type=Path, required=True, help="Output summary TSV")
    ap.add_argument("--bridge-intron-bp", type=int, default=10000, help="Long-intron threshold in bp (default: 10000)")
    ap.add_argument("--trim-distal-utrs", action="store_true", help="Trim UTR-only exons beyond >=bridge-intron-bp")
    ap.add_argument("--gene-prefix", default="STG", help="Prefix for re-clustered Level-1 gene IDs (default: STG)")
    args = ap.parse_args(argv)
    prep_stringtie(
        gff_path=args.gff,
        out_gff=args.out_gff,
        out_summary=args.out_summary,
        keep_id_paths=args.keep_ids,
        bridge_intron_bp=args.bridge_intron_bp,
        trim_utrs=args.trim_distal_utrs,
        gene_prefix=args.gene_prefix,
    )


if __name__ == "__main__":
    main()
