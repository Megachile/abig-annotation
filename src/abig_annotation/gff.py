"""Shared GFF3/GTF parsing, interval indexing, FASTA, repeat, and scan helpers."""

from __future__ import annotations

import bisect
import csv
import gzip
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

NAMED_TE_CLASSES: Set[str] = {
    "DNA",
    "LINE",
    "LTR",
    "SINE",
    "RC",
    "Retroposon",
    "PLE",
    "DIRS",
    "Penelope",
    "Crypton",
    "Maverick",
    "Helitron",
}

GENE_LEVEL_TYPES: Set[str] = {
    "gene",
    "pseudogene",
    "ncRNA_gene",
}

TRANSCRIPT_LEVEL_TYPES: Set[str] = {
    "mRNA",
    "transcript",
    "lncRNA",
    "lnc_RNA",
    "ncRNA",
    "rRNA",
    "tRNA",
    "snRNA",
    "snoRNA",
    "pseudogenic_transcript",
    "V_gene_segment",
    "C_gene_segment",
    "misc_RNA",
}


def open_text(path: Path | str, mode: str = "rt"):
    """Open plain text or gzip-compressed files transparently."""
    p = Path(path)
    if p.suffix == ".gz":
        return gzip.open(p, mode, encoding="utf-8")
    return p.open(mode, encoding="utf-8")


def parse_gff3_attrs(attr_str: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for part in attr_str.strip().split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
    return out


def format_gff3_attrs(items: Sequence[Tuple[str, str]]) -> str:
    return ";".join(f"{k}={v}" for k, v in items)


@dataclass
class GFFRecord:
    contig: str
    source: str
    kind: str
    start: int
    end: int
    strand: str
    attrs: Dict[str, str]
    exons: List[Tuple[int, int]] = field(default_factory=list)
    cds: List[Tuple[int, int, int]] = field(default_factory=list)

    @property
    def site(self) -> Tuple[str, str]:
        return (self.contig, self.strand)


def read_gff3(path: Path | str) -> Tuple[Dict[str, GFFRecord], Dict[str, GFFRecord]]:
    """Parse a GFF3 file into (genes, transcripts) keyed by feature ID.

    Attaches exon and phased CDS intervals to each parent transcript record.
    Handles multi-parent comma-separated Parent attributes.
    """
    genes: Dict[str, GFFRecord] = {}
    txs: Dict[str, GFFRecord] = {}
    pending_exons: List[Tuple[str, Tuple[int, int]]] = []
    pending_cds: List[Tuple[str, Tuple[int, int, int]]] = []

    with open_text(path, "rt") as handle:
        for raw in handle:
            if not raw or raw.startswith("#"):
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            contig, source, kind, s_str, e_str, _score, strand, phase_str, attr_str = parts
            start, end = int(s_str), int(e_str)
            attrs = parse_gff3_attrs(attr_str)
            fid = attrs.get("ID")

            if kind in GENE_LEVEL_TYPES and fid:
                genes[fid] = GFFRecord(contig, source, kind, start, end, strand, attrs)
            elif kind == "exon":
                parent_val = attrs.get("Parent", "")
                for pid in parent_val.split(","):
                    if pid:
                        pending_exons.append((pid, (start, end)))
            elif kind == "CDS":
                phase = 0 if phase_str == "." else int(phase_str)
                parent_val = attrs.get("Parent", "")
                for pid in parent_val.split(","):
                    if pid:
                        pending_cds.append((pid, (start, end, phase)))
            elif fid and (kind in TRANSCRIPT_LEVEL_TYPES or "Parent" in attrs):
                # Capture mRNAs, lncRNAs, pseudogene transcripts, etc., but not UTR/intron/stop_codon
                if kind not in {
                    "five_prime_UTR",
                    "three_prime_UTR",
                    "intron",
                    "start_codon",
                    "stop_codon",
                    "region",
                    "biological_region",
                }:
                    txs[fid] = GFFRecord(contig, source, kind, start, end, strand, attrs)

    for pid, iv in pending_exons:
        if pid in txs:
            txs[pid].exons.append(iv)
    for pid, iv in pending_cds:
        if pid in txs:
            txs[pid].cds.append(iv)

    for tx in txs.values():
        tx.exons.sort()
        tx.cds.sort()

    return genes, txs


def coding_models(path: Path | str) -> Tuple[Dict[str, GFFRecord], Dict[str, List[Tuple[str, GFFRecord]]]]:
    """Return (all_genes, coding_gene_to_txs) for genes with >=1 CDS-bearing transcript."""
    genes, txs = read_gff3(path)
    coding: Dict[str, List[Tuple[str, GFFRecord]]] = defaultdict(list)
    for tid, tx in txs.items():
        if tx.cds:
            parent = tx.attrs.get("Parent", "").split(",")[0]
            if parent not in genes:
                raise ValueError(f"{path}: CDS transcript {tid} references missing parent gene {parent!r}")
            if genes[parent].site != tx.site:
                raise ValueError(f"{path}: transcript {tid} site {tx.site} != parent {parent} site {genes[parent].site}")
            coding[parent].append((tid, tx))
    for parent in coding:
        coding[parent].sort(key=lambda item: item[0])
    return genes, coding


def cds_blocks(tx: GFFRecord) -> List[Tuple[int, int]]:
    return [(a, b) for a, b, _ in tx.cds]


def phased_cds_text(cds: Sequence[Tuple[int, int, int]]) -> str:
    return ";".join(f"{a}-{b}:{p}" for a, b, p in cds) if cds else "none"


def union_intervals(blocks: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    ordered = sorted(blocks)
    if not ordered:
        return []
    merged: List[Tuple[int, int]] = [ordered[0]]
    for start, end in ordered[1:]:
        prev_s, prev_e = merged[-1]
        if start <= prev_e + 1:
            merged[-1] = (prev_s, max(prev_e, end))
        else:
            merged.append((start, end))
    return merged


def interval_bp(blocks: Iterable[Tuple[int, int]]) -> int:
    return sum(b - a + 1 for a, b in union_intervals(blocks))


def intron_gaps(blocks: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Return sorted internal gap intervals (end_i + 1, start_{i+1} - 1) between merged exons/CDS."""
    merged = union_intervals(blocks)
    return [(merged[i][1] + 1, merged[i + 1][0] - 1) for i in range(len(merged) - 1) if merged[i + 1][0] > merged[i][1] + 1]


def max_intron_bp(blocks: Sequence[Tuple[int, int]]) -> int:
    gaps = intron_gaps(blocks)
    return max((b - a + 1 for a, b in gaps), default=0)


class IntervalIndex:
    """Fast site-keyed interval overlap index using sorted start arrays + running max ends."""

    def __init__(self, entries: Iterable[Tuple[Tuple[str, str], int, int, str]]):
        grouped: Dict[Tuple[str, str], List[Tuple[int, int, str]]] = defaultdict(list)
        for site, start, end, label in entries:
            grouped[site].append((start, end, label))
        self._by_site: Dict[Tuple[str, str], Tuple[List[int], List[int], List[Tuple[int, int, str]]]] = {}
        for site, items in grouped.items():
            items.sort(key=lambda x: (x[0], x[1], x[2]))
            starts = [x[0] for x in items]
            prefix_max: List[int] = []
            cur_max = 0
            for _, end, _ in items:
                if end > cur_max:
                    cur_max = end
                prefix_max.append(cur_max)
            self._by_site[site] = (starts, prefix_max, items)

    def query_interval(self, site: Tuple[str, str], start: int, end: int) -> Set[str]:
        bucket = self._by_site.get(site)
        if bucket is None:
            return set()
        starts, prefix_max, items = bucket
        idx = bisect.bisect_right(starts, end) - 1
        hits: Set[str] = set()
        while idx >= 0 and prefix_max[idx] >= start:
            s, e, label = items[idx]
            if e >= start and s <= end:
                hits.add(label)
            idx -= 1
        return hits

    def query_blocks(self, site: Tuple[str, str], blocks: Iterable[Tuple[int, int]]) -> Set[str]:
        hits: Set[str] = set()
        for start, end in blocks:
            hits.update(self.query_interval(site, start, end))
        return hits


def read_gtf_exons(path: Path | str) -> Dict[Tuple[str, str, str], List[Tuple[int, int]]]:
    """Read exon blocks keyed by (contig, strand, transcript_id) from a GTF file."""
    tx_re = re.compile(r'transcript_id "([^"]+)"')
    models: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = defaultdict(list)
    with open_text(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9 or parts[2] != "exon":
                continue
            match = tx_re.search(parts[8])
            if not match:
                raise ValueError(f"{path}: exon missing transcript_id: {line[:120]}")
            models[(parts[0], parts[6], match.group(1))].append((int(parts[3]), int(parts[4])))
    return {k: union_intervals(v) for k, v in models.items()}


def read_repeats_gff(
    path: Path | str,
    named_te_classes: Set[str] = NAMED_TE_CLASSES,
) -> Tuple[Dict[Tuple[str, str], Tuple[List[int], List[Tuple[int, int]]]], Counter]:
    """Parse Earl Grey / RepeatMasker GFF into merged contig repeat intervals."""
    raw: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
    census: Counter = Counter()
    with open_text(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            chrom, _source, kind, s_str, e_str = parts[:5]
            start, end = int(s_str), int(e_str)
            # Support Earl Grey (class in column 3, e.g. LTR/Gypsy) and generic GFF Classification/class attrs
            cls = kind
            if kind in {"dispersed_repeat", "repeat_region", "similarity"} and len(parts) >= 9:
                attrs = parse_gff3_attrs(parts[8])
                cls = attrs.get("Classification") or attrs.get("class") or attrs.get("Name") or kind
            census[cls] += 1
            raw[(chrom, "all")].append((start, end))
            top = cls.split("/", 1)[0].rstrip("?")
            if top in named_te_classes:
                raw[(chrom, "named_TE")].append((start, end))
            if cls.lower().startswith(("unknown", "unclassified")):
                raw[(chrom, "unknown")].append((start, end))

    track: Dict[Tuple[str, str], Tuple[List[int], List[Tuple[int, int]]]] = {}
    for key, values in raw.items():
        merged = union_intervals(values)
        track[key] = ([end for _, end in merged], merged)
    return track, census


def repeat_overlap_bp(
    track: Dict[Tuple[str, str], Tuple[List[int], List[Tuple[int, int]]]],
    contig: str,
    category: str,
    blocks: Iterable[Tuple[int, int]],
) -> int:
    ends, spans = track.get((contig, category), ([], []))
    if not spans:
        return 0
    total = 0
    for start, end in union_intervals(blocks):
        i = bisect.bisect_left(ends, start)
        while i < len(spans) and spans[i][0] <= end:
            total += max(0, min(end, spans[i][1]) - max(start, spans[i][0]) + 1)
            i += 1
    return total


def read_hmmer_domtbl(
    path: Path | str,
    evalue: float = 1e-5,
    dom_evalue: float = 1e-5,
    min_hmm_len: int = 0,
) -> Dict[str, List[Tuple[float, float, float, int, int, int, int]]]:
    """Read HMMER --domtblout hits passing thresholds, keyed by target sequence ID."""
    hits: Dict[str, List[Tuple[float, float, float, int, int, int, int]]] = defaultdict(list)
    with open_text(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 22:
                continue
            target = fields[0]
            full_e = float(fields[6])
            i_e = float(fields[12])
            dom_bits = float(fields[13])
            hmm_from, hmm_to = int(fields[15]), int(fields[16])
            ali_from, ali_to = int(fields[17]), int(fields[18])
            if full_e <= evalue and i_e <= dom_evalue and (hmm_to - hmm_from + 1) >= min_hmm_len:
                hits[target].append((full_e, i_e, dom_bits, hmm_from, hmm_to, ali_from, ali_to))
    return hits


def read_signalp6(path: Path | str) -> Dict[str, str]:
    """Read SignalP 6 prediction_results.txt into {seq_id: prediction}."""
    results: Dict[str, str] = {}
    with open_text(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            seq_id, call = parts[0].split()[0], parts[1]
            if seq_id in results:
                raise ValueError(f"{path}: duplicate SignalP entry for {seq_id}")
            results[seq_id] = call
    return results


def read_fasta(path: Path | str) -> Iterator[Tuple[str, str]]:
    """Stream (record_id, sequence) pairs from a FASTA file."""
    header: Optional[str] = None
    chunks: List[str] = []
    with open_text(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].split()[0]
                chunks = []
            elif header is not None:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def subset_gff3_by_genes(
    source_path: Path | str,
    dest_path: Path | str,
    keep_genes: Set[str],
) -> Tuple[int, int]:
    """Write a valid GFF3 containing only genes in keep_genes and all their descendants."""
    kept_txs: Set[str] = set()
    kept_genes_seen: Set[str] = set()

    # Pass 1: discover kept transcript IDs directly parented by kept genes
    with open_text(source_path, "rt") as handle:
        for raw in handle:
            if not raw or raw.startswith("#"):
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            attrs = parse_gff3_attrs(parts[8])
            fid = attrs.get("ID")
            parents = [p for p in attrs.get("Parent", "").split(",") if p]
            if parts[2] in GENE_LEVEL_TYPES and fid in keep_genes:
                kept_genes_seen.add(fid)
            elif fid and any(p in keep_genes for p in parents):
                kept_txs.add(fid)

    # Pass 2: emit matching lines preserving exact original coordinates, phase, and attributes
    dest = Path(dest_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    emitted_genes = 0
    emitted_txs = 0
    with open_text(source_path, "rt") as src, open_text(dest, "wt") as out:
        out.write("##gff-version 3\n")
        for raw in src:
            if not raw or raw.startswith("#"):
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            attrs = parse_gff3_attrs(parts[8])
            fid = attrs.get("ID")
            parents = [p for p in attrs.get("Parent", "").split(",") if p]
            kind = parts[2]
            if kind in GENE_LEVEL_TYPES:
                if fid in keep_genes:
                    out.write(raw)
                    emitted_genes += 1
            elif fid in kept_txs:
                out.write(raw)
                emitted_txs += 1
            elif any(p in kept_txs or p in keep_genes for p in parents):
                out.write(raw)

    if kept_genes_seen != keep_genes:
        missing = sorted(keep_genes - kept_genes_seen)[:5]
        raise ValueError(f"{source_path}: requested genes not found: {missing}")
    return emitted_genes, emitted_txs


def write_tsv(path: Path | str, header: Sequence[str], rows: Iterable[Sequence[object]]) -> None:
    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open_text(dest, "wt") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)


def read_tsv(path: Path | str) -> List[Dict[str, str]]:
    with open_text(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))
