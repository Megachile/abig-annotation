"""Filter StringTie transcripts symmetrically across biological replicate cohorts.

Default rule matches the Aciurina bigeloviae design symmetrically across carcass (BC)
and salivary gland (BS) cohorts: retain a transcript if it reaches TPM >= 5.0 in at
least 3 replicates within at least one replicate cohort (equivalently, cohort median
TPM >= 5.0 for 5-replicate cohorts).
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

from .gff import read_tsv, write_tsv


def load_groups(path: Path) -> Tuple[List[str], Dict[str, List[str]]]:
    rows = read_tsv(path)
    if not rows or "sample" not in rows[0] or "group" not in rows[0]:
        raise ValueError(f"{path}: expected TSV with 'sample' and 'group' columns")
    groups: Dict[str, List[str]] = defaultdict(list)
    seen = set()
    for row in rows:
        sample = row["sample"].strip()
        group = row["group"].strip()
        if not sample or not group:
            continue
        if sample in seen:
            raise ValueError(f"{path}: duplicate sample {sample!r}")
        seen.add(sample)
        groups[group].append(sample)
    ordered_groups = sorted(groups)
    return ordered_groups, {g: sorted(groups[g]) for g in ordered_groups}


def load_quant_tpm(quant_dir: Path, sample: str) -> Dict[str, float]:
    sf = quant_dir / sample / "quant.sf"
    if not sf.is_file():
        raise FileNotFoundError(f"Missing Salmon quant.sf for sample {sample}: {sf}")
    out: Dict[str, float] = {}
    with sf.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out[row["Name"]] = float(row["TPM"])
    return out


def filter_stringtie_salmon(
    quant_dir: Path,
    groups_tsv: Path,
    out_ids: Path,
    out_ledger: Path,
    out_summary: Path,
    min_tpm: float = 5.0,
    min_group_reps: int | None = None,
) -> Dict[str, int]:
    group_names, groups = load_groups(groups_tsv)
    sample_tpms: Dict[str, Dict[str, float]] = {}
    transcript_ids: List[str] | None = None

    for group in group_names:
        for sample in groups[group]:
            tpms = load_quant_tpm(quant_dir, sample)
            if transcript_ids is None:
                transcript_ids = sorted(tpms.keys())
            elif set(tpms.keys()) != set(transcript_ids):
                raise ValueError(f"Transcript roster mismatch in {sample}")
            sample_tpms[sample] = tpms

    assert transcript_ids is not None

    # If min_group_reps is not explicitly given, use strict majority ceil(n/2) per group
    # (for n=5 replicates, ceil(5/2) = 3, which is identical to median >= min_tpm).
    thresholds = {
        g: (min_group_reps if min_group_reps is not None else math.ceil(len(groups[g]) / 2))
        for g in group_names
    }

    kept: List[str] = []
    ledger_rows = []
    group_pass_counts = {g: 0 for g in group_names}
    tissue_pass_counts: Dict[str, int] = defaultdict(int)

    for tid in transcript_ids:
        passing_groups: List[str] = []
        medians: List[str] = []
        rep_counts: List[int] = []
        max_tpm = 0.0
        for g in group_names:
            vals = [sample_tpms[s][tid] for s in groups[g]]
            med = statistics.median(vals)
            n_pass = sum(v >= min_tpm for v in vals)
            max_tpm = max(max_tpm, max(vals))
            medians.append(f"{med:.4f}")
            rep_counts.append(n_pass)
            if n_pass >= thresholds[g]:
                passing_groups.append(g)
                group_pass_counts[g] += 1
        passed = bool(passing_groups)
        if passed:
            kept.append(tid)
            prefixes = sorted({g[:2] for g in passing_groups})
            tissue_pass_counts["+".join(prefixes)] += 1
        ledger_rows.append(
            [
                tid,
                int(passed),
                ";".join(passing_groups) or "none",
                f"{max_tpm:.4f}",
                *medians,
                *rep_counts,
            ]
        )

    out_ids.parent.mkdir(parents=True, exist_ok=True)
    with out_ids.open("wt", encoding="utf-8") as handle:
        for tid in kept:
            handle.write(f"{tid}\n")

    header = (
        ["transcript_id", "passed", "passing_groups", "max_TPM"]
        + [f"median_TPM_{g}" for g in group_names]
        + [f"reps_ge_{min_tpm:g}_{g}" for g in group_names]
    )
    write_tsv(out_ledger, header, ledger_rows)

    summary_rows = [
        ("total_transcripts", len(transcript_ids)),
        ("passed_transcripts", len(kept)),
        ("dropped_transcripts", len(transcript_ids) - len(kept)),
        ("min_tpm", min_tpm),
        ("min_group_reps", min_group_reps if min_group_reps is not None else "majority_ceil_half"),
    ]
    for g in group_names:
        summary_rows.append((f"passed_in_{g}", group_pass_counts[g]))
    for combo, n in sorted(tissue_pass_counts.items()):
        summary_rows.append((f"passed_prefix_{combo}", n))
    write_tsv(out_summary, ["metric", "value"], summary_rows)

    return {"total": len(transcript_ids), "passed": len(kept)}


def main(argv: List[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quant-dir", type=Path, required=True, help="Directory containing <sample>/quant.sf folders")
    ap.add_argument("--groups", type=Path, required=True, help="TSV with 'sample' and 'group' columns")
    ap.add_argument("--out-ids", type=Path, required=True, help="Output file of passing StringTie transcript IDs")
    ap.add_argument("--out-ledger", type=Path, required=True, help="Output TSV(.gz) expression ledger")
    ap.add_argument("--out-summary", type=Path, required=True, help="Output summary TSV")
    ap.add_argument("--min-tpm", type=float, default=5.0, help="Minimum TPM per replicate (default: 5.0)")
    ap.add_argument(
        "--min-group-reps",
        type=int,
        default=None,
        help="Minimum replicates >= min-tpm within a group (default: ceil(group_size/2), i.e. 3 of 5)",
    )
    args = ap.parse_args(argv)
    filter_stringtie_salmon(
        quant_dir=args.quant_dir,
        groups_tsv=args.groups,
        out_ids=args.out_ids,
        out_ledger=args.out_ledger,
        out_summary=args.out_summary,
        min_tpm=args.min_tpm,
        min_group_reps=args.min_group_reps,
    )


if __name__ == "__main__":
    main()
