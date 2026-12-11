# Methods and Design Rationale

This document explains **why** each step in `abig-annotation` exists, what specific failure modes were observed in primary coordinate and expression audits on *Aciurina bigeloviae* (assembly `v26.11`), and how every pre-merge and post-merge step resolves them without patching or hand-editing annotations.

## 1. Anchor priority and catalog order

The four annotation sources have complementary strengths and failure modes:

1. **Stage 1 — EGAPx (anchor):** NCBI's evidence-based pipeline produces well-curated multi-exon models with UTRs for conserved genes, plus pseudogene and lncRNA annotations. It is never modified, overwritten, or stripped in `canonical.gff3`. However, EGAPx misses or annotates as pseudogenes/lncRNAs many rapidly diverging tandem secreted effectors (notably S1A serine proteases and pseudoproteases).
2. **Stage 2 — Adjudicated Helixer:** Helixer predicts complete transcripts **including 5' and 3' UTRs**. Having UTRs matters critically for decoy-aware Salmon quantification of short secreted genes (330–550 bp CDS) with ~350 bp paired-end fragments: bare CDS-only models lose 40–78% of overhanging fragments to whole-genome decoys. Placing adjudicated Helixer ahead of StringTie and Tiberius preserves UTR-bearing models at shared loci.
3. **Stage 3 — Bridge-filtered, locus-split StringTie (TransDecoder):** Transcript assembly from all 30 paired carcass (`BC`) and salivary gland (`BS`) RNA-seq libraries recovers real UTR-bearing expressed loci missed by both EGAPx and Helixer.
4. **Stage 4 — Filtered Tiberius:** Tiberius recovers compact tandem paralogs (especially S1A trypsins inside arrays and large introns) missed by both Helixer and StringTie, including loci where StringTie produces chimeric read-through bridges. Because Tiberius emits CDS-only models (zero UTRs) and was run without softmasking, it runs last and only after repeat/support filtering.

## 2. Full-tissue StringTie and symmetric cohort thresholding

An earlier prototype used a salivary-only StringTie merge (`15 BS` libraries) and a salivary-only Salmon filter. Because downstream expression and differential-expression comparisons evaluate both salivary gland (`BS`) and carcass (`BC`), the canonical pipeline starts from the **full 30-library merged StringTie GTF** (`15 BC + 15 BS`), runs TransDecoder 7 (`-m 70 -S --complete_orfs_only --single_best_only --sensitive`), quantifies the raw StringTie transcripts across all 30 libraries with decoy-aware Salmon, and applies the replicate-cohort filter **symmetrically**:

- Libraries are grouped into biological replicate cohorts (`BCx`, `BCy`, `BCz`, `BSx`, `BSy`, `BSz`; 5 replicates each).
- A StringTie transcript passes if it achieves **TPM >= 5.0 in at least 3 of 5 replicates** (equivalently, cohort median TPM >= 5.0) in **at least one** cohort.

This eliminates tissue asymmetry in Stage 3 while suppressing single-library transcriptional noise.

## 3. Why naive AGAT complement fails and how each fix works

Unmodified `agat_sp_complement_annotations.pl` (AGAT 1.4.2) performs a simple rule: it preserves every Level-1 (`gene`) feature in `--ref` and inserts a Level-1 (`gene`) feature from `--add` if and only if **none** of its isoforms overlap a same-strand CDS in `--ref`. Five concrete issues arise from this rule:

### Issue A: StringTie gene-level fusion causes AGAT to drop valid tandem paralogs

StringTie often merges neighboring tandem paralogs into a single `MSTRG` gene ID. If even one isoform touches an EGAPx or Helixer CDS, AGAT drops the entire `MSTRG` gene — discarding adjacent non-overlapping paralogs.

**Fix (`prep_stringtie.py`, pre-Stage 3):**
- Discard StringTie's `MSTRG` gene grouping and re-cluster retained TransDecoder mRNAs into new Level-1 genes (`STG_000001`, ...) strictly by same-strand CDS exon overlap.
- Hold out isoforms with any internal CDS intron `>= 10,000 bp` during initial clustering so a single chimeric splice cannot fuse two disjoint tandem loci into one Level-1 gene; attach each held-out isoform only if it touches exactly one core locus, otherwise isolate it as a singleton gene.
- Trim UTR-only exons separated from the CDS by an outer intron `>= 10,000 bp` (`--trim-distal-utrs`).

### Issue B: Chimeric StringTie tandem bridges block compact Stage 4 Tiberius calls

Even after Level-1 splitting, individual chimeric StringTie isoforms that splice across 5–450 kb introns spanning tandem S1A arrays still sit on top of compact Tiberius models and prevent AGAT from inserting them in Stage 4. In initial audits without bridge demotion, 122 of 124 missing PF00089 Tiberius genes were directly blocked by such StringTie bridges.

**Fix (`filter_bridges.py`, between Stage 2 and Stage 3):**
Before Stage 3 AGAT runs, we identify all **compact coding genes** (every transcript has max CDS intron `< 5,000 bp`) across `stage2.gff3` (EGAPx + adjudicated Helixer) and `tiberius_filtered.gff3`. A split-StringTie mRNA is demoted if it meets either condition:
1. **`multi_locus_5kb`:** has a CDS intron `>= 5,000 bp` AND its CDS exons overlap `>= 2` distinct compact coding genes; OR
2. **`one_sided_tiberius_10kb`:** has a CDS intron `>= 10,000 bp` AND its CDS exons overlap `>= 1` compact filtered Tiberius gene whose entire CDS genomic span is `< 5,000 bp` and lies strictly on one side of that `>= 10,000 bp` intron.

Non-bridging sibling isoforms of the same StringTie gene are preserved, and genuine large-intron StringTie genes overlapping zero compact models are left completely untouched.

### Issue C: Priority order lets defective Helixer models block better downstream calls

Because AGAT never overwrites Stage 2, three classes of Helixer errors outside EGAPx CDS permanently block better Stage 3/4 structures: (i) Helixer truncations missing a conserved PF00089 domain recovered by Tiberius, (ii) unspliced Helixer over-merges or mis-splices contradicted by raw StringTie splice chains, and (iii) split Helixer gene pairs spanning a single multi-exon gene supported by raw StringTie.

**Fix (`adjudicate_helixer.py`, pre-Stage 2, non-circular):**
We withhold a Helixer gene outside EGAPx CDS *before* Stage 2 AGAT runs if it triggers any of three bounded, non-circular rules:
- **Rule A (domain rescue):** Helixer protein was assayed and fails the target HMMER domain screen (`E <= 1e-5`, `domE <= 1e-5`), while an overlapping filtered Tiberius gene passes.
- **Rule B (major spliced disagreement):** Helixer and filtered Tiberius CDS union lengths differ by `>= 1.5x` and `>= 300 bp`, zero raw merged StringTie transcripts match Helixer's CDS exon-intron chain, and at least one raw StringTie transcript exactly matches a spliced split-StringTie or filtered-Tiberius CDS chain.
- **Rule C (unified split-locus rescue):** A single multi-exon filtered Tiberius gene overlaps `>= 2` distinct non-EGAPx Helixer genes, a single raw StringTie transcript matches all CDS junctions of the unified Tiberius gene, and at least one Helixer half lacks any full compatible raw StringTie chain. All split halves are withheld together so the unified model inserts cleanly.

### Issue D: Unmasked Tiberius injects ~40,000 TE ORFs and ~10,000 unsupported calls

Raw Tiberius (run with `Softmasking: False`) emits >71,000 genes, of which >40,000 overlap named transposable elements across >=50% of their CDS. At the same time, real tandem S1A trypsins are occasionally mis-masked as `LTR/Gypsy` by automated repeat libraries (e.g., `g29014`), so blanket repeat masking loses genuine effectors.

**Fix (`filter_tiberius.py`, pre-Stage 4, strictly non-circular):**
Earlier prototypes fell back on expression from a prior Salmon run on raw Tiberius; primary-data audits showed that prior-only fallback admitted 956 nearly silent genes (only 5 reaching median TPM >= 5 and unique fragments >= 5, and 0 of 18 repeat-heavy SignalP models). The canonical pipeline **drops that circular dependency completely**. Every raw Tiberius gene outside EGAPx CDS is classified strictly from genomic and sequence evidence:

| Disposition | Rule | Kept? |
| --- | --- | --- |
| `EGAPx_CDS_overlap` | Same-strand CDS overlap with EGAPx | No (EGAPx anchor) |
| `tier_A_domain` | Target HMMER domain hit (PF00089, `E <= 1e-5`, `domE <= 1e-5`), any repeat level | **Yes** |
| `tier_A_signalp_nonTE` | SignalP 6 eukaryotic SP positive AND `< 50%` named-TE CDS | **Yes** |
| `tier_A_signalp_TE_supported` | SignalP 6 SP positive AND `>= 50%` named-TE CDS AND raw StringTie exon overlap | **Yes** |
| `tier_B_nonTE_stringtie` | `< 50%` named-TE CDS AND raw StringTie exon overlap | **Yes** |
| `excluded_named_TE_signalp_unsupported` | SignalP 6 SP positive AND `>= 50%` named-TE CDS AND no raw StringTie overlap | No |
| `excluded_named_TE` | `>= 50%` named-TE CDS without domain/supported-SignalP rescue | No |
| `excluded_nonTE_no_stringtie` | `< 50%` named-TE CDS without domain, SignalP, or raw StringTie overlap | No |

Named TEs are defined as RepeatMasker/Earl Grey top-level classes in `{DNA, LINE, LTR, SINE, RC, Retroposon, PLE, DIRS, Penelope, Crypton, Maverick, Helitron}` (excluding `Simple_repeat`, `Low_complexity`, `Satellite`, and `Unknown/Unclassified`).

### Issue E: Zero-CDS EGAPx collisions split or steal Salmon reads

Because AGAT compares CDS intervals only, it inserts Helixer, StringTie, and Tiberius coding genes directly on top of zero-CDS EGAPx features (`pseudogene`, `lncRNA`, and non-coding `transcript` features). Primary inspection showed:
- Hundreds of EGAPx pseudogenes sit directly on top of real rescued S1A trypsins.
- Over 200 EGAPx `lncRNA` / non-coding genes also overlap added coding genes — including 6 overlapping PF00089 S1A trypsins, base-pair identical copies splitting Salmon counts 50/50, and a 3-exon short-ORF salivary gene where the EGAPx `lncRNA` captured >10,500 TPM while leaving the identical Helixer coding model at 2.6 TPM.

**Fix (`build_quant_fasta.py`, post-merge):**
- `canonical.gff3` keeps **every EGAPx feature 100% intact** (zero structural edits or deletions to the anchor annotation).
- When building `canonical_quant.mrna.fasta` for Salmon, any zero-CDS EGAPx transcript (`pseudogene`, `lncRNA`, `transcript`, etc.) whose exons overlap a same-strand **added coding gene's CDS** is excluded from the Salmon FASTA and recorded in `ledgers/egapx_noncoding_collisions.tsv` with its replacing coding gene(s).
- Gating on **added CDS overlap** (rather than UTR-only touch) prevents false exclusion of adjacent transcripts sharing minor terminal exon overlap, and **EGAPx coding mRNAs are never excluded**.

## 4. Verification invariants and known limitations

### Automated invariants (`build_quant_fasta.py` and `qa_report.py`)
- Bit-for-bit monotonic preservation of every gene and transcript from Stage 1 → Stage 2 → Stage 3 → Stage 4.
- Zero cross-caller same-strand CDS overlaps in `canonical.gff3`.
- Exact roster accounting between `gffread` transcripts, excluded zero-CDS collisions, and `canonical_quant.mrna.fasta`.

### Known limitations
- **CDS-only Stage 4 models remain decoy-sensitive:** Rescued Tiberius models lack 5'/3' UTRs. Under decoy-aware Salmon with full-genome decoys, overhanging paired-end reads on short CDS-only transcripts still partially map to genome decoys (measured via no-decoy controls during development). This is an intrinsic property of CDS-only ab initio models when no UTR-bearing StringTie or Helixer model exists at the locus.
- **Tiberius rescue is biased toward expressed or secreted/domain-bearing loci:** Low-repeat Tiberius genes that are unexpressed in the 30 adult carcass/salivary libraries and lack both PF00089 and a SignalP 6 peptide (e.g., strictly embryonic/larval non-secreted genes missed by EGAPx and Helixer) are intentionally withheld to avoid admitting ~10,000 unsupported ab initio calls.
- **Unexpressed genes are retained in `canonical.gff3`:** Downstream differential-expression and effector analyses should apply their own expression thresholds on the final Salmon count/TPM matrix rather than assuming every gene in `canonical.gff3` is expressed in adult tissues.
