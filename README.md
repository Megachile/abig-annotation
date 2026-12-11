# abig-annotation

A reproducible, single-pass, non-circular four-stage annotation complementation pipeline for *Aciurina bigeloviae* (and other non-model eukaryotic genomes with rapidly expanding tandem effector arrays).

## Why this pipeline exists

Reference gene annotation pipelines such as NCBI EGAPx perform strongly on conserved genes, but systematically miss or misannotate rapidly evolving tandem gene families (such as secreted S1A serine proteases and pseudoproteases in gall-inducing insects). Complementing an anchor annotation with ab initio predictors (Helixer, Tiberius) and RNA-seq transcript assemblies (StringTie + TransDecoder) recovers those loci — **but naive `agat_sp_complement_annotations.pl` merges fail in five documented ways**:

1. **Level-1 gene fusion drops valid paralogs:** AGAT decides overlap at the Level-1 (`gene`) level. If any single isoform of a StringTie `MSTRG` gene touches an upstream CDS, AGAT drops the entire gene, wiping out neighboring tandem paralogs grouped under the same `MSTRG` ID.
2. **Chimeric StringTie tandem bridges block compact gene calls:** StringTie frequently stitches adjacent tandem paralogs across 5–450 kb chimeric introns. Placed before Tiberius, those bridges block compact ab initio calls across entire arrays.
3. **Priority order locks in upstream defects:** Because AGAT never overwrites `--ref`, a truncated, unspliced, or split Helixer gene in Stage 2 permanently blocks a full-length, splice-supported StringTie or Tiberius model.
4. **Unmasked ab initio callers flood the catalog with TE ORFs:** When an ab initio predictor (such as Tiberius without softmasking) is merged raw, tens of thousands of transposable-element ORFs enter the catalog while bare CDS-only models lose UTR-overhanging fragments to genome decoys in Salmon.
5. **Zero-CDS anchor collisions steal or split Salmon reads:** Because AGAT only checks CDS overlap, it inserts added coding models directly on top of zero-CDS anchor features (EGAPx `pseudogene`, `lncRNA`, and non-coding `transcript` models). Keeping both in the Salmon index splits reads 50/50 or lets the zero-CDS anchor steal 99%+ of reads from the coding model.

This repository wraps unmodified **AGAT 1.4.2** in explicit, audited **pre-merge filters** and a **post-merge quantification FASTA filter**, while leaving the anchor EGAPx GFF3 bit-for-bit intact.

## Pipeline architecture

```text
Inputs: Genome FASTA + EGAPx (anchor) + Helixer + Tiberius + Repeats GFF
        + Full merged StringTie GTF (carcass + salivary) + 30 RNA-seq pairs

  [1] Full StringTie GTF ──► TransDecoder 7 (-m 70 -S --complete_orfs_only --single_best_only --sensitive)
                          └──► Decoy-aware Salmon (all 30 BC+BS libraries)
                                └──► Symmetric cohort filter (TPM >= 5 in >= 3/5 reps of any BC/BS cohort)
                                      └──► CDS-overlap locus splitting + distal UTR trimming (>=10 kb)

  [2] Raw Tiberius ────────► Non-circular pre-filter (EGAPx overlap, Earl Grey named TE, PF00089 HMMER,
                             SignalP 6, raw 30-library StringTie exon overlap) ──► tiberius_filtered.gff3

  [3] Raw Helixer ─────────► Non-circular pre-adjudication (Rule A domain rescue, Rule B raw-StringTie
                             spliced disagreement, Rule C unified split-locus) ──► helixer_adjudicated.gff3

  [4] Sequential unmodified AGAT 1.4.2 complement:
        Stage 1: EGAPx (untouched anchor)
        Stage 2: AGAT(EGAPx + helixer_adjudicated.gff3) ──► stage2.gff3
        Bridge filter: demote StringTie mRNAs bridging >=2 compact genes (>=5 kb intron)
                       or one-sided compact Tiberius genes (>=10 kb intron)
        Stage 3: AGAT(stage2.gff3 + stringtie_bridge_filtered.gff3) ──► stage3.gff3
        Stage 4: AGAT(stage3.gff3 + tiberius_filtered.gff3) ──► canonical.gff3

  [5] Readback & post-merge Salmon cleanup:
        - Verify bit-for-bit monotonic preservation of every earlier stage
        - Verify zero cross-caller same-strand CDS overlaps in canonical.gff3
        - Keep every EGAPx feature intact in canonical.gff3
        - Exclude zero-CDS EGAPx transcripts (pseudogenes, lncRNAs, non-coding transcripts)
          whose exons overlap a same-strand added coding gene's CDS from canonical_quant.mrna.fasta
        - Run final decoy-aware Salmon quantification (all 30 libraries) + QA report
```

## Quickstart

### 1. Dependencies

- Python 3.9+ (standard library only; zero third-party Python packages required)
- [AGAT](https://github.com/NBISweden/AGAT) 1.4.2 (`agat_sp_complement_annotations.pl`, native or Apptainer/Singularity container)
- [TransDecoder](https://github.com/TransDecoder/TransDecoder) 7.0+
- [Salmon](https://combine-lab.github.io/salmon/) 1.10+
- [gffread](https://github.com/gpertea/gffread) 0.12+
- [HMMER](http://hmmer.org/) 3.3+ (`hmmsearch`, optional if no domain rescue HMM is used)
- [SignalP 6](https://services.healthtech.dtu.dk/services/SignalP-6.0/) (optional if precomputed or omitted)

### 2. Run unit tests

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

### 3. Configure and run

Copy the example configuration and set paths to your inputs and tools:

```bash
cp configs/example.env configs/local.env
# Edit configs/local.env with your absolute file paths and tool locations
```

Run locally on a single machine:

```bash
bin/run_pipeline.sh --config configs/local.env --stage all --threads 16
```

Or submit the full dependency-chained workflow on SLURM:

```bash
slurm/submit_all.sh configs/local.env logs/
```

## Key deliverables (`OUT_DIR`)

| File | Description |
| --- | --- |
| `canonical.gff3` | Final complemented GFF3 (EGAPx bit-for-bit intact; zero cross-caller CDS overlaps) |
| `canonical.proteins.faa` | Translated protein sequences from `canonical.gff3` (`gffread -S -y`) |
| `canonical_quant.mrna.fasta` | Clean transcript FASTA for Salmon (colliding zero-CDS anchor transcripts excluded) |
| `ledgers/stage_catalog_counts.tsv` | Gene and transcript counts by caller across all four stages |
| `ledgers/gene_caller_map.tsv` | Authoritative mapping from every `gene_id` in `canonical.gff3` to its originating caller |
| `ledgers/egapx_noncoding_collisions.tsv` | Every zero-CDS EGAPx transcript excluded from Salmon and its replacing coding gene(s) |
| `ledgers/tiberius_filter_ledger.tsv.gz` | Complete disposition and evidence table for every raw Tiberius gene |
| `ledgers/helixer_adjudication_ledger.tsv` | Pairwise Helixer adjudication decisions (Rules A and B) |
| `ledgers/helixer_split_locus_ledger.tsv` | Unified split-locus adjudication decisions (Rule C) |
| `ledgers/stringtie_bridge_ledger.tsv.gz` | Per-transcript chimeric tandem-bridge audit |
| `ledgers/stringtie_salmon_filter.tsv.gz` | Per-transcript cohort TPM table for the full StringTie assembly |
| `qa/QA_SUMMARY.md` | Human-readable mapping, decoy, repeat, expression, and domain summary |

## Documentation

- [docs/METHODS.md](docs/METHODS.md) — Detailed rationale for every design choice, AGAT failure mode, non-circular filtering rule, and known caveats.
- [docs/PARAMETERS.md](docs/PARAMETERS.md) — Complete configuration variable, CLI argument, and output schema reference.

## License

MIT License. See [LICENSE](LICENSE).
