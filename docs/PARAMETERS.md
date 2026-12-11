# Configuration Parameters and Output Schemas

## Configuration variables (`configs/example.env`)

| Variable | Default | Description |
| --- | --- | --- |
| `GENOME_FASTA` | required | Reference genome assembly FASTA |
| `EGAPX_GFF` | required | Stage 1 anchor annotation GFF3 (preserved untouched) |
| `HELIXER_GFF` | required | Stage 2 ab initio GFF3 (with UTRs) |
| `TIBERIUS_GFF` | required | Stage 4 ab initio GFF3 |
| `REPEATS_GFF` | required | Earl Grey or RepeatMasker repeat annotation GFF |
| `STRINGTIE_RAW_GTF` | required | Full merged StringTie GTF across all libraries being quantified |
| `DOMAIN_HMM` | optional | Pfam HMM profile (e.g. `PF00089_MODEL.hmm`) for domain rescue and QA span census |
| `READS_DIR` | required | Directory of cleaned paired-end FASTQ files |
| `READS_R1_SUFFIX` / `READS_R2_SUFFIX` | `_R1.clean.fastq.gz` / `_R2.clean.fastq.gz` | Mate filename suffixes appended to each sample ID |
| `SAMPLE_GROUPS_TSV` | `configs/abig_bc_bs_groups.tsv` | Two-column TSV (`sample`, `group`) defining replicate cohorts |
| `OUT_DIR` | required | Durable output directory for `canonical.gff3`, FASTAs, ledgers, and QA |
| `WORK_DIR` | required | Scratch directory for TransDecoder, Salmon indexes/quants, and AGAT intermediates |
| `PRECOMPUTED_*` | empty | Optional precomputed protein FASTA, HMMER domtbl, and SignalP 6 outputs |
| `APPTAINER_MODULE` | empty | Optional HPC environment module loaded before AGAT in SLURM jobs |
| `STRINGTIE_MIN_TPM` | `5.0` | Minimum TPM per replicate for StringTie expression filter |
| `STRINGTIE_MIN_GROUP_REPS` | `3` | Minimum replicates `>= STRINGTIE_MIN_TPM` within any replicate group |
| `TRANSDECODER_MIN_AA` | `70` | Minimum ORF length in amino acids passed to `TransDecoder -m` |
| `BRIDGE_INTRON_BP` | `10000` | Long-intron threshold for StringTie clustering holdout and distal UTR trimming |
| `MULTI_LOCUS_INTRON_BP` | `5000` | Min CDS intron (bp) for multi-locus chimeric bridge demotion |
| `ONE_SIDED_INTRON_BP` | `10000` | Min CDS intron (bp) for one-sided compact Tiberius bridge demotion |
| `COMPACT_MAX_INTRON_BP` | `5000` | Max CDS intron (bp) defining a compact coding gene |
| `COMPACT_MAX_SPAN_BP` | `5000` | Max genomic CDS span (bp) for one-sided Tiberius bridge anchor |
| `TE_FRACTION_CUTOFF` | `0.5` | Named-TE union CDS overlap fraction cutoff for Tiberius pre-filter |
| `DOMAIN_EVALUE` | `1e-5` | HMMER full-sequence and independent domain E-value cutoff |
| `DOMAIN_Z` | `161819` | Fixed `hmmsearch -Z` database size for reproducible E-values across panels |
| `DOMAIN_QA_MIN_HMM_LEN` | `110` | Minimum HMM alignment length (aa) for QA non-overlapping domain span census |
| `HELIXER_MIN_RATIO` | `1.5` | Minimum CDS length ratio triggering Rule B splice adjudication |
| `HELIXER_MIN_DIFF_BP` | `300` | Minimum absolute CDS length difference (bp) triggering Rule B |
| `QUANT_EXCLUDE_MODE` | `all_zero_cds` | Post-merge Salmon exclusion mode (`all_zero_cds` or `pseudogene_only`) |
| `SALMON_K` | `31` | Salmon k-mer length |
| `SALMON_LIBTYPE` | `ISR` | Salmon library strandedness (`ISR` for RF dUTP paired-end reads) |
| `SALMON_MAX_READ_OCC` | `1000` | Elevated `--maxReadOcc` to retain multi-mapping reads in tandem paralog arrays |
| `SALMON_EXTRA_FLAGS` | `--recoverOrphans --seqBias --gcBias` | Additional Salmon quant flags |

## Key output schemas

- **`ledgers/stage_catalog_counts.tsv`**: `stage`, `caller`, `total_genes`, `coding_genes`, `total_transcripts`, `mRNAs`
- **`ledgers/gene_caller_map.tsv`**: `gene_id`, `caller`, `gene_kind`, `contig`, `strand`, `start`, `end`
- **`ledgers/egapx_noncoding_collisions.tsv`**: `anchor_gene`, `anchor_gene_kind`, `anchor_transcript`, `anchor_tx_kind`, `contig`, `strand`, `start`, `end`, `present_in_gffread_fasta`, `replacing_callers`, `replacing_genes`, `replacing_transcripts`
- **`ledgers/tiberius_filter_ledger.tsv.gz`**: `gene`, `contig`, `strand`, `start`, `end`, `CDS_transcripts`, `CDS_union_bp`, `named_TE_bp`, `named_TE_fraction`, `EGAPx_CDS_overlap`, `EGAPx_CDS_ids`, `raw_StringTie_overlap`, `domain_hit_transcripts`, `SignalP_positive_transcripts`, `CDS_transcripts_total`, `CDS_transcripts_assayed`, `disposition`
- **`ledgers/stringtie_bridge_ledger.tsv.gz`**: `transcript`, `split_gene`, `contig`, `strand`, `phased_CDS`, `max_CDS_intron_bp`, `CDS_introns_ge_cutoff`, `compact_gene_count`, `compact_gene_CDS`, `one_sided_Tiberius_gene_and_intron`, `rules`, `disposition`
- **`qa/mapping_pooled.tsv`**: `tissue_prefix`, `num_processed`, `num_mapped`, `num_decoy`, `mapped_pct`, `decoy_pct`
- **`qa/gene_expression_summary.tsv.gz`**: `gene_id`, `caller`, `gene_kind`, `is_coding`, `named_TE_ge50`, `max_TPM`, `median_TPM_<group>...`, `median_reads_<group>...`
