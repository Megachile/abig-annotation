"""Comprehensive unit tests for all abig_annotation modules and edge cases."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from abig_annotation.adjudicate_helixer import adjudicate_helixer
from abig_annotation.build_quant_fasta import filter_quant_fasta, verify_stages
from abig_annotation.filter_bridges import filter_bridges
from abig_annotation.filter_stringtie_salmon import filter_stringtie_salmon
from abig_annotation.filter_tiberius import classify_tiberius_gene, filter_tiberius
from abig_annotation.gff import GFFRecord, read_fasta, read_gff3, read_signalp6
from abig_annotation.prep_stringtie import prep_stringtie
from abig_annotation.qa_report import project_domain_to_genome, qa_report


def write_text(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.lstrip("\n"), encoding="utf-8")
    return path


class TestStringTieSalmonFilter(unittest.TestCase):
    def test_symmetric_cohort_threshold(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            groups = write_text(
                root / "groups.tsv",
                """
sample\tgroup
BCx1\tBCx
BCx2\tBCx
BCx3\tBCx
BCx4\tBCx
BCx5\tBCx
BSx1\tBSx
BSx2\tBSx
BSx3\tBSx
BSx4\tBSx
BSx5\tBSx
""",
            )
            matrix = {
                "BCx1": (6.0, 0.0, 8.0),
                "BCx2": (5.0, 0.0, 9.0),
                "BCx3": (5.1, 0.0, 4.9),
                "BCx4": (0.0, 0.0, 0.0),
                "BCx5": (0.0, 0.0, 0.0),
                "BSx1": (0.0, 10.0, 7.0),
                "BSx2": (0.0, 5.0, 6.0),
                "BSx3": (0.0, 5.0, 1.0),
                "BSx4": (0.0, 1.0, 0.0),
                "BSx5": (0.0, 0.0, 0.0),
            }
            qdir = root / "quant"
            for sample, (t1, t2, t3) in matrix.items():
                write_text(
                    qdir / sample / "quant.sf",
                    f"Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                    f"MSTRG.1.1\t500\t350\t{t1}\t100\n"
                    f"MSTRG.2.1\t500\t350\t{t2}\t100\n"
                    f"MSTRG.3.1\t500\t350\t{t3}\t100\n",
                )
            out_ids = root / "pos.ids"
            res = filter_stringtie_salmon(
                qdir, groups, out_ids, root / "ledger.tsv.gz", root / "summary.tsv", min_tpm=5.0, min_group_reps=3
            )
            self.assertEqual(res, {"total": 3, "passed": 2})
            self.assertEqual(out_ids.read_text(encoding="utf-8").splitlines(), ["MSTRG.1.1", "MSTRG.2.1"])


class TestPrepStringTie(unittest.TestCase):
    def test_locus_split_bridge_holdout_and_utr_trim_both_strands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            td_gff = write_text(
                root / "td.gff3",
                """
##gff-version 3
chr2\ttransdecoder\tgene\t100\t45000\t.\t+\t.\tID=MSTRG.10
chr2\ttransdecoder\tmRNA\t100\t500\t.\t+\t.\tID=MSTRG.10.1.p1;Parent=MSTRG.10
chr2\ttransdecoder\texon\t100\t500\t.\t+\t.\tID=e1;Parent=MSTRG.10.1.p1
chr2\ttransdecoder\tCDS\t150\t450\t.\t+\t0\tID=c1;Parent=MSTRG.10.1.p1
chr2\ttransdecoder\tmRNA\t20000\t45000\t.\t+\t.\tID=MSTRG.10.2.p1;Parent=MSTRG.10
chr2\ttransdecoder\texon\t20000\t20500\t.\t+\t.\tID=e2a;Parent=MSTRG.10.2.p1
chr2\ttransdecoder\tCDS\t20100\t20450\t.\t+\t0\tID=c2a;Parent=MSTRG.10.2.p1
chr2\ttransdecoder\texon\t44500\t45000\t.\t+\t.\tID=e2u;Parent=MSTRG.10.2.p1
chr2\ttransdecoder\tthree_prime_UTR\t44500\t45000\t.\t+\t.\tID=u2;Parent=MSTRG.10.2.p1
chr2\ttransdecoder\tmRNA\t100\t20500\t.\t+\t.\tID=MSTRG.10.3.p1;Parent=MSTRG.10
chr2\ttransdecoder\texon\t100\t500\t.\t+\t.\tID=e3a;Parent=MSTRG.10.3.p1
chr2\ttransdecoder\tCDS\t150\t450\t.\t+\t0\tID=c3a;Parent=MSTRG.10.3.p1
chr2\ttransdecoder\texon\t20000\t20500\t.\t+\t.\tID=e3b;Parent=MSTRG.10.3.p1
chr2\ttransdecoder\tCDS\t20100\t20450\t.\t+\t0\tID=c3b;Parent=MSTRG.10.3.p1
chr2\ttransdecoder\tgene\t1000\t35000\t.\t-\t.\tID=MSTRG.20
chr2\ttransdecoder\tmRNA\t1000\t35000\t.\t-\t.\tID=MSTRG.20.1.p1;Parent=MSTRG.20
chr2\ttransdecoder\texon\t1000\t1200\t.\t-\t.\tID=em1;Parent=MSTRG.20.1.p1
chr2\ttransdecoder\tthree_prime_UTR\t1000\t1200\t.\t-\t.\tID=um1;Parent=MSTRG.20.1.p1
chr2\ttransdecoder\texon\t34500\t35000\t.\t-\t.\tID=em2;Parent=MSTRG.20.1.p1
chr2\ttransdecoder\tCDS\t34600\t34900\t.\t-\t0\tID=cm2;Parent=MSTRG.20.1.p1
""",
            )
            out_gff = root / "split.gff3"
            res = prep_stringtie(td_gff, out_gff, root / "split.tsv", bridge_intron_bp=10000, trim_utrs=True)
            self.assertEqual(res["retained_mrnas"], 4)
            self.assertEqual(res["output_genes"], 4)
            _, txs = read_gff3(out_gff)
            # Plus strand distal UTR trimmed
            self.assertEqual(txs["MSTRG.10.2.p1"].end, 20500)
            self.assertEqual(len(txs["MSTRG.10.2.p1"].exons), 1)
            # Minus strand distal 3' UTR (left side at 1000-1200) trimmed
            self.assertEqual(txs["MSTRG.20.1.p1"].start, 34500)
            self.assertEqual(len(txs["MSTRG.20.1.p1"].exons), 1)


class TestTiberiusFilter(unittest.TestCase):
    def test_classification_rules(self) -> None:
        self.assertEqual(classify_tiberius_gene(True, 600, 0, True, True, True), "EGAPx_CDS_overlap")
        self.assertEqual(classify_tiberius_gene(False, 600, 600, False, True, False), "tier_A_domain")
        self.assertEqual(classify_tiberius_gene(False, 600, 100, False, False, True), "tier_A_signalp_nonTE")
        self.assertEqual(classify_tiberius_gene(False, 600, 400, True, False, True), "tier_A_signalp_TE_supported")
        self.assertEqual(
            classify_tiberius_gene(False, 600, 400, False, False, True),
            "excluded_named_TE_signalp_unsupported",
        )
        self.assertEqual(classify_tiberius_gene(False, 600, 400, True, False, False), "excluded_named_TE")
        self.assertEqual(classify_tiberius_gene(False, 600, 100, True, False, False), "tier_B_nonTE_stringtie")
        self.assertEqual(classify_tiberius_gene(False, 600, 100, False, False, False), "excluded_nonTE_no_stringtie")

    def test_signalp_header_descriptions_and_short_orfs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            egapx = write_text(root / "egapx.gff3", "##gff-version 3\n")
            tib = write_text(
                root / "tib.gff3",
                """
##gff-version 3
chr2\tTiberius\tgene\t1000\t1600\t.\t+\t.\tID=g_pf_te
chr2\tTiberius\tmRNA\t1000\t1600\t.\t+\t.\tID=g_pf_te_t1;Parent=g_pf_te
chr2\tTiberius\texon\t1000\t1600\t.\t+\t.\tID=e1;Parent=g_pf_te_t1
chr2\tTiberius\tCDS\t1000\t1600\t.\t+\t0\tID=c1;Parent=g_pf_te_t1
chr2\tTiberius\tgene\t2000\t2600\t.\t+\t.\tID=g_sp_te_silent
chr2\tTiberius\tmRNA\t2000\t2600\t.\t+\t.\tID=g_sp_te_silent_t1;Parent=g_sp_te_silent
chr2\tTiberius\texon\t2000\t2600\t.\t+\t.\tID=e2;Parent=g_sp_te_silent_t1
chr2\tTiberius\tCDS\t2000\t2600\t.\t+\t0\tID=c2;Parent=g_sp_te_silent_t1
chr2\tTiberius\tgene\t3000\t3600\t.\t+\t.\tID=g_st_nonte
chr2\tTiberius\tmRNA\t3000\t3600\t.\t+\t.\tID=g_st_nonte_t1;Parent=g_st_nonte
chr2\tTiberius\texon\t3000\t3600\t.\t+\t.\tID=e3;Parent=g_st_nonte_t1
chr2\tTiberius\tCDS\t3000\t3600\t.\t+\t0\tID=c3;Parent=g_st_nonte_t1
chr2\tTiberius\tgene\t4000\t4020\t.\t+\t.\tID=g_tiny
chr2\tTiberius\tmRNA\t4000\t4020\t.\t+\t.\tID=g_tiny_t1;Parent=g_tiny
chr2\tTiberius\texon\t4000\t4020\t.\t+\t.\tID=e4;Parent=g_tiny_t1
chr2\tTiberius\tCDS\t4000\t4020\t.\t+\t0\tID=c4;Parent=g_tiny_t1
""",
            )
            repeats = write_text(root / "rep.gff", "chr2\tEarl_Grey\tLTR?/Gypsy\t1000\t2600\t.\t+\t.\tID=r1\n")
            raw_st = write_text(
                root / "st.gtf",
                'chr2\tStringTie\texon\t3100\t3500\t1000\t+\t.\tgene_id "M1"; transcript_id "M1.1";\n',
            )
            dom = write_text(
                root / "dom.domtbl",
                "g_pf_te_t1 - 200 PF00089.32 - 220 1e-30 100.0 0.0 1 1 1e-30 1e-30 100.0 0.0 1 200 1 200 1 200 0.95 desc\n",
            )
            # SignalP 6 preserves FASTA header descriptions and omits sequences <10 aa (g_tiny_t1)
            sp = write_text(
                root / "sp.txt",
                "# Header\n"
                "g_pf_te_t1 gene=g_pf_te\tOTHER\t0.1\n"
                "g_sp_te_silent_t1 gene=g_sp_te_silent\tSP\t0.9\n"
                "g_st_nonte_t1 gene=g_st_nonte\tOTHER\t0.1\n",
            )
            faa = write_text(
                root / "tib.faa",
                ">g_pf_te_t1 gene=g_pf_te\n" + "M" * 50 + "*\n"
                ">g_sp_te_silent_t1 gene=g_sp_te_silent\n" + "M" * 50 + "*\n"
                ">g_st_nonte_t1 gene=g_st_nonte\n" + "M" * 50 + "*\n"
                ">g_tiny_t1 gene=g_tiny\nMAAAA*\n",
            )
            self.assertEqual(read_signalp6(sp)["g_sp_te_silent_t1"], "SP")
            res = filter_tiberius(
                tib, egapx, repeats, [raw_st], root / "out.gff3", root / "led.tsv", root / "sum.tsv",
                domain_domtbl=dom, signalp_txt=sp, proteins_faa=faa,
            )
            self.assertEqual(res, {"raw": 4, "retained": 2})
            genes, _ = read_gff3(root / "out.gff3")
            self.assertEqual(set(genes.keys()), {"g_pf_te", "g_st_nonte"})


class TestHelixerAdjudicationAndBridges(unittest.TestCase):
    def test_clean_exon_boundary_rule_c_and_rule_a_unassayed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            egapx = write_text(root / "eg.gff3", "##gff-version 3\n")
            # h_dom fails PF00089; h_split1 + h_split2 cleanly split 2-exon t_uni along exact exon boundaries!
            hel = write_text(
                root / "hel.gff3",
                """
##gff-version 3
chr2\tHelixer\tgene\t100\t400\t.\t+\t.\tID=h_dom
chr2\tHelixer\tmRNA\t100\t400\t.\t+\t.\tID=h_dom.1;Parent=h_dom
chr2\tHelixer\texon\t100\t400\t.\t+\t.\tID=e1;Parent=h_dom.1
chr2\tHelixer\tCDS\t100\t400\t.\t+\t0\tID=c1;Parent=h_dom.1
chr2\tHelixer\tgene\t5000\t5300\t.\t+\t.\tID=h_split1
chr2\tHelixer\tmRNA\t5000\t5300\t.\t+\t.\tID=h_split1.1;Parent=h_split1
chr2\tHelixer\texon\t5000\t5300\t.\t+\t.\tID=e2;Parent=h_split1.1
chr2\tHelixer\tCDS\t5000\t5300\t.\t+\t0\tID=c2;Parent=h_split1.1
chr2\tHelixer\tgene\t5600\t5900\t.\t+\t.\tID=h_split2
chr2\tHelixer\tmRNA\t5600\t5900\t.\t+\t.\tID=h_split2.1;Parent=h_split2
chr2\tHelixer\texon\t5600\t5900\t.\t+\t.\tID=e3;Parent=h_split2.1
chr2\tHelixer\tCDS\t5600\t5900\t.\t+\t0\tID=c3;Parent=h_split2.1
chr2\tHelixer\tgene\t9000\t9500\t.\t+\t.\tID=h_keep
chr2\tHelixer\tmRNA\t9000\t9500\t.\t+\t.\tID=h_keep.1;Parent=h_keep
chr2\tHelixer\texon\t9000\t9500\t.\t+\t.\tID=e4;Parent=h_keep.1
chr2\tHelixer\tCDS\t9000\t9500\t.\t+\t0\tID=c4;Parent=h_keep.1
""",
            )
            tib = write_text(
                root / "tib.gff3",
                """
##gff-version 3
chr2\tTiberius\tgene\t100\t700\t.\t+\t.\tID=t_dom
chr2\tTiberius\tmRNA\t100\t700\t.\t+\t.\tID=t_dom_t1;Parent=t_dom
chr2\tTiberius\texon\t100\t700\t.\t+\t.\tID=te1;Parent=t_dom_t1
chr2\tTiberius\tCDS\t100\t700\t.\t+\t0\tID=tc1;Parent=t_dom_t1
chr2\tTiberius\tgene\t5000\t5900\t.\t+\t.\tID=t_uni
chr2\tTiberius\tmRNA\t5000\t5900\t.\t+\t.\tID=t_uni_t1;Parent=t_uni
chr2\tTiberius\texon\t5000\t5300\t.\t+\t.\tID=te2a;Parent=t_uni_t1
chr2\tTiberius\tCDS\t5000\t5300\t.\t+\t0\tID=tc2a;Parent=t_uni_t1
chr2\tTiberius\texon\t5600\t5900\t.\t+\t.\tID=te2b;Parent=t_uni_t1
chr2\tTiberius\tCDS\t5600\t5900\t.\t+\t0\tID=tc2b;Parent=t_uni_t1
""",
            )
            raw_st = write_text(
                root / "raw_st.gtf",
                """
chr2\tStringTie\texon\t4950\t5300\t1000\t+\t.\tgene_id "M1"; transcript_id "M1.1";
chr2\tStringTie\texon\t5600\t5950\t1000\t+\t.\tgene_id "M1"; transcript_id "M1.1";
""",
            )
            split_st = write_text(root / "split_st.gff3", "##gff-version 3\n")
            t_dom = write_text(
                root / "t_dom.domtbl",
                "t_dom_t1 - 200 PF00089.32 - 220 1e-30 100.0 0.0 1 1 1e-30 1e-30 100.0 0.0 1 200 1 200 1 200 0.95 desc\n",
            )
            h_dom = write_text(root / "h_dom.domtbl", "# empty\n")

            # Case 1: Both domtbls supplied -> Rule A withholds h_dom, Rule C withholds BOTH clean exon-boundary halves!
            adj = adjudicate_helixer(
                hel, tib, egapx, split_st, [raw_st],
                root / "hel_adj.gff3", root / "adj.tsv", root / "split_adj.tsv", root / "adj_sum.tsv",
                helixer_domain_domtbl=h_dom, tiberius_domain_domtbl=t_dom,
            )
            self.assertEqual(adj, {"raw": 4, "retained": 1, "withheld": 3})
            kept_g, _ = read_gff3(root / "hel_adj.gff3")
            self.assertEqual(set(kept_g.keys()), {"h_keep"})

            # Case 2: helixer_domain_domtbl=None -> Rule A must NOT withhold h_dom!
            adj2 = adjudicate_helixer(
                hel, tib, egapx, split_st, [raw_st],
                root / "hel_adj2.gff3", root / "adj2.tsv", root / "split_adj2.tsv", root / "adj_sum2.tsv",
                helixer_domain_domtbl=None, tiberius_domain_domtbl=t_dom,
            )
            kept_g2, _ = read_gff3(root / "hel_adj2.gff3")
            self.assertIn("h_dom", kept_g2)
            self.assertEqual(adj2["retained"], 2)

    def test_bridge_demotion_no_s2_tiberius_double_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Single compact locus at 30000-30500 called by BOTH Stage 2 Helixer AND filtered Tiberius,
            # plus a second distinct locus at 50000-50500 (Tiberius only).
            stage2 = write_text(
                root / "stage2.gff3",
                """
##gff-version 3
chr2\tHelixer\tgene\t30000\t30500\t.\t+\t.\tID=h_dup
chr2\tHelixer\tmRNA\t30000\t30500\t.\t+\t.\tID=h_dup.1;Parent=h_dup
chr2\tHelixer\texon\t30000\t30500\t.\t+\t.\tID=he1;Parent=h_dup.1
chr2\tHelixer\tCDS\t30000\t30500\t.\t+\t0\tID=hc1;Parent=h_dup.1
""",
            )
            tib = write_text(
                root / "tib.gff3",
                """
##gff-version 3
chr2\tTiberius\tgene\t30000\t30500\t.\t+\t.\tID=t_dup
chr2\tTiberius\tmRNA\t30000\t30500\t.\t+\t.\tID=t_dup_t1;Parent=t_dup
chr2\tTiberius\texon\t30000\t30500\t.\t+\t.\tID=te1;Parent=t_dup_t1
chr2\tTiberius\tCDS\t30000\t30500\t.\t+\t0\tID=tc1;Parent=t_dup_t1
chr2\tTiberius\tgene\t50000\t50500\t.\t+\t.\tID=t_second
chr2\tTiberius\tmRNA\t50000\t50500\t.\t+\t.\tID=t_second_t1;Parent=t_second
chr2\tTiberius\texon\t50000\t50500\t.\t+\t.\tID=te2;Parent=t_second_t1
chr2\tTiberius\tCDS\t50000\t50500\t.\t+\t0\tID=tc2;Parent=t_second_t1
""",
            )
            # M_single_locus has a 6kb intron touching ONLY the 30000-30500 locus (should be KEPT, not double-counted!)
            # M_two_loci bridges 30000-30500 and 50000-50500 (should be DROPPED!)
            split_st = write_text(
                root / "split_st.gff3",
                """
##gff-version 3
chr2\tStringTie_TD\tgene\t30000\t37000\t.\t+\t.\tID=STG_000001
chr2\tStringTie_TD\tmRNA\t30000\t37000\t.\t+\t.\tID=M_single_locus.p1;Parent=STG_000001
chr2\tStringTie_TD\texon\t30000\t30500\t.\t+\t.\tID=se1;Parent=M_single_locus.p1
chr2\tStringTie_TD\tCDS\t30000\t30500\t.\t+\t0\tID=sc1;Parent=M_single_locus.p1
chr2\tStringTie_TD\texon\t36600\t37000\t.\t+\t.\tID=se2;Parent=M_single_locus.p1
chr2\tStringTie_TD\tCDS\t36600\t37000\t.\t+\t0\tID=sc2;Parent=M_single_locus.p1
chr2\tStringTie_TD\tgene\t30000\t50500\t.\t+\t.\tID=STG_000002
chr2\tStringTie_TD\tmRNA\t30000\t50500\t.\t+\t.\tID=M_two_loci.p1;Parent=STG_000002
chr2\tStringTie_TD\texon\t30000\t30500\t.\t+\t.\tID=se3;Parent=M_two_loci.p1
chr2\tStringTie_TD\tCDS\t30000\t30500\t.\t+\t0\tID=sc3;Parent=M_two_loci.p1
chr2\tStringTie_TD\texon\t50000\t50500\t.\t+\t.\tID=se4;Parent=M_two_loci.p1
chr2\tStringTie_TD\tCDS\t50000\t50500\t.\t+\t0\tID=sc4;Parent=M_two_loci.p1
""",
            )
            br = filter_bridges(split_st, stage2, tib, root / "br.gff3", root / "br.tsv", root / "br_sum.tsv")
            self.assertEqual(br, {"input": 2, "demoted": 1, "retained": 1, "genes": 1})
            _, txs = read_gff3(root / "br.gff3")
            self.assertEqual(set(txs.keys()), {"M_single_locus.p1"})


class TestBuildQuantFastaAndQA(unittest.TestCase):
    def test_zero_cds_cds_gated_exclusion_and_zero_added_qa(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            egapx = write_text(
                root / "eg.gff3",
                """
##gff-version 3
chr2\tEGAPx\tgene\t100\t400\t.\t+\t.\tID=eg_cod
chr2\tEGAPx\tmRNA\t100\t400\t.\t+\t.\tID=eg_cod_t1;Parent=eg_cod
chr2\tEGAPx\texon\t100\t400\t.\t+\t.\tID=e1;Parent=eg_cod_t1
chr2\tEGAPx\tCDS\t150\t350\t.\t+\t0\tID=c1;Parent=eg_cod_t1
chr2\tEGAPx\tpseudogene\t1000\t1400\t.\t+\t.\tID=eg_pseudo
chr2\tEGAPx\tmRNA\t1000\t1400\t.\t+\t.\tID=eg_pseudo_t1;Parent=eg_pseudo
chr2\tEGAPx\texon\t1000\t1400\t.\t+\t.\tID=e2;Parent=eg_pseudo_t1
chr2\tEGAPx\tgene\t2000\t2400\t.\t+\t.\tID=eg_lnc_cds
chr2\tEGAPx\tlncRNA\t2000\t2400\t.\t+\t.\tID=eg_lnc_cds_t1;Parent=eg_lnc_cds
chr2\tEGAPx\texon\t2000\t2400\t.\t+\t.\tID=e3;Parent=eg_lnc_cds_t1
chr2\tEGAPx\tgene\t3000\t3100\t.\t+\t.\tID=eg_lnc_utr_only
chr2\tEGAPx\tlncRNA\t3000\t3100\t.\t+\t.\tID=eg_lnc_utr_t1;Parent=eg_lnc_utr_only
chr2\tEGAPx\texon\t3000\t3100\t.\t+\t.\tID=e4;Parent=eg_lnc_utr_t1
""",
            )
            hel = write_text(
                root / "hel.gff3",
                """
##gff-version 3
chr2\tHelixer\tgene\t1050\t1350\t.\t+\t.\tID=h1
chr2\tHelixer\tmRNA\t1050\t1350\t.\t+\t.\tID=h1_t1;Parent=h1
chr2\tHelixer\texon\t1050\t1350\t.\t+\t.\tID=he1;Parent=h1_t1
chr2\tHelixer\tCDS\t1050\t1350\t.\t+\t0\tID=hc1;Parent=h1_t1
chr2\tHelixer\tgene\t2000\t2400\t.\t+\t.\tID=h2
chr2\tHelixer\tmRNA\t2000\t2400\t.\t+\t.\tID=h2_t1;Parent=h2
chr2\tHelixer\texon\t2000\t2400\t.\t+\t.\tID=he2;Parent=h2_t1
chr2\tHelixer\tCDS\t2050\t2350\t.\t+\t0\tID=hc2;Parent=h2_t1
chr2\tHelixer\tgene\t3050\t3600\t.\t+\t.\tID=h3
chr2\tHelixer\tmRNA\t3050\t3600\t.\t+\t.\tID=h3_t1;Parent=h3
chr2\tHelixer\texon\t3050\t3600\t.\t+\t.\tID=he3;Parent=h3_t1
chr2\tHelixer\tCDS\t3200\t3500\t.\t+\t0\tID=hc3;Parent=h3_t1
""",
            )
            empty = write_text(root / "empty.gff3", "##gff-version 3\n")
            stage2 = write_text(
                root / "stage2.gff3",
                egapx.read_text(encoding="utf-8") + hel.read_text(encoding="utf-8").replace("##gff-version 3\n", ""),
            )
            all_fa = write_text(
                root / "all.fa",
                ">eg_cod_t1\nAAAA\n>eg_pseudo_t1\nCCCC\n>eg_lnc_cds_t1\nGGGG\n>eg_lnc_utr_t1\nTTTT\n"
                ">h1_t1\nAAAA\n>h2_t1\nCCCC\n>h3_t1\nGGGG\n",
            )
            genes, txs, cmap = verify_stages(
                egapx, stage2, stage2, stage2, hel, empty, empty,
                root / "counts.tsv", root / "caller_map.tsv",
            )
            res = filter_quant_fasta(
                genes, txs, cmap, all_fa, root / "quant.fa", root / "coll.tsv", root / "roster.tsv",
                exclude_modes="all_zero_cds",
            )
            self.assertEqual(res, {"gffread": 7, "salmon": 5, "excluded": 2})
            kept_ids = {rid for rid, _ in read_fasta(root / "quant.fa")}
            self.assertNotIn("eg_pseudo_t1", kept_ids)
            self.assertNotIn("eg_lnc_cds_t1", kept_ids)
            self.assertIn("eg_lnc_utr_t1", kept_ids)
            self.assertIn("eg_cod_t1", kept_ids)

            # Verify QA report works even with zero added genes (no ZeroDivisionError)
            verify_stages(egapx, egapx, egapx, egapx, empty, empty, empty, root / "c0.tsv", root / "cm0.tsv")
            groups = write_text(root / "groups.tsv", "sample\tgroup\nBSx1\tBSx\n")
            qdir = root / "q" / "BSx1"
            write_text(qdir / "aux_info" / "meta_info.json", json.dumps({"num_processed": 1000, "num_mapped": 800, "num_decoy_fragments": 100}))
            write_text(qdir / "quant.sf", "Name\tLength\tEffectiveLength\tTPM\tNumReads\neg_cod_t1\t300\t200\t50.0\t500\n")
            rep = write_text(root / "rep.gff", "chr2\tEarl_Grey\tLTR/Gypsy\t1000\t1200\t.\t+\t.\tID=r1\n")
            qa_report(egapx, root / "cm0.tsv", rep, root / "q", groups, root / "qa0")
            self.assertTrue((root / "qa0" / "QA_SUMMARY.md").is_file())

    def test_minus_strand_domain_projection(self) -> None:
        # Minus-strand 2-exon CDS: exon_upstream (1091..1100, 10bp, phase 1 -> skip 1bp -> 9bp = 3 aa)
        #                          exon_downstream (1001..1012, 12bp -> 4 aa)
        tx = GFFRecord("chr2", "Tiberius", "mRNA", 1001, 1100, "-", {"ID": "t_minus"}, exons=[], cds=[(1001, 1012, 0), (1091, 1100, 1)])
        # aa 1..3 -> 1091..1099; aa 4..5 -> 1007..1012
        self.assertEqual(project_domain_to_genome(tx, 1, 3), (1091, 1099))
        self.assertEqual(project_domain_to_genome(tx, 2, 5), (1007, 1096))


if __name__ == "__main__":
    unittest.main()
