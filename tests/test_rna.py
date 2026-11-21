"""Automated tests for the nano_pcr.rna fusion-transcript & PTD primer design module."""
from __future__ import annotations

import os
import random

import pysam
import pytest

from nano_pcr.core.fasta import Genome
from nano_pcr.core.seq import reverse_complement
from nano_pcr.rna.catalog import (
    load_controls_catalog,
    load_fusions_catalog,
    load_transcript_catalog,
    select_junctions,
    validate_catalog,
)
from nano_pcr.rna.config import RnaSettings
from nano_pcr.rna.outputs import write_rna_outputs
from nano_pcr.rna.pipeline import run_rna_design
from nano_pcr.rna.transcripts import check_junction_reading_frame, load_transcript_db
from tools.verify_rna_design import verify_rna


def _clean_coding_exon(rng: random.Random, n_codons: int) -> str:
    """Generate a primer-friendly, stop-codon-free coding sequence (~50% GC, homopolymer <= 3)."""
    good_codons = [
        "GCT", "GCC", "GCA", "CGT", "CGC", "AAC", "GAC", "TGC", "CAG", "GAG",
        "GGT", "GGC", "CAC", "ATC", "CTG", "CTC", "AAG", "TTC", "CCA", "CCT",
        "TCC", "TCT", "ACC", "ACT", "TGG", "TAC", "GTG", "GTC", "GTT", "ATG",
    ]
    chars = ""
    while len(chars) < n_codons * 3:
        cod = rng.choice(good_codons)
        cand = chars + cod
        tail = cand[-12:]
        if any(b * 4 in tail for b in "ACGT"):
            continue
        chars = cand
    return chars[:n_codons * 3]


@pytest.fixture(scope="module")
def rna_synthetic(tmp_path_factory):
    """Synthetic multi-chromosome genome + GFF3 + fusion/control catalogs covering all RNA edge cases."""
    pybwa = pytest.importorskip("pybwa")
    folder = tmp_path_factory.mktemp("rna_synth")
    rng = random.Random(2026)

    def intronic(length: int) -> str:
        out = []
        alphabet = "ACGT"
        while len(out) < length:
            b = rng.choice(alphabet)
            if len(out) >= 3 and out[-1] == b and out[-2] == b and out[-3] == b:
                continue
            out.append(b)
        return "".join(out)

    # Build chromosomes chr1 (+ genes), chr9 (- genes including PAX5!), chrX + chrY (PAR1 gene CRLF2/P2RY8).
    chrom_seqs = {
        "chr1": list(intronic(95_000)),
        "chr9": list(intronic(95_000)),
        "chrX": list(intronic(60_000)),
        "chrY": list(intronic(60_000)),
    }
    gff_lines = ["##gff-version 3"]

    def place_gene(
        chrom: str,
        start_cursor: int,
        strand: str,
        gene: str,
        tx_id: str,
        exon_seqs: list[str],
        intron_sizes: list[int],
        cds_first_exon: int = 1,
        utr5_len: int = 30,
    ):
        """Embed `exon_seqs` (given 5'->3' in transcript sense!) onto `chrom` and append GFF3 records."""
        assert len(intron_sizes) == len(exon_seqs) - 1
        # Order exons on genomic coordinates.
        if strand == "+":
            ordered = list(enumerate(exon_seqs, 1))
            gaps = intron_sizes
        else:
            # On '-' strand, last transcript exon has lowest genomic coordinate!
            ordered = list(reversed(list(enumerate(exon_seqs, 1))))
            gaps = list(reversed(intron_sizes))

        pos = start_cursor
        g_spans_by_exon = {}
        for idx, (ex_num, ex_seq) in enumerate(ordered):
            genomic_piece = ex_seq if strand == "+" else reverse_complement(ex_seq)
            g_lo = pos
            g_hi = pos + len(genomic_piece) - 1
            chrom_seqs[chrom][g_lo - 1:g_hi] = list(genomic_piece)
            g_spans_by_exon[ex_num] = (g_lo, g_hi)
            pos = g_hi + 1 + (gaps[idx] if idx < len(gaps) else 0)

        tx_lo = min(lo for lo, _ in g_spans_by_exon.values())
        tx_hi = max(hi for _, hi in g_spans_by_exon.values())
        gff_lines.append(f"{chrom}\tRefSeq\tgene\t{tx_lo}\t{tx_hi}\t.\t{strand}\t.\tID=gene-{gene};Name={gene};gene={gene}")
        gff_lines.append(
            f"{chrom}\tRefSeq\tmRNA\t{tx_lo}\t{tx_hi}\t.\t{strand}\t.\t"
            f"ID=rna-{tx_id};Parent=gene-{gene};Name={tx_id};transcript_id={tx_id};gene={gene}"
        )
        for ex_num in range(1, len(exon_seqs) + 1):
            g_lo, g_hi = g_spans_by_exon[ex_num]
            gff_lines.append(
                f"{chrom}\tRefSeq\texon\t{g_lo}\t{g_hi}\t.\t{strand}\t.\t"
                f"ID=exon-{tx_id}-{ex_num};Parent=rna-{tx_id};transcript_id={tx_id};gene={gene}"
            )
            if ex_num >= cds_first_exon:
                c_lo, c_hi = g_lo, g_hi
                if ex_num == cds_first_exon and utr5_len > 0:
                    if strand == "+":
                        c_lo = g_lo + utr5_len
                    else:
                        c_hi = g_hi - utr5_len
                if c_lo <= c_hi:
                    gff_lines.append(
                        f"{chrom}\tRefSeq\tCDS\t{c_lo}\t{c_hi}\t.\t{strand}\t0\t"
                        f"ID=cds-{tx_id}-{ex_num};Parent=rna-{tx_id};transcript_id={tx_id};gene={gene}"
                    )

    # 1. KMT2A (+ strand on chr1): 12 exons; e2..e3 upstream for KMT2A-PTD, e8..e11 BCR1/BCR2 stepped breakpoints!
    kmt2a_exons = [
        "ACGTAC" * 5 + "ATG" + _clean_coding_exon(rng, 65),  # e1 (228 bp, 30 bp 5'UTR)
        _clean_coding_exon(rng, 30),                          # e2 (90 bp)
        _clean_coding_exon(rng, 180),                         # e3 (540 bp -> makes PTD span > 1,200 bp)
        _clean_coding_exon(rng, 45),                          # e4
        _clean_coding_exon(rng, 45),                          # e5
        _clean_coding_exon(rng, 40),                          # e6
        _clean_coding_exon(rng, 90),                          # e7 (270 bp)
        _clean_coding_exon(rng, 36),                          # e8 (108 bp)
        _clean_coding_exon(rng, 45),                          # e9 (135 bp)
        _clean_coding_exon(rng, 42),                          # e10 (126 bp)
        _clean_coding_exon(rng, 55),                          # e11 (165 bp)
        _clean_coding_exon(rng, 60) + "TAA",                  # e12
    ]
    place_gene("chr1", 1000, "+", "KMT2A", "NM_001197104.2", kmt2a_exons, [600] * 11, cds_first_exon=1, utr5_len=30)

    # 2. AFF1 (+ strand on chr1): 6 exons (3' partner of KMT2A at e4 and e5).
    aff1_exons = [
        "GCTAGC" * 5 + "ATG" + _clean_coding_exon(rng, 50),
        _clean_coding_exon(rng, 45),
        _clean_coding_exon(rng, 45),
        _clean_coding_exon(rng, 65),
        _clean_coding_exon(rng, 75),
        _clean_coding_exon(rng, 90) + "TGA",
    ]
    place_gene("chr1", 20000, "+", "AFF1", "NM_001166693.2", aff1_exons, [500] * 5, cds_first_exon=1, utr5_len=30)

    # 3. MLLT3 (- strand on chr9): 6 exons (3' partner of KMT2A at e5; plus an out-of-frame e4+1nt test exon!).
    mllt3_exons = [
        "TGCATG" * 5 + "ATG" + _clean_coding_exon(rng, 50),
        _clean_coding_exon(rng, 45),
        _clean_coding_exon(rng, 45) + "G",                    # +1 base -> phase 1 after exon 3!
        "CA" + _clean_coding_exon(rng, 60),                   # exon 4 starts phase-1 (out-of-frame with phase-0 KMT2A!)
        _clean_coding_exon(rng, 75),                          # exon 5 back in phase-0!
        _clean_coding_exon(rng, 90) + "TAA",
    ]
    place_gene("chr9", 1000, "-", "MLLT3", "NM_004529.4", mllt3_exons, [500] * 5, cds_first_exon=1, utr5_len=30)

    # 4. BCR (+ strand on chr1) & ABL1 (+ strand on chr9) & NUP214 (+ strand on chr9).
    bcr_exons = (
        ["CGATCG" * 5 + "ATG" + _clean_coding_exon(rng, 70)]
        + [_clean_coding_exon(rng, 42) for _ in range(14)]
        + [_clean_coding_exon(rng, 60) + "TGA"]
    )
    place_gene("chr1", 32000, "+", "BCR", "NM_004327.4", bcr_exons, [350] * 15, cds_first_exon=1, utr5_len=30)

    abl1_exons = [
        "ATCGCG" * 5 + "ATG" + _clean_coding_exon(rng, 55),
        _clean_coding_exon(rng, 58),                          # a2 (exon 2)
        _clean_coding_exon(rng, 85),                          # a3 (exon 3)
        _clean_coding_exon(rng, 90),
        _clean_coding_exon(rng, 80) + "TAA",
    ]
    place_gene("chr9", 12000, "+", "ABL1", "NM_005157.6", abl1_exons, [600] * 4, cds_first_exon=1, utr5_len=30)

    # 5. FIP1L1 (+ strand on chr1) & PDGFRA (+ strand on chr1) for exonic_breakpoint_zone (exon 12 1..75 + cryptic 90 bp).
    fip_exons = ["GTACGT" * 5 + "ATG" + _clean_coding_exon(rng, 65)] + [_clean_coding_exon(rng, 45) for _ in range(11)]
    place_gene("chr1", 52000, "+", "FIP1L1", "NM_030917.4", fip_exons, [300] * 11, cds_first_exon=1, utr5_len=30)

    pdgfra_exons = ["CATGCA" * 5 + "ATG" + _clean_coding_exon(rng, 50)] + [_clean_coding_exon(rng, 42) for _ in range(10)] + [
        _clean_coding_exon(rng, 45),                          # exon 12 (135 bp; zone 1..75 broken intra-exonically!)
        _clean_coding_exon(rng, 75),                          # exon 13
        _clean_coding_exon(rng, 85),                          # exon 14
        _clean_coding_exon(rng, 80) + "TGA",                  # exon 15
    ]
    place_gene("chr1", 65000, "+", "PDGFRA", "NM_006206.6", pdgfra_exons, [300] * 14, cds_first_exon=1, utr5_len=30)

    # 6. PAX5 (- strand on chr9): 9 exons matching PAX5 lengths so PAX5-PTD (e5::e2, e7::e2) & PAX5::ETV6 coexist.
    pax5_exons = [
        "GTCAGT" * 5 + "ATG" + _clean_coding_exon(rng, 80),   # e1 (273 bp)
        _clean_coding_exon(rng, 55),                          # e2 (165 bp)
        _clean_coding_exon(rng, 66),                          # e3 (198 bp)
        _clean_coding_exon(rng, 22),                          # e4 (66 bp)
        _clean_coding_exon(rng, 43),                          # e5 (129 bp) -> e2..e5 = 558 bp!
        _clean_coding_exon(rng, 58),                          # e6 (174 bp)
        _clean_coding_exon(rng, 44),                          # e7 (132 bp) -> e2..e7 = 864 bp!
        _clean_coding_exon(rng, 50),                          # e8 (150 bp)
        _clean_coding_exon(rng, 50) + "TAA",                  # e9 (153 bp)
    ]
    place_gene("chr9", 25000, "-", "PAX5", "NM_016734.3", pax5_exons, [500] * 8, cds_first_exon=1, utr5_len=30)

    # 7. ETV6 (+ strand on chr9) & MNX1 (- strand on chr9) to test BOTH normal 3'-ETV6 and dual-role 5'+3' ETV6 pool split!
    etv6_exons = [
        "TCGATC" * 5 + "ATG" + _clean_coding_exon(rng, 70),   # e1 (243 bp)
        _clean_coding_exon(rng, 55),                          # e2 (165 bp)
        _clean_coding_exon(rng, 65),                          # e3 (195 bp)
        _clean_coding_exon(rng, 65),                          # e4 (195 bp)
        _clean_coding_exon(rng, 75),                          # e5 (225 bp)
        _clean_coding_exon(rng, 85) + "TGA",                  # e6 (258 bp)
    ]
    place_gene("chr9", 40000, "+", "ETV6", "NM_001987.5", etv6_exons, [500] * 5, cds_first_exon=1, utr5_len=30)

    mnx1_exons = [
        "AGTCAG" * 5 + "ATG" + _clean_coding_exon(rng, 85),   # e1 (288 bp)
        _clean_coding_exon(rng, 65),
        _clean_coding_exon(rng, 70) + "TAA",
    ]
    place_gene("chr9", 50000, "-", "MNX1", "NM_005515.4", mnx1_exons, [500] * 2, cds_first_exon=1, utr5_len=30)

    # 8. NUP98 + paralogs HOXA9 & HOXA10 (shared conserved homeobox exon 2 downstream, divergent 55 bp upstream exon 2 leader!).
    nup98_exons = ["CTAGCT" * 5 + "ATG" + _clean_coding_exon(rng, 80)] + [_clean_coding_exon(rng, 48) for _ in range(12)]
    place_gene("chr9", 58000, "-", "NUP98", "NM_016320.5", nup98_exons, [350] * 12, cds_first_exon=1, utr5_len=30)

    shared_homeobox = _clean_coding_exon(rng, 95)
    hoxa9_exons = [
        "ATCGGT" * 5 + "ATG" + _clean_coding_exon(rng, 65),
        _clean_coding_exon(rng, 25) + shared_homeobox + "TGA",
    ]
    hoxa10_exons = [
        "GTCCTA" * 5 + "ATG" + _clean_coding_exon(rng, 65),
        _clean_coding_exon(rng, 32) + shared_homeobox + "TGA",  # 21 bp longer + distinct sequence before shared_homeobox!
    ]
    place_gene("chr9", 74000, "-", "HOXA9", "NM_152739.4", hoxa9_exons, [600], cds_first_exon=1, utr5_len=30)
    place_gene("chr9", 78000, "-", "HOXA10", "NM_018951.4", hoxa10_exons, [600], cds_first_exon=1, utr5_len=30)

    # 9. Short 5' noncoding exon-1 fusion P2RY8::CRLF2 on chrX PAR1, PLUS identical PAR1 copy on chrY:15000!
    p2ry8_exons = [
        _clean_coding_exon(rng, 38),                          # exon 1: only 114 bp noncoding 5'UTR!
        "ACGTGA" * 4 + "ATG" + _clean_coding_exon(rng, 120) + "TAA",
    ]
    crlf2_exons = [
        "GCTACA" * 4 + "ATG" + _clean_coding_exon(rng, 55),   # exon 1 contains native ATG -> utr_5prime!
        _clean_coding_exon(rng, 65),
        _clean_coding_exon(rng, 75),
        _clean_coding_exon(rng, 85) + "TGA",
    ]
    place_gene("chrX", 15000, "-", "P2RY8", "NM_178129.5", p2ry8_exons, [800], cds_first_exon=2, utr5_len=24)
    place_gene("chrX", 22000, "-", "CRLF2", "NM_022148.4", crlf2_exons, [600] * 3, cds_first_exon=1, utr5_len=24)
    # Duplicate onto chrY PAR1 (10,001..2,781,479) — must be ignored automatically as PAR copy!
    place_gene("chrY", 15000, "-", "P2RY8", "NM_178129.5_PAR_Y", p2ry8_exons, [800], cds_first_exon=2, utr5_len=24)
    place_gene("chrY", 22000, "-", "CRLF2", "NM_022148.4_PAR_Y", crlf2_exons, [600] * 3, cds_first_exon=1, utr5_len=24)

    # 10. Endogenous housekeeping controls GUSB & TBP on chrX (> 3,500 bp intron span!).
    gusb_exons = [
        "ACACGT" * 5 + "ATG" + _clean_coding_exon(rng, 85),
        _clean_coding_exon(rng, 55),
        _clean_coding_exon(rng, 85) + "TAA",
    ]
    tbp_exons = [
        "GTGTCA" * 5 + "ATG" + _clean_coding_exon(rng, 85),
        _clean_coding_exon(rng, 55),
        _clean_coding_exon(rng, 85) + "TGA",
    ]
    place_gene("chrX", 32000, "+", "GUSB", "NM_000181.4", gusb_exons, [2200, 2200], cds_first_exon=1, utr5_len=30)
    place_gene("chrX", 42000, "+", "TBP", "NM_003194.5", tbp_exons, [2100, 2100], cds_first_exon=1, utr5_len=30)

    genome_fa = folder / "genome.fa"
    with open(genome_fa, "w") as fh:
        for cname, cchars in chrom_seqs.items():
            s = "".join(cchars)
            fh.write(f">{cname}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    pysam.faidx(str(genome_fa))
    pybwa.BwaIndex.index(fasta=str(genome_fa))

    gff_path = folder / "annot.gff3"
    gff_path.write_text("\n".join(gff_lines) + "\n")

    tx_tsv = folder / "transcripts.tsv"
    tx_tsv.write_text(
        "\n".join([
            "gene\ttx_id\tchrom\tstrand\tparalog_family\tnotes",
            "KMT2A\tNM_001197104.2\tchr1\t+\t\t",
            "AFF1\tNM_001166693.2\tchr1\t+\tAFF\t",
            "MLLT3\tNM_004529.4\tchr9\t-\tMLLT\t",
            "BCR\tNM_004327.4\tchr1\t+\t\t",
            "ABL1\tNM_005157.6\tchr9\t+\tABL\t",
            "FIP1L1\tNM_030917.4\tchr1\t+\t\t",
            "PDGFRA\tNM_006206.6\tchr1\t+\tPDGFR\t",
            "PAX5\tNM_016734.3\tchr9\t-\t\t",
            "ETV6\tNM_001987.5\tchr9\t+\t\t",
            "MNX1\tNM_005515.4\tchr9\t-\t\t",
            "NUP98\tNM_016320.5\tchr9\t-\t\t",
            "HOXA9\tNM_152739.4\tchr9\t-\tHOXA\t",
            "HOXA10\tNM_018951.4\tchr9\t-\tHOXA\t",
            "P2RY8\tNM_178129.5\tchrX\t-\t\tPAR1",
            "CRLF2\tNM_022148.4\tchrX\t-\t\tPAR1",
        ]) + "\n"
    )

    fusions_tsv = folder / "fusions.tsv"
    fusions_tsv.write_text(
        "\n".join([
            "fusion_id\tgene5\ttx5\texon5\tgene3\ttx3\texon3\tjunction_class\texonic_zone3\tcryptic_insertion_max\treading_frame\tpanel_group\tclinical_tier\tpoc\tis_reciprocal\tdisease\treferences\tverification_status\tbackground_note",
            "KMT2A_AFF1\tKMT2A\tNM_001197104.2\t8,9,11\tAFF1\tNM_001166693.2\t4,5\tcanonical_exon_exon\t\t0\tin_frame\tlymphoid\t1\tyes\tno\tALL\tPMID:37279087\tverified\t",
            "KMT2A_MLLT3_inframe\tKMT2A\tNM_001197104.2\t9\tMLLT3\tNM_004529.4\t5\tcanonical_exon_exon\t\t0\tin_frame\tmyeloid\t1\tyes\tno\tAML\tPMID:37279087\tverified\t",
            "KMT2A_MLLT3_oof\tKMT2A\tNM_001197104.2\t9\tMLLT3\tNM_004529.4\t4\tcanonical_exon_exon\t\t0\tout_of_frame\tmyeloid\t2\tno\tno\tAML\tPMID:37279087\tverified\t",
            "KMT2A_PTD\tKMT2A\tNM_001197104.2\t9,10\tKMT2A\tNM_001197104.2\t2\titd_ptd\t\t0\tin_frame\tmyeloid\t1\tyes\tno\tAML\tPMID:35862780\tverified\tcircRNA_backsplicing_quantitative_only",
            "BCR_ABL1_major\tBCR\tNM_004327.4\t13,14\tABL1\tNM_005157.6\t2\tcanonical_exon_exon\t\t0\tin_frame\tboth\t1\tyes\tno\tCML/ALL\tPMID:35767897\tverified\t",
            "BCR_ABL1_minor\tBCR\tNM_004327.4\t1\tABL1\tNM_005157.6\t2\tcanonical_exon_exon\t\t0\tin_frame\tlymphoid\t1\tyes\tno\tALL\tPMID:35767897\tverified\t",
            "FIP1L1_PDGFRA\tFIP1L1\tNM_030917.4\t10,11\tPDGFRA\tNM_006206.6\t12\texonic_breakpoint_zone\t1..75\t90\tvariable_cryptic\tboth\t1\tyes\tno\tMLN-eo\tPMID:12660364\tverified\t",
            "PAX5_ETV6\tPAX5\tNM_016734.3\t4\tETV6\tNM_001987.5\t3\tcanonical_exon_exon\t\t0\tin_frame\tlymphoid\t1\tyes\tno\tB-ALL\tPMID:30643249\tverified\t",
            "PAX5_PTD\tPAX5\tNM_016734.3\t5,7\tPAX5\tNM_016734.3\t2\titd_ptd\t\t0\tin_frame\tlymphoid\t1\tyes\tno\tB-ALL\tPMID:29296788\tverified\tcircRNA_backsplicing_quantitative_only",
            "NUP98_HOXA9\tNUP98\tNM_016320.5\t12\tHOXA9\tNM_152739.4\t2\tcanonical_exon_exon\t\t0\tin_frame\tmyeloid\t1\tno\tno\tAML\tPMID:32589707\tverified\t",
            "NUP98_HOXA10\tNUP98\tNM_016320.5\t12\tHOXA10\tNM_018951.4\t2\tcanonical_exon_exon\t\t0\tin_frame\tmyeloid\t2\tno\tno\tAML\tPMID:32589707\tverified\t",
            "P2RY8_CRLF2\tP2RY8\tNM_178129.5\t1\tCRLF2\tNM_022148.4\t1\tcanonical_exon_exon\t\t0\tutr_5prime\t"
            "lymphoid\t1\tyes\tno\tPh-like ALL\tPMID:19837980\tverified\t",
        ]) + "\n"
    )

    controls_tsv = folder / "controls.tsv"
    controls_tsv.write_text(
        "\n".join([
            "control_id\tgene\ttx_id\texon_f\texon_r\texpression_level\tmin_intron_bp\tnotes",
            "GUSB_ctrl\tGUSB\tNM_000181.4\t1\t3\tmoderate\t3000\t",
            "TBP_ctrl\tTBP\tNM_003194.5\t1\t3\tlow\t3000\t",
        ]) + "\n"
    )

    return {
        "folder": folder,
        "genome": str(genome_fa),
        "gff3": str(gff_path),
        "transcripts": str(tx_tsv),
        "fusions": str(fusions_tsv),
        "controls": str(controls_tsv),
    }


def test_spliced_transcript_liftover_par_filter_and_codon_phase(rna_synthetic):
    genome = Genome(rna_synthetic["genome"])
    try:
        tx_db = load_transcript_db(rna_synthetic["gff3"], genome)
        # chrY PAR1 duplicates must be filtered out automatically so CRLF2 & P2RY8 have no false duplicate copy!
        assert "NM_022148.4_PAR_Y" not in tx_db.by_id
        assert "NM_178129.5_PAR_Y" not in tx_db.by_id

        pax5 = tx_db.resolve("NM_016734.3")
        assert pax5.strand == "-" and pax5.exon_count == 9
        # Check exon-exon boundary liftover on '-' strand transcript (PAX5 exon 2 -> exon 3 boundary).
        boundary = pax5.get_exon(2).tx_end
        blocks = pax5.tx_to_genomic_blocks(boundary - 9, boundary + 10)
        assert len(blocks) == 2
        reconstructed = "".join(
            reverse_complement(genome.fetch(c, lo, hi).upper()) for c, lo, hi in blocks
        )
        assert reconstructed == pax5.seq[boundary - 10:boundary + 10]

        # Reading-frame checks: in_frame, out_of_frame, and utr_5prime.
        kmt2a = tx_db.resolve("NM_001197104.2")
        mllt3 = tx_db.resolve("NM_004529.4")
        p2ry8 = tx_db.resolve("NM_178129.5")
        crlf2 = tx_db.resolve("NM_022148.4")
        assert check_junction_reading_frame(kmt2a, 9, mllt3, 5) == "in_frame"
        assert check_junction_reading_frame(kmt2a, 9, mllt3, 4) == "out_of_frame"
        assert check_junction_reading_frame(p2ry8, 1, crlf2, 1) == "utr_5prime"

        # Catalog validator reports 0 errors and 0 warnings on consistent catalog.
        tx_entries = load_transcript_catalog(rna_synthetic["transcripts"])
        fusions = load_fusions_catalog(rna_synthetic["fusions"])
        controls = load_controls_catalog(rna_synthetic["controls"])
        issues = validate_catalog(tx_entries, fusions, controls, tx_db)
        assert issues == []
    finally:
        genome.close()


def test_rna_end_to_end_single_tube_hubs_pax5_ptd_exonic_zone_and_verifier(rna_synthetic, tmp_path):
    out_dir = tmp_path / "rna_full"
    settings = RnaSettings(
        fusions=rna_synthetic["fusions"],
        transcripts=rna_synthetic["transcripts"],
        controls=rna_synthetic["controls"],
        gff3=rna_synthetic["gff3"],
        genome=rna_synthetic["genome"],
        bwa_index=rna_synthetic["genome"],
        panel="pan",
        pools=1,
        restarts=2,
        iterations_per_anchor=200,
        threads=1,
        output_directory=str(out_dir),
        prefix="full_rna",
    )
    res = run_rna_design(settings)
    paths = write_rna_outputs(res)

    # Zero uncovered junctions and 1 single RNA pool (`RNA_1`)!
    assert res.uncovered == []
    assert res.optimiser.num_pools == 1
    assert len(res.control_amplicons) == 2

    # Check both KMT2A-PTD and PAX5-PTD (e5::e2 and e7::e2) are covered in primary 300-700 bp window!
    primary_by_id = {ep.junction_id: ep for ep in res.expected_products if ep.product_role == "primary"}
    for expected_jid in (
        "KMT2A_PTD_e9_e2", "KMT2A_PTD_e10_e2",
        "PAX5_PTD_e5_e2", "PAX5_PTD_e7_e2",
        "PAX5_ETV6", "FIP1L1_PDGFRA_e10_e12", "P2RY8_CRLF2",
    ):
        assert expected_jid in primary_by_id
        ep = primary_by_id[expected_jid]
        assert 300 <= ep.size <= 700

    # PAX5::ETV6 (e4::e3) and PAX5-PTD (e5::e2) share PAX5's 5' forward hub primer while PAX5_PTD_R stays divergent!
    assert "circRNA_backsplicing_quantitative_only" in primary_by_id["PAX5_PTD_e5_e2"].notes

    # Zero-shared-code independent verifier must pass all 10 invariants!
    failures = verify_rna(str(out_dir / "full_rna"), rna_synthetic["gff3"], rna_synthetic["genome"], rna_synthetic["fusions"])
    assert failures == []
    assert os.path.exists(paths["qc_constructs"])
    assert os.path.exists(paths["validation_mates"])
    assert os.path.exists(paths["rt_primers"])


def test_wildtype_conflict_graph_splits_dual_role_gene_into_two_pools(rna_synthetic, tmp_path):
    """When ETV6 is simultaneously a 5' donor at exon 2 (F in exon 1/2) and a 3' acceptor at exon 3 (R in exon 3/4),
    F_ETV6 and R_ETV6 are convergent on wild-type ETV6 mRNA and MUST be separated into 2 pools automatically."""
    dual_fusions = tmp_path / "dual_etv6.tsv"
    dual_fusions.write_text(
        "\n".join([
            "fusion_id\tgene5\ttx5\texon5\tgene3\ttx3\texon3\tjunction_class\texonic_zone3\tcryptic_insertion_max\treading_frame\tpanel_group\tclinical_tier\tpoc\tis_reciprocal\tdisease\treferences\tverification_status\tbackground_note",
            "ETV6_ABL1\tETV6\tNM_001987.5\t2\tABL1\tNM_005157.6\t2\tcanonical_exon_exon\t\t0\tin_frame\tboth\t1\tyes\tno\tALL\tPMID:1\tverified\t",
            "MNX1_ETV6\tMNX1\tNM_005515.4\t1\tETV6\tNM_001987.5\t3\tcanonical_exon_exon\t\t0\tin_frame\tmyeloid\t1\tyes\tno\tAML\tPMID:2\tverified\t",
            "PAX5_PTD\tPAX5\tNM_016734.3\t5\tPAX5\tNM_016734.3\t2\titd_ptd\t\t0\tin_frame\tlymphoid\t1\tyes\tno\tALL\tPMID:29296788\tverified\tcircRNA_backsplicing_quantitative_only",
        ]) + "\n"
    )
    out_dir = tmp_path / "dual_out"
    settings = RnaSettings(
        fusions=str(dual_fusions),
        transcripts=rna_synthetic["transcripts"],
        controls=rna_synthetic["controls"],
        gff3=rna_synthetic["gff3"],
        genome=rna_synthetic["genome"],
        pools=1,  # ask for 1 pool -> Wild-Type Conflict Graph must raise to 2!
        restarts=1,
        iterations_per_anchor=120,
        threads=1,
        output_directory=str(out_dir),
        prefix="dual",
    )
    res = run_rna_design(settings)
    write_rna_outputs(res)

    assert res.optimiser.num_pools == 2
    assert any("ETV6" in reason for reason in res.pool_split_reasons)
    # Zero-shared-code verifier checks that NO pool contains a convergent wild-type ETV6 pair!
    failures = verify_rna(str(out_dir / "dual"), rna_synthetic["gff3"], rna_synthetic["genome"], str(dual_fusions))
    assert failures == []


def test_poc_subset_selection_umi_olivar_and_outer_gsp_rt(rna_synthetic, tmp_path):
    """Proof-of-Concept subset selector (`--select`), `--umi yes`, `dimer_score='olivar'`, and `outer_gsp` RT mode."""
    all_j = load_fusions_catalog(rna_synthetic["fusions"])
    s_poc = RnaSettings(select_fusions="BCR::ABL1, PAX5-PTD, KMT2A-PTD")
    picked = select_junctions(all_j, s_poc)
    assert {j.pair_label for j in picked} == {"BCR::ABL1", "PAX5-PTD", "KMT2A-PTD"}

    with pytest.raises(ValueError, match="matched no catalog entries"):
        select_junctions(all_j, RnaSettings(select_fusions="NONEXISTENT::FUSION"))

    out_dir = tmp_path / "poc_umi"
    settings = RnaSettings(
        fusions=rna_synthetic["fusions"],
        transcripts=rna_synthetic["transcripts"],
        controls=rna_synthetic["controls"],
        gff3=rna_synthetic["gff3"],
        genome=rna_synthetic["genome"],
        select_fusions="BCR::ABL1, PAX5-PTD, KMT2A-PTD",
        umi=True,
        dimer_score="olivar",
        rt_priming="outer_gsp",
        restarts=1,
        iterations_per_anchor=120,
        threads=1,
        output_directory=str(out_dir),
        prefix="poc",
    )
    res = run_rna_design(settings)
    paths = write_rna_outputs(res)
    assert res.used_default_tails is True
    assert res.optimiser.num_pools == 1
    assert len(res.qc_constructs) == 1  # Small PoC fits on a single synthetic QC minigene!
    assert any(rt.mode == "outer_gsp" for rt in res.rt_primers)

    failures = verify_rna(str(out_dir / "poc"), rna_synthetic["gff3"], rna_synthetic["genome"], rna_synthetic["fusions"])
    assert failures == []
    assert os.path.exists(paths["order"])


def test_paralog_policy_allow_declared_vs_strict_unique(rna_synthetic, tmp_path):
    """HOXA9 and HOXA10 share an identical homeobox sequence with divergent post-primer exonic leaders."""
    for policy in ("allow_declared", "strict_unique"):
        out_dir = tmp_path / f"paralog_{policy}"
        settings = RnaSettings(
            fusions=rna_synthetic["fusions"],
            transcripts=rna_synthetic["transcripts"],
            controls=rna_synthetic["controls"],
            gff3=rna_synthetic["gff3"],
            genome=rna_synthetic["genome"],
            select_fusions="NUP98::HOXA9, NUP98::HOXA10",
            include_controls=False,
            paralog_policy=policy,
            restarts=1,
            iterations_per_anchor=80,
            threads=1,
            output_directory=str(out_dir),
            prefix="hoxa",
        )
        res = run_rna_design(settings)
        hoxa9_idx = next(a.index for a in res.anchors if a.gene == "HOXA9")
        cands = res.candidates_by_anchor[hoxa9_idx]
        shared_cands = [c for c in cands if "HOXA10" in c.declared_genes]
        if policy == "allow_declared":
            assert len(shared_cands) > 0
            assert all(c.tx_offtarget_load == 0.0 for c in shared_cands)
        else:
            assert len(shared_cands) == 0


def test_variant_avoidance_across_spliced_exons(rna_synthetic, tmp_path):
    """Tier-0 primers must avoid common variants projected from genomic coordinates onto "-" strand mRNA."""
    vcf_txt = tmp_path / "vars.vcf"
    # Place a high-AF variant inside PAX5 exon 5 on chr9 so any primer overlapping that base is rejected at Tier 0.
    genome = Genome(rna_synthetic["genome"])
    try:
        tx_db = load_transcript_db(
            rna_synthetic["gff3"], genome, wanted_accessions=["NM_016734.3"], include_all_for_transcriptome=False
        )
        pax5 = tx_db.resolve("NM_016734.3")
        ex4 = pax5.get_exon(4)
        mid_g = (ex4.g_start + ex4.g_end) // 2
        ref_base = genome.fetch("chr9", mid_g, mid_g).upper()
        alt_base = "A" if ref_base != "A" else "G"
    finally:
        genome.close()

    vcf_txt.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr9\t{mid_g}\t.\t{ref_base}\t{alt_base}\t.\tPASS\tAF=0.25\n"
    )
    vcf_gz = str(tmp_path / "vars.vcf.gz")
    pysam.tabix_compress(str(vcf_txt), vcf_gz, force=True)
    pysam.tabix_index(vcf_gz, preset="vcf", force=True)

    out_dir = tmp_path / "var_out"
    settings = RnaSettings(
        fusions=rna_synthetic["fusions"],
        transcripts=rna_synthetic["transcripts"],
        controls=rna_synthetic["controls"],
        gff3=rna_synthetic["gff3"],
        genome=rna_synthetic["genome"],
        variants=vcf_gz,
        select_fusions="PAX5-PTD",
        include_controls=False,
        restarts=1,
        iterations_per_anchor=80,
        threads=1,
        output_directory=str(out_dir),
        prefix="var_pax5",
    )
    res = run_rna_design(settings)
    write_rna_outputs(res)
    for idx in res.optimiser.active_anchors:
        chosen = res.optimiser.chosen_candidate(idx)
        if chosen.cand.tier == 0:
            assert chosen.cand.max_variant_frequency == 0.0
            for chrom, g_lo, g_hi in chosen.genomic_blocks:
                if chrom == "chr9":
                    assert not (g_lo <= mid_g <= g_hi)
