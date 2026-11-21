"""Unit tests for shared nano_pcr.core utilities."""
from __future__ import annotations

import pysam
import pytest

from nano_pcr.core.bwa_search import is_alt_or_fix_contig
from nano_pcr.core.dimer import (
    KmerProfile,
    OlivarBurden,
    OlivarProfile,
    PoolBurden,
    olivar_loss_direct,
    pool_loss_direct,
)
from nano_pcr.core.gnomad import fetch_variants
from nano_pcr.core.oligo import examined, full_oligo
from nano_pcr.core.primer_qc import PrimerEvaluator
from nano_pcr.core.seq import has_g_quadruplex, reverse_complement
from nano_pcr.core.thermo import Thermo
from nano_pcr.core.variants import VariantLookup
from nano_pcr.dna.config import Settings


def test_full_iupac_reverse_complement():
    # V (A/C/G) <-> B (T/G/C); R (A/G) <-> Y (T/C); M (A/C) <-> K (G/T); S and W are self-complementary.
    assert reverse_complement("ACGTRYMKWSBDHVN") == "NBDHVSWMKRYACGT"
    assert reverse_complement("acgtrymkwsbdhvn") == "nbdhvswmkryacgt"
    assert reverse_complement("TTTVVVVTTT") == "AAABBBBAAA"


def test_umi_dimer_direct_recalculation_matches_running_burden():
    s_umi = Settings(targets="unused", genome="unused", umi=True)
    s_umi.apply_umi_defaults()
    o1 = full_oligo("F", "TCAGACAGTCTCGCTACTATGGC", s_umi)
    o2 = full_oligo("R", "GAGGCCGATATTAATCCGGTGTTTT", s_umi)
    pb = PoolBurden()
    pb.add(KmerProfile(o1, 4, 8))
    pb.add(KmerProfile(o2, 4, 8))
    assert pool_loss_direct([o1, o2], 4, 8) == pytest.approx(pb.loss, rel=1e-12)

    s_umi_n = Settings(
        targets="unused",
        genome="unused",
        umi=True,
        umi_forward="TTTNNNNNNNNTTT",
        umi_reverse="TTTNNNNNNNNTTT",
    )
    s_umi_n.apply_umi_defaults()
    n1 = full_oligo("F", "TCAGACAGTCTCGCTACTATGGC", s_umi_n)
    n2 = full_oligo("R", "GAGGCCGATATTAATCCGGTGTTTT", s_umi_n)
    ob = OlivarBurden()
    ob.add(OlivarProfile(n1))
    ob.add(OlivarProfile(n2))
    assert olivar_loss_direct([n1, n2]) == pytest.approx(ob.loss, rel=1e-12)


def test_plain_tail_snapback_hairpin_and_tail_dg_consistency():
    settings = Settings(
        targets="unused",
        genome="unused",
        tail_forward="GTATCGTGTAGAGACTGCGTAGG",
        tail_reverse="AGTGATCGAGTCAGTGCGAGTG",
    )
    thermo = Thermo(settings)
    evaluator = PrimerEvaluator(settings, thermo)
    # 19-bp primer whose 3' end (CTACAC) folds onto GTGTAG in the 5' half of tail_forward (hairpin Tm ~48.0 C > 47 C).
    snapback = "AATGCTAGCTGATCTACAC"
    assert thermo.hairpin_tm(snapback) <= settings.max_hairpin_tm
    assert examined("F", snapback, settings) == settings.tail_forward + snapback
    assert evaluator.evaluate(0, "chr1", "F", snapback, 100, 118, thermo.tm(snapback), 0, []) is None

    # Clean primer: candidate.tail_dg matches end_stability against shared tails on examined().
    clean = "AAGGTGAAGCTCTGAGACTCACAT"
    cand = evaluator.evaluate(0, "chr1", "F", clean, 100, 123, thermo.tm(clean), 0, [])
    assert cand is not None
    expected_dg = min(
        thermo.end_stability(examined("F", clean, settings), seg)[0]
        for seg in (settings.tail_forward, settings.tail_reverse)
    )
    assert cand.tail_dg == pytest.approx(expected_dg, abs=1e-6)


def test_g_quadruplex_detection_and_tier_filtering():
    g4_primer = "GGGATGGGATGGGATGGGAC"
    assert has_g_quadruplex(g4_primer)
    assert not has_g_quadruplex("GGATGGGATGGGATGGAC")
    settings = Settings(targets="unused", genome="unused", tm_min=55.0, tm_opt=62.0, tm_max=72.0, gc_max=0.75)
    thermo = Thermo(settings)
    evaluator = PrimerEvaluator(settings, thermo)
    tm = thermo.tm(g4_primer)
    assert evaluator.evaluate(0, "chr1", "F", g4_primer, 100, 119, tm, 0, []) is None
    tier1 = evaluator.evaluate(0, "chr1", "F", g4_primer, 100, 119, tm, 1, [])
    assert tier1 is not None and "G-quadruplex motif in primer" in tier1.notes


def test_variant_lookup_pass_filter_and_multiallelic_sum(tmp_path):
    vcf = tmp_path / "split.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1000\t.\tA\tC\t.\tAS_VQSR\tAF=0.25\n"
        "chr1\t1050\t.\tG\tA\t.\tPASS\tAF=0.006\n"
        "chr1\t1050\t.\tG\tT\t.\tPASS\tAF=0.006\n"
    )
    gz = str(vcf) + ".gz"
    pysam.tabix_compress(str(vcf), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)

    strict_pass = Settings(targets="unused", genome="unused", variants=gz)
    lookup = VariantLookup(strict_pass)
    found = lookup.fetch("chr1", 990, 1060)
    lookup.close()
    assert len(found) == 1
    assert found[0][0] == 1050 and found[0][2] == pytest.approx(0.012)

    all_filters = Settings(targets="unused", genome="unused", variants=gz, pass_variants_only=False)
    lookup_all = VariantLookup(all_filters)
    found_all = lookup_all.fetch("chr1", 990, 1060)
    lookup_all.close()
    assert [row[0] for row in found_all] == [1000, 1050]


def test_fetch_variants_deduplicates_spanning_deletions(tmp_path):
    src_vcf = tmp_path / "gnomad.chr1.vcf"
    src_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t2495\t.\tACGTACGTACGT\tA\t.\tPASS\tAF=0.05\n"
        "chr1\t2500\t.\tC\tT\t.\tPASS\tAF=0.05\n"
    )
    pysam.tabix_compress(str(src_vcf), str(src_vcf) + ".bgz", force=True)
    pysam.tabix_index(str(src_vcf) + ".bgz", preset="vcf", force=True)
    bed = tmp_path / "targets.bed"
    bed.write_text("chr1\t1990\t2000\tT1\nchr1\t3002\t3010\tT2\n")
    out_gz = str(tmp_path / "out.vcf.gz")
    kept = fetch_variants(str(bed), out_gz, flank=500, url_template=str(tmp_path / "gnomad.{chrom}.vcf.bgz"))
    assert kept == 2
    tbx = pysam.TabixFile(out_gz, encoding="utf-8")
    records = list(tbx.fetch("chr1"))
    headers = list(tbx.header)
    tbx.close()
    assert len(records) == 2
    assert any(h.startswith("##nano_pcr_region=chr1:1491-2500") for h in headers)


def test_alt_or_fix_contig_recognition():
    assert is_alt_or_fix_contig("chr11_KI270832v1_alt")
    assert is_alt_or_fix_contig("chr19_KN196484v1_fix")
    assert not is_alt_or_fix_contig("chr11")
    assert not is_alt_or_fix_contig("chrUn_KI270742v1")
