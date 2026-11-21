"""End-to-end regression tests for Part 1 DNA review findings (A1–A9, B1, B4–B6)."""
from __future__ import annotations

import random
import subprocess
import sys

import pysam
import pytest

from nano_pcr.core.seq import reverse_complement
from nano_pcr.dna.config import Settings
from nano_pcr.dna.genome import Genome
from nano_pcr.dna.outputs import write_outputs
from nano_pcr.dna.pipeline import run_design
from nano_pcr.dna.targets import plan, read_targets


def _base_genome(tmp_path, length: int = 80000, seed: int = 99):
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(length))
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + seq + "\n")
    pysam.faidx(str(fa))
    return str(fa), seq


def test_a1_intronic_variant_flank_gap_between_merged_targets_emits_warning(tmp_path):
    fa, _seq = _base_genome(tmp_path)
    bed = tmp_path / "vf.bed"
    bed.write_text("chr1\t10000\t10020\tG1|e1\nchr1\t14200\t14220\tG1|e2\nchr1\t14380\t17400\tG1|e3\n")
    vcf = tmp_path / "vf.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##panelprimer_flank=1800\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10010\t.\tA\tC\t.\tPASS\tAF=0.002\n"
    )
    gz = str(vcf) + ".gz"
    pysam.tabix_compress(str(vcf), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    settings = Settings(
        targets=str(bed),
        genome=fa,
        variants=gz,
        amplicon_size=5000,
        output_directory=str(tmp_path / "out"),
        prefix="vf",
        restarts=1,
        iterations_per_amplicon=50,
    )
    result = run_design(settings)
    assert any("--flank" in note and "intronic gaps" in note for note in result.notes)


def test_a3_single_primer_inverted_repeat_product_is_listed_in_products_and_report(tmp_path):
    pybwa = pytest.importorskip("pybwa")
    _fa, base_seq = _base_genome(tmp_path, length=20000)
    seq_ir = list(base_seq)
    for i in range(4400, 4985):
        seq_ir[i] = "N"
    primer = "TCAGACAGTCTCGCTACTATGGC"
    seq_ir[4720:4743] = list(primer)
    primer_1mm = ("A" if primer[0] != "A" else "G") + primer[1:]
    seq_ir[5120:5143] = list(reverse_complement(primer_1mm))
    fa_ir = str(tmp_path / "ir.fa")
    with open(fa_ir, "w") as handle:
        handle.write(">chr1\n" + "".join(seq_ir) + "\n")
    pysam.faidx(fa_ir)
    pybwa.BwaIndex.index(fasta=fa_ir)
    bed = tmp_path / "ir.bed"
    bed.write_text("chr1\t5000\t5020\tGENEIR\n")
    settings = Settings(
        targets=str(bed),
        genome=fa_ir,
        bwa_index=fa_ir,
        output_directory=str(tmp_path / "out_ir"),
        prefix="ir",
        restarts=1,
        iterations_per_amplicon=50,
        threads=1,
    )
    result = run_design(settings)
    paths = write_outputs(result)
    rows = [line.split("\t") for line in open(paths["products"]).read().strip().splitlines()[1:]]
    assert any(r[1] == "GENEIR_1_F" and r[2] == "GENEIR_1_F" and r[7] == "off-target" for r in rows)
    report = open(paths["report"]).read()
    assert "Predicted off-target products between primers sharing a pool: 0." not in report


def test_a4_failed_target_in_named_group_is_not_masked_by_another_group(tmp_path):
    _fa, base_seq = _base_genome(tmp_path, length=20000)
    seq_gr = list(base_seq)
    for i in range(5385, 5900):
        seq_gr[i] = "N"
    fa_gr = str(tmp_path / "gr.fa")
    with open(fa_gr, "w") as handle:
        handle.write(">chr1\n" + "".join(seq_gr) + "\n")
    pysam.faidx(fa_gr)
    bed = tmp_path / "gr.bed"
    bed.write_text("chr1\t5000\t5020\tSPEC|t1\nchr1\t5350\t5370\tSPEC|t2\nchr1\t5000\t5020\tMAIN|t1\n")
    settings = Settings(
        targets=str(bed),
        genome=fa_gr,
        groups={"special": ["SPEC*"]},
        pools=1,
        output_directory=str(tmp_path / "out_gr"),
        prefix="gr",
        restarts=1,
        iterations_per_amplicon=50,
    )
    result = run_design(settings)
    paths = write_outputs(result)
    assert len(result.failed) == 1
    cov_lines = {
        line.split("\t")[0]: line.split("\t")
        for line in open(paths["coverage"]).read().strip().splitlines()[1:]
    }
    assert cov_lines["MAIN|t1"][6] == "100.0"
    assert cov_lines["SPEC|t1"][6] == "0.0"
    assert cov_lines["SPEC|t1"][9] == "0"
    assert "SPEC|t1" in open(paths["report"]).read()


def test_a5_unavoidable_shared_primer_is_explicitly_marked_in_amplicons_and_report(tmp_path):
    _fa, base_seq = _base_genome(tmp_path, length=30000)
    seq_sp = list(base_seq)
    for i in range(9800, 13760):
        seq_sp[i] = "N"
    seq_sp[11950:11970] = list("ACGTTGCAACGTTAGCATCG")
    fa_sp = str(tmp_path / "sp.fa")
    with open(fa_sp, "w") as handle:
        handle.write(">chr1\n" + "".join(seq_sp) + "\n")
    pysam.faidx(fa_sp)
    bed = tmp_path / "sp.bed"
    bed.write_text("chr1\t12000\t12020\tGENEA|first\nchr1\t13760\t13780\tGENEA|second\n")
    settings = Settings(
        targets=str(bed),
        genome=fa_sp,
        amplicon_size=2000,
        remove_redundant=False,
        output_directory=str(tmp_path / "out_sp"),
        prefix="sp",
        restarts=1,
        iterations_per_amplicon=50,
    )
    result = run_design(settings)
    paths = write_outputs(result)
    amp_text = open(paths["amplicons"]).read()
    report_text = open(paths["report"]).read()
    assert "shares the same primer with another amplicon" in amp_text
    assert "Amplicons sharing or overlapping a primer with another amplicon: GENEA_1, GENEA_2." in report_text


def test_a6_relaxed_pair_tm_difference_is_marked(tmp_path):
    bg = ("GGGGGGGAAAAAAA" * 800)[:10000]
    seq_tm = list(bg)
    seq_tm[4720:4740] = list("TCAGACAGTCTCGCTACTAT")
    seq_tm[5300:5320] = list(reverse_complement("CCGTAGCTGATCGCCGCATG"))
    fa_tm = str(tmp_path / "tm.fa")
    with open(fa_tm, "w") as handle:
        handle.write(">chr1\n" + "".join(seq_tm) + "\n")
    pysam.faidx(fa_tm)
    bed = tmp_path / "tm.bed"
    bed.write_text("chr1\t5000\t5020\tGENETM\n")
    settings = Settings(
        targets=str(bed),
        genome=fa_tm,
        length_min=20,
        length_max=20,
        tm_min=54.0,
        tm_opt=60.0,
        tm_max=66.0,
        max_pair_tm_difference=1.5,
        output_directory=str(tmp_path / "out_tm"),
        prefix="tm",
        restarts=1,
        iterations_per_amplicon=50,
    )
    result = run_design(settings)
    paths = write_outputs(result)
    amp_row = open(paths["amplicons"]).read().splitlines()[1].split("\t")
    assert "pair melting temperature difference outside limit" in amp_row[15]
    assert "Amplicons with primer melting temperature difference above limit: GENETM_1." in open(paths["report"]).read()


def test_a7_subtelomeric_dense_tiling_converges_with_full_fold_coverage(tmp_path):
    fa, _seq = _base_genome(tmp_path, length=40000)
    bed = tmp_path / "p.bed"
    bed.write_text("chr1\t3485\t3885\tT4|tiling=3\nchr1\t8864\t8884\tT2|tiling=1\nchr1\t19302\t19402\tT1|tiling=1\n")
    settings = Settings(targets=str(bed), genome=fa, amplicon_size=5000)
    genome = Genome(fa)
    targets = read_targets(str(bed), genome, settings)
    units, pools = plan(targets, genome, settings)
    assert pools >= 3
    assert all(u.left_lo <= u.left_hi and u.right_lo <= u.right_hi for u in units)
    for target in targets:
        for base in range(target.start, target.end + 1):
            depth = sum(1 for u in units if u.chrom == target.chrom and u.core_start <= base <= u.core_end)
            assert depth >= target.fold


def test_a8_no_idle_amplicon_when_remove_redundant_is_disabled(tmp_path):
    _fa, base_seq = _base_genome(tmp_path, length=20000)
    seq_id = list(base_seq)
    seq_id[10838:10980] = list(("GGGGGGGAAAAAAA" * 15)[:142])
    fa_id = str(tmp_path / "id.fa")
    with open(fa_id, "w") as handle:
        handle.write(">chr1\n" + "".join(seq_id) + "\n")
    pysam.faidx(fa_id)
    bed = tmp_path / "idle.bed"
    bed.write_text("chr1\t10000\t10010\tG|t1\nchr1\t10820\t11200\tG|t2\n")
    settings = Settings(
        targets=str(bed),
        genome=fa_id,
        amplicon_size=600,
        join_distance=850,
        remove_redundant=False,
        output_directory=str(tmp_path / "out_id"),
        prefix="id",
        restarts=1,
        iterations_per_amplicon=50,
    )
    result = run_design(settings)
    write_outputs(result)
    check_run = subprocess.run(
        [sys.executable, "-m", "nano_pcr", "dna", "verify", str(tmp_path / "out_id" / "id"), str(bed), fa_id],
        capture_output=True,
        text=True,
    )
    assert check_run.returncode == 0, check_run.stdout + check_run.stderr
    assert "Problems found: 0" in check_run.stdout


def test_b1_alt_contigs_and_excluded_par_duplicates_do_not_penalise_primary_primers(tmp_path):
    pybwa = pytest.importorskip("pybwa")
    rng = random.Random(77)
    chr_x = "".join(rng.choice("ACGT") for _ in range(15000))
    # Identical copy on an _alt contig AND on chrY inside a declared PAR exclusion interval.
    fa = str(tmp_path / "par_alt.fa")
    with open(fa, "w") as handle:
        handle.write(f">chrX\n{chr_x}\n>chrX_KI270800v1_alt\n{chr_x}\n>chrY\n{chr_x}\n")
    pysam.faidx(fa)
    pybwa.BwaIndex.index(fasta=fa)
    excl = tmp_path / "excl.bed"
    excl.write_text("chrY\t0\t15000\tpar_copy\n")
    bed = tmp_path / "par_target.bed"
    bed.write_text("chrX\t6000\t6050\tCRLF2|par1\n")
    settings = Settings(
        targets=str(bed),
        genome=fa,
        bwa_index=fa,
        ignore_regions=str(excl),
        output_directory=str(tmp_path / "out_par"),
        prefix="par",
        restarts=1,
        iterations_per_amplicon=50,
        threads=1,
    )
    result = run_design(settings)
    write_outputs(result)
    pair = result.pairs[0][result.optimiser.choice[0]]
    assert result.candidates[pair.forward].offtarget_load == 0.0
    assert result.candidates[pair.reverse].offtarget_load == 0.0
    check_run = subprocess.run(
        [sys.executable, "-m", "nano_pcr", "dna", "verify", str(tmp_path / "out_par" / "par"), str(bed), fa],
        capture_output=True,
        text=True,
    )
    assert check_run.returncode == 0, check_run.stdout + check_run.stderr


def test_b4_crowded_amplicon_splits_even_when_pools_asked_is_one(tmp_path):
    rng = random.Random(41)
    chrom = [rng.choice("ACGT") for _ in range(20000)]
    for i in range(4840, 4985):
        chrom[i] = rng.choice("GC")
    fa = str(tmp_path / "crowded1.fa")
    with open(fa, "w") as handle:
        handle.write(">chrC\n" + "".join(chrom) + "\n")
    pysam.faidx(fa)
    bed = tmp_path / "crowded1.bed"
    bed.write_text("chrC\t5000\t5500\tGENEC|long_exon\n")
    settings = Settings(
        targets=str(bed),
        genome=fa,
        pools=1,
        output_directory=str(tmp_path / "out_c1"),
        prefix="c1",
        restarts=1,
        iterations_per_amplicon=100,
        threads=1,
    )
    result = run_design(settings)
    assert not result.failed
    assert len(result.designed) == 2
    assert settings.pools == 2
    assert any("one amplicon more" in n for n in result.notes)
