"""Tests for the unified single-command pipeline (`nano-pcr design --mode dna|rna|both`)."""
from __future__ import annotations

import csv
import random

import pysam
import pytest

from nano_pcr.__main__ import main as nano_pcr_main
from nano_pcr.core.seq import reverse_complement
from tests.test_rna import _clean_coding_exon
from tools.verify_rna_design import verify_rna


@pytest.fixture(scope="module")
def unified_fixture(tmp_path_factory):
    pybwa = pytest.importorskip("pybwa")
    folder = tmp_path_factory.mktemp("unified_poc")
    rng = random.Random(77)

    # 35 kb chromosome holding 2 non-overlapping DNA hotspots AND spliced PAX5 + BCR + ABL1 + GUSB genes.
    bg = []
    while len(bg) < 45_000:
        b = rng.choice("ACGT")
        if len(bg) >= 3 and bg[-1] == b and bg[-2] == b and bg[-3] == b:
            continue
        bg.append(b)

    gff = ["##gff-version 3"]

    def put_gene(start_pos: int, strand: str, gene: str, tx_id: str, exons: list[str], gap: int = 500):
        ordered = list(enumerate(exons, 1)) if strand == "+" else list(reversed(list(enumerate(exons, 1))))
        cur = start_pos
        spans = {}
        for ex_num, seq in ordered:
            gseq = seq if strand == "+" else reverse_complement(seq)
            bg[cur - 1:cur - 1 + len(gseq)] = list(gseq)
            spans[ex_num] = (cur, cur + len(gseq) - 1)
            cur += len(gseq) + gap
        lo = min(s for s, _ in spans.values())
        hi = max(e for _, e in spans.values())
        gff.append(f"chr1\tRefSeq\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\tID=rna-{tx_id};Name={tx_id};gene={gene}")
        for num in range(1, len(exons) + 1):
            s, e = spans[num]
            gff.append(f"chr1\tRefSeq\texon\t{s}\t{e}\t.\t{strand}\t.\tParent=rna-{tx_id};transcript_id={tx_id};gene={gene}")
            gff.append(f"chr1\tRefSeq\tCDS\t{s}\t{e}\t.\t{strand}\t0\tParent=rna-{tx_id};transcript_id={tx_id};gene={gene}")

    put_gene(6000, "+", "BCR", "NM_004327.4", [_clean_coding_exon(rng, 70) for _ in range(3)])
    put_gene(12000, "+", "ABL1", "NM_005157.6", [_clean_coding_exon(rng, 70) for _ in range(3)])
    # PAX5 on '-' strand: e1..e6 so PAX5-PTD (e5::e2) works cleanly!
    put_gene(
        18000, "-", "PAX5", "NM_016734.3",
        [
            _clean_coding_exon(rng, 80),
            _clean_coding_exon(rng, 55),
            _clean_coding_exon(rng, 66),
            _clean_coding_exon(rng, 22),
            _clean_coding_exon(rng, 43),
            _clean_coding_exon(rng, 65),
        ],
    )
    # Intron-spanning GUSB control (introns 2,000 + 2,000 = 4,000 bp >= 3,000 bp).
    put_gene(28000, "+", "GUSB", "NM_000181.4", [_clean_coding_exon(rng, 80) for _ in range(3)], gap=2000)

    fa = folder / "genome.fa"
    seq_str = "".join(bg)
    with open(fa, "w") as fh:
        fh.write(">chr1\n")
        for i in range(0, len(seq_str), 80):
            fh.write(seq_str[i:i + 80] + "\n")
    pysam.faidx(str(fa))
    pybwa.BwaIndex.index(fasta=str(fa))

    # Two well-separated DNA mutation hotspots -> fits in 1 single DNA pool (`DNA_1`)!
    bed = folder / "dna_targets.bed"
    bed.write_text("chr1\t1500\t1540\tNPM1|exon11\nchr1\t3800\t3850\tFLT3|TKD\n")

    gff_path = folder / "annot.gff3"
    gff_path.write_text("\n".join(gff) + "\n")

    tx_tsv = folder / "transcripts.tsv"
    tx_tsv.write_text(
        "gene\ttx_id\tchrom\tstrand\tparalog_family\tnotes\n"
        "BCR\tNM_004327.4\tchr1\t+\t\t\n"
        "ABL1\tNM_005157.6\tchr1\t+\t\t\n"
        "PAX5\tNM_016734.3\tchr1\t-\t\t\n"
    )
    fusions_tsv = folder / "fusions.tsv"
    fusions_tsv.write_text(
        "fusion_id\tgene5\ttx5\texon5\tgene3\ttx3\texon3\tjunction_class\texonic_zone3\tcryptic_insertion_max\treading_frame\tpanel_group\tclinical_tier\tpoc\tis_reciprocal\tdisease\treferences\tverification_status\tbackground_note\n"
        "BCR_ABL1\tBCR\tNM_004327.4\t2\tABL1\tNM_005157.6\t2\tcanonical_exon_exon\t\t0\tin_frame\tboth\t1\tyes\tno\tCML/ALL\tPMID:1\tverified\t\n"
        "PAX5_PTD\tPAX5\tNM_016734.3\t5\tPAX5\tNM_016734.3\t2\titd_ptd\t\t0\tin_frame\tlymphoid\t1\tyes\tno\tB-ALL\tPMID:29296788\tverified\tcircRNA_backsplicing_quantitative_only\n"
    )
    ctrl_tsv = folder / "controls.tsv"
    ctrl_tsv.write_text(
        "control_id\tgene\ttx_id\texon_f\texon_r\texpression_level\tmin_intron_bp\tnotes\n"
        "GUSB_ctrl\tGUSB\tNM_000181.4\t1\t3\tmoderate\t3000\t\n"
    )

    return {
        "genome": str(fa),
        "targets": str(bed),
        "gff3": str(gff_path),
        "transcripts": str(tx_tsv),
        "fusions": str(fusions_tsv),
        "controls": str(ctrl_tsv),
    }


def test_unified_combined_dna_and_rna_single_pipeline_run(unified_fixture, tmp_path):
    """One unified `nano-pcr design` invocation builds 1 DNA pool + 1 RNA pool (including PAX5-PTD),
    unified order sheet, unified FASTA, and passes both independent verifiers!"""
    out_dir = tmp_path / "combined_poc"
    ini = tmp_path / "unified.ini"
    ini.write_text(
        f"""\
[pipeline]
mode = both

[input]
genome = {unified_fixture["genome"]}
targets = {unified_fixture["targets"]}
gff3 = {unified_fixture["gff3"]}
fusions = {unified_fixture["fusions"]}
transcripts = {unified_fixture["transcripts"]}
controls = {unified_fixture["controls"]}

[selection]
select_fusions = BCR::ABL1, PAX5-PTD

[umi]
umi = no

[pools]
dna_pools = 1
rna_pools = 1

[optimisation]
restarts = 1

[output]
output_directory = {out_dir}
prefix = poc_heme
"""
    )

    rc = nano_pcr_main(["design", str(ini)])
    assert rc == 0

    combined_order = out_dir / "poc_heme.combined_order.tsv"
    combined_report = out_dir / "poc_heme.combined_report.txt"
    combined_fasta = out_dir / "poc_heme.combined_expected_products.fa"
    assert combined_order.exists()
    assert combined_report.exists()
    assert combined_fasta.exists()

    with open(combined_order) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    pools = {r["pool"] for r in rows}
    # 1 DNA pool (`DNA_1`) + 1 RNA pool (`RNA_1`)!
    assert pools == {"DNA_1", "RNA_1"}

    # Verify both DNA and RNA outputs with their zero-shared-code verifiers!
    assert nano_pcr_main([
        "dna", "verify", str(out_dir / "poc_heme_dna"), unified_fixture["targets"], unified_fixture["genome"]
    ]) == 0
    assert nano_pcr_main([
        "rna", "verify", str(out_dir / "poc_heme_rna"), unified_fixture["gff3"], unified_fixture["genome"],
        "--fusions", unified_fixture["fusions"],
    ]) == 0
    assert verify_rna(
        str(out_dir / "poc_heme_rna"), unified_fixture["gff3"], unified_fixture["genome"], unified_fixture["fusions"]
    ) == []


def test_unified_cli_subcommands_and_modes(unified_fixture, tmp_path, capsys):
    assert nano_pcr_main(["example-settings", "--mode", "both"]) == 0
    captured = capsys.readouterr().out
    assert "[pipeline]" in captured and "dna_pools = 1" in captured and "rna_pools = 1" in captured

    assert nano_pcr_main(["list-fusions", "--fusions", unified_fixture["fusions"], "--select", "PAX5-PTD"]) == 0
    ls_out = capsys.readouterr().out
    assert "PAX5_PTD" in ls_out and "BCR_ABL1" not in ls_out

    assert nano_pcr_main([
        "validate-fusions",
        "--fusions", unified_fixture["fusions"],
        "--transcripts", unified_fixture["transcripts"],
        "--controls", unified_fixture["controls"],
        "--gff3", unified_fixture["gff3"],
        "--genome", unified_fixture["genome"],
    ]) == 0
