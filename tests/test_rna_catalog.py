"""Automated integrity tests for the bundled haematopathology fusion & PTD catalog."""
from __future__ import annotations

import os

from nano_pcr.__main__ import main as nano_pcr_main
from nano_pcr.rna.catalog import (
    _read_tsv,
    default_data_path,
    load_controls_catalog,
    load_fusions_catalog,
    load_transcript_catalog,
    select_junctions,
)
from nano_pcr.rna.config import RnaSettings


def test_bundled_catalog_files_exist_and_cross_reference_cleanly():
    tx_cat = load_transcript_catalog()
    fusions = load_fusions_catalog()
    controls = load_controls_catalog()

    assert len(tx_cat) >= 140
    assert len(fusions) >= 350
    assert len(controls) == 2

    # Every 5' and 3' transcript in fusions.tsv and controls.tsv must exist in transcripts.tsv.
    for j in fusions:
        assert j.tx5 in tx_cat, f"{j.junction_id} missing tx5 {j.tx5}"
        assert j.tx3 in tx_cat, f"{j.junction_id} missing tx3 {j.tx3}"
        assert j.tx_id_check if hasattr(j, "tx_id_check") else True
        assert tx_cat[j.tx5].gene == j.gene5
        assert tx_cat[j.tx3].gene == j.gene3
        assert j.references, f"{j.junction_id} missing publication reference"
        if j.junction_class == "itd_ptd":
            assert j.tx5 == j.tx3
            assert j.exon5 > j.exon3
            assert "circRNA" in j.background_note

    for ctrl in controls:
        assert ctrl.tx_id in tx_cat
        assert ctrl.min_intron_bp >= 3000

    # Verify PAX5-PTD, KMT2A-PTD, FIP1L1::PDGFRA, NARASIMHA fusions, and PoC preset!
    pair_labels = {j.pair_label for j in fusions}
    for required in (
        "PAX5-PTD", "KMT2A-PTD", "BCR::ABL1", "FIP1L1::PDGFRA", "KMT2A::AFF1",
        "KMT2A::MTMR2", "KMT2A::USP2", "TCF3::ONECUT3", "ETV6::DNM2", "PAG1::PDGFRA",
        "NUP98::NSD1", "P2RY8::CRLF2", "STIL::TAL1", "UBTF::ATXN7L3",
    ):
        assert required in pair_labels, f"Missing expected clinical entity {required}"

    poc_set = select_junctions(fusions, RnaSettings(panel="poc"))
    poc_labels = {j.pair_label for j in poc_set}
    assert "PAX5-PTD" in poc_labels and "KMT2A-PTD" in poc_labels and "BCR::ABL1" in poc_labels

    # Quarantine and unsupported-mechanism audit tables must also be present and well-formed.
    unverified_path = default_data_path("unverified_partners.tsv")
    unsupported_path = default_data_path("unsupported_mechanisms.tsv")
    assert os.path.exists(unverified_path)
    assert os.path.exists(unsupported_path)
    assert len(_read_tsv(unverified_path)) >= 5
    unsupported_rows = _read_tsv(unsupported_path)
    assert any("IGH::CRLF2" in r["gene_or_lesion"] for r in unsupported_rows)
    assert any("UBTF-TD" in r["gene_or_lesion"] for r in unsupported_rows)


def test_bundled_list_fusions_cli_without_explicit_path(capsys):
    assert nano_pcr_main(["list-fusions", "--select", "PAX5-PTD,KMT2A-PTD,FIP1L1::PDGFRA"]) == 0
    out = capsys.readouterr().out
    assert "PAX5_PTD_e5_e2" in out
    assert "PAX5_PTD_e7_e2" in out
    assert "KMT2A_PTD_e2_e9_e2" in out
    assert "FIP1L1_PDGFRA_e11_e12" in out


def test_focussed_51gene_dna_panel_catalog_and_select_dna_subset(capsys):
    import configparser

    from nano_pcr.dna.catalog import default_dna_data_path, load_dna_panel_catalog
    from nano_pcr.dna.config import Settings as DnaSettings
    from nano_pcr.dna.targets import plan as plan_dna_units
    from nano_pcr.dna.targets import read_targets

    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    ini_path = os.path.join(repo_root, "examples", "poc_combined", "poc_settings.ini")
    bed_path = os.path.join(repo_root, "examples", "poc_combined", "dna_poc_targets.bed")
    bundled_bed = default_dna_data_path("focussed_dna_panel.hg38.bed")

    dna_cat = load_dna_panel_catalog()
    assert len(dna_cat) == 51
    assert os.path.exists(bundled_bed)

    cfg = configparser.ConfigParser()
    cfg.read(ini_path)
    assert int(cfg.get("amplicon", "amplicon_size")) == 3000

    class _GRCh38StubGenome:
        lengths = {
            "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
            "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
            "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
            "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
            "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
            "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
        }
        order = {name: rank for rank, name in enumerate(lengths)}
        path = "GRCh38_stub"

        def resolve(self, chrom: str) -> str:
            return chrom

    genome = _GRCh38StubGenome()

    # 1. Full 51-gene Focused DNA Panel plans into 260 amplicons across 2 pools at 3,000 bp.
    full_settings = DnaSettings(amplicon_size=3000, pools=1)
    full_targets = read_targets(bed_path, genome, full_settings)
    full_units, full_pools = plan_dna_units(full_targets, genome, full_settings)
    genes = {t.name.split("|", 1)[0] for t in full_targets}
    assert len(genes) == 51
    assert len(full_targets) == 467
    assert full_pools == 2
    assert len(full_units) == 260

    # 2. Subsetting via select_dna without editing the BED file plans non-tiled subsets into 1 single pool.
    sub_settings = DnaSettings(
        amplicon_size=3000,
        pools=1,
        select_dna="NPM1, CEBPA, UBTF, CALR, CSF3R, PAX5, JAK1, JAK3, SRSF2, IDH1, IDH2",
    )
    sub_targets = read_targets(bundled_bed, genome, sub_settings)
    sub_units, sub_pools = plan_dna_units(sub_targets, genome, sub_settings)
    assert {t.name.split("|", 1)[0] for t in sub_targets} == {
        "NPM1", "CEBPA", "UBTF", "CALR", "CSF3R", "PAX5", "JAK1", "JAK3", "SRSF2", "IDH1", "IDH2"
    }
    assert sub_pools == 1
    assert len(sub_units) == 14

    # 3. CLI list-dna-genes works out of the box.
    assert nano_pcr_main(["list-dna-genes", "--select", "UBTF,UBA1,CHEK2,ZEB2,NT5C2,JAK*"]) == 0
    out = capsys.readouterr().out
    for g in ("UBTF", "UBA1", "CHEK2", "ZEB2", "NT5C2", "JAK1", "JAK2", "JAK3"):
        assert g in out

    # 4. Initial 29-gene DNA-only setup (examples/dna_initial_29genes) plans into 127 amplicons across 2 pools.
    from nano_pcr.unified import _load_dna_from_unified_ini

    dna29_ini = os.path.join(repo_root, "examples", "dna_initial_29genes", "dna_29genes_settings.ini")
    dna29_settings = _load_dna_from_unified_ini(dna29_ini)
    assert dna29_settings.amplicon_size == 3000
    assert not dna29_settings.umi
    assert dna29_settings.tail_forward == "" and dna29_settings.tail_reverse == ""
    dna29_targets = read_targets(dna29_settings.targets, genome, dna29_settings)
    dna29_units, dna29_pools = plan_dna_units(dna29_targets, genome, dna29_settings)
    assert len({t.name.split("|", 1)[0] for t in dna29_targets}) == 29
    assert len(dna29_targets) == 237
    assert dna29_pools == 2
    assert len(dna29_units) == 127



