"""Settings for an RNA fusion-transcript panel design run."""
from __future__ import annotations

import configparser
import os
from dataclasses import dataclass, fields
from typing import Set

from ..core.oligo import (
    DEFAULT_UMI_PATTERN,
    DEFAULT_UMI_TAIL_FORWARD,
    DEFAULT_UMI_TAIL_REVERSE,
    IUPAC_LETTERS,
)

PANEL_PRESETS = ("pan", "myeloid", "lymphoid", "poc")
RT_MODES = ("random_hexamer", "pooled_3p_reverse", "outer_gsp")
PARALOG_POLICIES = ("allow_declared", "strict_unique")


@dataclass
class RnaSettings:
    # [input]
    fusions: str = ""                 # empty -> bundled curated fusions.tsv
    transcripts: str = ""             # empty -> bundled curated transcripts.tsv
    controls: str = ""                # empty -> bundled curated controls.tsv
    gff3: str = ""                    # RefSeq/GENCODE GFF3 or GTF annotation (plain or .gz)
    genome: str = ""                  # indexed reference genome FASTA
    transcriptome_fasta: str = ""     # optional pre-built spliced transcriptome FASTA
    variants: str = ""                # optional bgzip+tabix gnomAD VCF
    variant_frequency_fields: str = "AF_grpmax, AF_sas, AF"
    fixed_primers: str = ""
    ignore_regions: str = ""
    # [selection]
    panel: str = "pan"                # pan | myeloid | lymphoid | poc
    select_fusions: str = ""          # optional comma-separated fusion IDs, GENE5::GENE3, PAX5-PTD, KMT2A::*, or @file
    max_clinical_tier: int = 3        # 1 = WHO/ICC defining, 2 = recurrent clinical, 3 = rare verified partners
    include_controls: bool = True
    include_ptd: bool = True
    include_out_of_frame: bool = True
    include_reciprocal: bool = False
    # [product]
    amplicon_size: int = 500
    amplicon_min: int = 300
    amplicon_max: int = 700
    secondary_min: int = 150
    secondary_max: int = 1200
    junction_margin: int = 25         # min internal exonic bases between primer 3' end and junction on each side
    anchor_zone_width: int = 90
    # [rt]
    rt_priming: str = "random_hexamer"
    rt_downstream_margin: int = 45
    # [controls]
    min_control_intron: int = 3000
    # [umi]
    umi: bool = False
    umi_forward: str = DEFAULT_UMI_PATTERN
    umi_reverse: str = DEFAULT_UMI_PATTERN
    # [primer]
    length_min: int = 18
    length_max: int = 30
    tm_min: float = 60.0
    tm_opt: float = 61.5
    tm_max: float = 63.0
    gc_min: float = 0.30
    gc_max: float = 0.65
    max_homopolymer: int = 4
    max_dinucleotide_repeats: int = 4
    max_end_gc: int = 4
    max_hairpin_tm: float = 47.0
    max_self_dimer_tm: float = 47.0
    max_pair_tm_difference: float = 3.0
    candidates_per_side: int = 25
    min_candidates_per_side: int = 4
    avoid_lowercase: bool = True
    tail_forward: str = ""
    tail_reverse: str = ""
    # [conditions]
    monovalent_mm: float = 50.0
    divalent_mm: float = 1.5
    dntp_mm: float = 0.6
    primer_nm: float = 50.0
    # [variants]
    max_variant_frequency: float = 0.01
    three_prime_window: int = 8
    pass_variants_only: bool = True
    # [specificity]
    bwa_index: str = ""               # genomic BWA index prefix (optional)
    transcriptome_bwa_index: str = "" # transcriptome BWA index prefix (optional; built automatically if pybwa present)
    check_transcriptome: bool = True
    paralog_policy: str = "allow_declared"
    min_paralog_insert_diff: int = 10
    transcript_product_limit: int = 4000
    gdna_product_limit: int = 3000
    max_product_size: int = 4000
    seed_length: int = 12
    max_seed_mismatches: int = 1
    max_mismatches: int = 3
    max_hits: int = 200
    max_offtarget_load: float = 0.6
    offtarget_penalty: float = 5.0
    threads: int = 2
    # [pools]
    pools: int = 1                    # default 1 RNA tube; automatically raised if hard wild-type conflict requires >1
    # [optimisation]
    seed: int = 1
    restarts: int = 3
    iterations_per_anchor: int = 600
    dimer_score: str = "formula"
    kmer_min: int = 4
    kmer_max: int = 8
    weight_dimer: float = 1.0
    weight_primer: float = 1.0
    weight_product: float = 3.0
    flag_dimer_dg: float = -8.0
    report_dimer_dg: float = -5.0
    polish_rounds: int = 2
    # [qc]
    emit_qc_constructs: bool = True
    emit_validation_mates: bool = True
    max_primers_per_construct: int = 16
    # [output]
    output_directory: str = "rna_panel_output"
    prefix: str = "rna_panel"

    @property
    def product_limit(self) -> int:
        return max(self.max_product_size, self.transcript_product_limit, self.gdna_product_limit, 2 * self.amplicon_max)

    @property
    def head_forward(self) -> str:
        return (self.tail_forward + (self.umi_forward if self.umi else "")).upper()

    @property
    def head_reverse(self) -> str:
        return (self.tail_reverse + (self.umi_reverse if self.umi else "")).upper()

    def apply_umi_defaults(self) -> bool:
        if self.umi and not self.tail_forward and not self.tail_reverse:
            self.tail_forward, self.tail_reverse = DEFAULT_UMI_TAIL_FORWARD, DEFAULT_UMI_TAIL_REVERSE
            return True
        return False

    def validate(self) -> None:
        problems = []
        if not self.genome:
            problems.append("no reference genome given ([input] genome)")
        if not self.gff3:
            problems.append("no transcript annotation GFF3/GTF given ([input] gff3)")
        if self.panel not in PANEL_PRESETS:
            problems.append(f"panel must be one of {', '.join(PANEL_PRESETS)}")
        if not 1 <= self.max_clinical_tier <= 3:
            problems.append("max_clinical_tier must be 1, 2, or 3")
        if self.length_min < 15 or self.length_max > 36 or self.length_min > self.length_max:
            problems.append("primer length range must lie within 15 to 36 bases")
        if not self.tm_min <= self.tm_opt <= self.tm_max:
            problems.append("melting temperatures must satisfy tm_min <= tm_opt <= tm_max")
        if not (120 <= self.amplicon_min <= self.amplicon_size <= self.amplicon_max <= 4000):
            problems.append("product window must satisfy 120 <= amplicon_min <= amplicon_size <= amplicon_max <= 4000")
        if self.amplicon_min <= 2 * self.length_max + 2 * self.junction_margin:
            problems.append("amplicon_min is too small for primer length and junction_margin")
        if self.rt_priming not in RT_MODES:
            problems.append(f"rt_priming must be one of {', '.join(RT_MODES)}")
        if self.paralog_policy not in PARALOG_POLICIES:
            problems.append(f"paralog_policy must be one of {', '.join(PARALOG_POLICIES)}")
        for name in ("tail_forward", "tail_reverse", "umi_forward", "umi_reverse"):
            if set(getattr(self, name).upper()) - IUPAC_LETTERS:
                problems.append(f"{name} may contain only the letters {''.join(sorted(IUPAC_LETTERS))}")
        if self.umi and not (self.umi_forward and self.umi_reverse):
            problems.append("with umi = yes, umi_forward and umi_reverse may not be empty")
        if self.pools < 1:
            problems.append("pools must be at least 1")
        if self.dimer_score not in ("olivar", "formula"):
            problems.append("dimer_score must be 'olivar' or 'formula'")
        if not 4 <= self.kmer_min <= self.kmer_max <= 12:
            problems.append("kmer_min and kmer_max must satisfy 4 <= kmer_min <= kmer_max <= 12")
        if self.min_control_intron < 100:
            problems.append("min_control_intron must be at least 100 bases")
        if problems:
            raise ValueError("Problems with the RNA settings:\n  - " + "\n  - ".join(problems))


RNA_SECTIONS = {
    "input": [
        "fusions", "transcripts", "controls", "gff3", "genome", "transcriptome_fasta",
        "variants", "variant_frequency_fields", "fixed_primers", "ignore_regions",
    ],
    "selection": [
        "panel", "select_fusions", "max_clinical_tier",
        "include_controls", "include_ptd", "include_out_of_frame", "include_reciprocal",
    ],
    "product": [
        "amplicon_size", "amplicon_min", "amplicon_max",
        "secondary_min", "secondary_max", "junction_margin", "anchor_zone_width",
    ],
    "rt": ["rt_priming", "rt_downstream_margin"],
    "controls": ["min_control_intron"],
    "umi": ["umi", "umi_forward", "umi_reverse"],
    "primer": [
        "length_min", "length_max", "tm_min", "tm_opt", "tm_max", "gc_min", "gc_max",
        "max_homopolymer", "max_dinucleotide_repeats", "max_end_gc", "max_hairpin_tm",
        "max_self_dimer_tm", "max_pair_tm_difference", "candidates_per_side",
        "min_candidates_per_side", "avoid_lowercase", "tail_forward", "tail_reverse",
    ],
    "conditions": ["monovalent_mm", "divalent_mm", "dntp_mm", "primer_nm"],
    "variants": ["max_variant_frequency", "three_prime_window", "pass_variants_only"],
    "specificity": [
        "bwa_index", "transcriptome_bwa_index", "check_transcriptome", "paralog_policy",
        "min_paralog_insert_diff", "transcript_product_limit", "gdna_product_limit",
        "max_product_size", "seed_length", "max_seed_mismatches", "max_mismatches",
        "max_hits", "max_offtarget_load", "offtarget_penalty", "threads",
    ],
    "pools": ["pools"],
    "optimisation": [
        "seed", "restarts", "iterations_per_anchor", "dimer_score", "kmer_min", "kmer_max",
        "weight_dimer", "weight_primer", "weight_product", "flag_dimer_dg", "report_dimer_dg", "polish_rounds",
    ],
    "qc": ["emit_qc_constructs", "emit_validation_mates", "max_primers_per_construct"],
    "output": ["output_directory", "prefix"],
}

RNA_PATH_KEYS: Set[str] = {
    "fusions", "transcripts", "controls", "gff3", "genome", "transcriptome_fasta",
    "variants", "fixed_primers", "ignore_regions", "bwa_index", "transcriptome_bwa_index", "output_directory",
}


def _convert(name: str, text: str, kind: type):
    text = text.strip()
    if kind is bool:
        if text.lower() in ("1", "true", "yes", "on"):
            return True
        if text.lower() in ("0", "false", "no", "off"):
            return False
        raise ValueError(f"'{name}' must be yes or no, not '{text}'")
    if kind is int:
        return int(text)
    if kind is float:
        return float(text)
    return text


def load_rna_settings(path: str, ignore_unknown_sections: bool = False) -> RnaSettings:
    """Read an RNA settings INI file. Relative paths resolve relative to the file's directory."""
    parser = configparser.ConfigParser(interpolation=None)
    parser.optionxform = str
    with open(path) as handle:
        parser.read_file(handle)
    settings = RnaSettings()
    kinds = {f.name: type(getattr(settings, f.name)) for f in fields(RnaSettings)}
    base = os.path.dirname(os.path.abspath(path))
    for section in parser.sections():
        if section not in RNA_SECTIONS:
            if ignore_unknown_sections:
                continue
            raise ValueError(
                f"Unknown section [{section}] in {path}. Known RNA sections: {', '.join(RNA_SECTIONS)}"
            )
        for key, text in parser.items(section):
            if key not in RNA_SECTIONS[section]:
                if ignore_unknown_sections:
                    continue
                raise ValueError(
                    f"Unknown key '{key}' in section [{section}] of {path}. "
                    f"Known keys: {', '.join(RNA_SECTIONS[section])}"
                )
            value = _convert(key, text, kinds[key])
            if key in RNA_PATH_KEYS and value and not os.path.isabs(value):
                value = os.path.normpath(os.path.join(base, value))
            elif key == "select_fusions" and isinstance(value, str) and value.startswith("@"):
                list_path = value[1:].strip()
                if not os.path.isabs(list_path):
                    list_path = os.path.normpath(os.path.join(base, list_path))
                value = "@" + list_path
            setattr(settings, key, value)
    return settings


def describe_rna(settings: RnaSettings) -> str:
    lines = []
    for section, keys in RNA_SECTIONS.items():
        lines.append(f"[{section}]")
        for key in keys:
            lines.append(f"{key} = {getattr(settings, key)}")
    return "\n".join(lines)
