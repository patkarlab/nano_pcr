"""Settings for a genomic DNA design run, with defaults, read from a plain-text settings file."""
from __future__ import annotations

import configparser
import os
from dataclasses import dataclass, field, fields
from typing import Dict, List

from ..core.oligo import (
    DEFAULT_UMI_PATTERN,
    DEFAULT_UMI_TAIL_FORWARD,
    DEFAULT_UMI_TAIL_REVERSE,
    IUPAC_LETTERS,
)

MAX_TILING = 10


@dataclass
class Settings:
    # [input]
    targets: str = ""
    genome: str = ""
    variants: str = ""
    variant_frequency_fields: str = "AF_grpmax, AF_sas, AF"
    fixed_primers: str = ""
    ignore_regions: str = ""
    # [selection]
    select_dna: str = ""
    # [amplicon]
    amplicon_size: int = 600
    size_tolerance: float = 0.10
    target_padding: int = 0
    primer_margin: int = 15
    join_distance: int = 200
    min_flank: int = 50
    tile_min_flank: int = 70
    tile_overlap: int = 10
    remove_redundant: bool = True   # leave out amplicons whose target bases lie often enough in other amplicons
    # [tiling]
    tiling: int = 1
    tiling_rules: Dict[str, int] = field(default_factory=dict)   # name pattern -> fold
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
    candidates_per_side: int = 20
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
    bwa_index: str = ""
    seed_length: int = 12
    max_seed_mismatches: int = 1
    max_mismatches: int = 3
    max_hits: int = 200
    max_offtarget_load: float = 0.6
    offtarget_penalty: float = 5.0
    max_product_size: int = 3000
    threads: int = 2
    # [pools]
    pools: int = 2
    # [optimisation]
    seed: int = 1
    restarts: int = 3
    iterations_per_amplicon: int = 600
    dimer_score: str = "formula"
    kmer_min: int = 4
    kmer_max: int = 8
    weight_dimer: float = 1.0
    weight_primer: float = 1.0
    weight_product: float = 3.0
    flag_dimer_dg: float = -8.0
    report_dimer_dg: float = -5.0
    polish_rounds: int = 2
    # [output]
    output_directory: str = "panel_output"
    prefix: str = "panel"
    # [groups] (filled from the settings file: group name -> list of name patterns)
    groups: Dict[str, List[str]] = field(default_factory=dict)

    @property
    def amplicon_min(self) -> int:
        return int(round(self.amplicon_size * (1.0 - self.size_tolerance)))

    @property
    def amplicon_max(self) -> int:
        return int(round(self.amplicon_size * (1.0 + self.size_tolerance)))

    # The room kept for primers grows with the amplicon size, so that long amplicons, whose primers
    # lie in introns among repeats, have somewhere to put them. At 600 bases these equal the settings.
    @property
    def flank_single(self) -> int:
        """Smallest room on each side of a target that is covered by one amplicon."""
        return max(self.min_flank, int(round(0.08 * self.amplicon_size)))

    @property
    def flank_tile(self) -> int:
        """Smallest room on each side of one amplicon of a tiled target."""
        return max(self.tile_min_flank, int(round(0.10 * self.amplicon_size)))

    @property
    def single_capacity(self) -> int:
        """Longest stretch that one amplicon is asked to cover."""
        return self.amplicon_max - 2 * self.flank_single

    @property
    def core_max(self) -> int:
        """Longest stretch that one amplicon of a tiled target is asked to cover."""
        return self.amplicon_max - 2 * self.flank_tile

    @property
    def merge_capacity(self) -> int:
        """Neighbouring targets are covered by one amplicon if together they are no longer than this."""
        return self.amplicon_max - 2 * max(75, int(round(0.12 * self.amplicon_size)))

    @property
    def product_limit(self) -> int:
        """Longest unintended product that is looked for."""
        return max(self.max_product_size, 2 * self.amplicon_max)

    @property
    def head_forward(self) -> str:
        """Everything that precedes the target-specific part of a forward primer."""
        return (self.tail_forward + (self.umi_forward if self.umi else "")).upper()

    @property
    def head_reverse(self) -> str:
        """Everything that precedes the target-specific part of a reverse primer."""
        return (self.tail_reverse + (self.umi_reverse if self.umi else "")).upper()

    def apply_umi_defaults(self) -> bool:
        """With identifiers switched on and no tails given, use the default universal tails. True if it did."""
        if self.umi and not self.tail_forward and not self.tail_reverse:
            self.tail_forward, self.tail_reverse = DEFAULT_UMI_TAIL_FORWARD, DEFAULT_UMI_TAIL_REVERSE
            return True
        return False

    def validate(self) -> None:
        problems = []
        if not self.targets:
            problems.append("no target coordinate file given ([input] targets)")
        if not self.genome:
            problems.append("no reference genome given ([input] genome)")
        if self.length_min < 15 or self.length_max > 36 or self.length_min > self.length_max:
            problems.append("primer length range must lie within 15 to 36 bases")
        if not self.tm_min <= self.tm_opt <= self.tm_max:
            problems.append("melting temperatures must satisfy tm_min <= tm_opt <= tm_max")
        if not 300 <= self.amplicon_size <= 6000:
            problems.append("amplicon_size must lie between 300 and 6000 bases (the tool is meant for 500 to 5000)")
        if not 0.02 <= self.size_tolerance <= 0.5:
            problems.append("size_tolerance must lie between 0.02 and 0.5")
        if self.amplicon_min <= 2 * self.length_max + 2 * self.primer_margin:
            problems.append("amplicon size is too small for the primer length and margin")
        folds = [self.tiling] + list(self.tiling_rules.values())
        if any(not 1 <= fold <= MAX_TILING for fold in folds):
            problems.append(f"tiling must be a whole number from 1 to {MAX_TILING}")
        for name in ("tail_forward", "tail_reverse", "umi_forward", "umi_reverse"):
            if set(getattr(self, name).upper()) - IUPAC_LETTERS:
                problems.append(f"{name} may contain only the letters {''.join(sorted(IUPAC_LETTERS))}")
        if self.umi and not (self.umi_forward and self.umi_reverse):
            problems.append("with umi = yes, umi_forward and umi_reverse may not be empty")
        if self.pools < 1:
            problems.append("the number of pools must be at least 1")
        if self.dimer_score not in ("olivar", "formula"):
            problems.append("dimer_score must be 'olivar' or 'formula'")
        if not 4 <= self.kmer_min <= self.kmer_max <= 12:
            problems.append("kmer_min and kmer_max must satisfy 4 <= kmer_min <= kmer_max <= 12")
        if problems:
            raise ValueError("Problems with the settings:\n  - " + "\n  - ".join(problems))


# Section of the settings file in which each key is expected.
SECTIONS = {
    "input": ["targets", "genome", "variants", "variant_frequency_fields", "fixed_primers", "ignore_regions"],
    "selection": ["select_dna"],
    "amplicon": ["amplicon_size", "size_tolerance", "target_padding", "primer_margin", "join_distance",
                 "min_flank", "tile_min_flank", "tile_overlap", "remove_redundant"],
    "umi": ["umi", "umi_forward", "umi_reverse"],
    "primer": ["length_min", "length_max", "tm_min", "tm_opt", "tm_max", "gc_min", "gc_max", "max_homopolymer",
               "max_dinucleotide_repeats", "max_end_gc", "max_hairpin_tm", "max_self_dimer_tm",
               "max_pair_tm_difference", "candidates_per_side", "min_candidates_per_side", "avoid_lowercase",
               "tail_forward", "tail_reverse"],
    "conditions": ["monovalent_mm", "divalent_mm", "dntp_mm", "primer_nm"],
    "variants": ["max_variant_frequency", "three_prime_window", "pass_variants_only"],
    "specificity": ["bwa_index", "seed_length", "max_seed_mismatches", "max_mismatches", "max_hits",
                    "max_offtarget_load", "offtarget_penalty", "max_product_size", "threads"],
    "pools": ["pools"],
    "optimisation": ["seed", "restarts", "iterations_per_amplicon", "dimer_score", "kmer_min", "kmer_max", "weight_dimer",
                     "weight_primer", "weight_product", "flag_dimer_dg", "report_dimer_dg", "polish_rounds"],
    "output": ["output_directory", "prefix"],
}
PATH_KEYS = {"targets", "genome", "variants", "fixed_primers", "ignore_regions", "bwa_index", "output_directory"}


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


def load_settings(path: str) -> Settings:
    """Read a settings file. Relative paths are taken relative to the folder holding the file."""
    parser = configparser.ConfigParser(interpolation=None)
    parser.optionxform = str  # keep the case of keys, needed for name patterns in [groups]
    with open(path) as handle:
        parser.read_file(handle)
    settings = Settings()
    kinds = {f.name: type(getattr(settings, f.name)) for f in fields(Settings)}
    base = os.path.dirname(os.path.abspath(path))
    for section in parser.sections():
        if section == "groups":
            for group, patterns in parser.items(section):
                settings.groups[group] = [p.strip() for p in patterns.split(",") if p.strip()]
            continue
        if section == "tiling":
            for pattern, text in parser.items(section):
                try:
                    fold = int(text.strip().lower().rstrip("x"))
                except ValueError:
                    raise ValueError(f"[tiling] {pattern} = {text} in {path}: the fold must be a whole number") from None
                if pattern == "default":
                    settings.tiling = fold
                else:
                    settings.tiling_rules[pattern] = fold
            continue
        if section not in SECTIONS:
            raise ValueError(f"Unknown section [{section}] in {path}. Known sections: "
                             + ", ".join(list(SECTIONS) + ["tiling", "groups"]))
        for key, text in parser.items(section):
            if key not in SECTIONS[section]:
                raise ValueError(f"Unknown key '{key}' in section [{section}] of {path}. "
                                 f"Known keys: {', '.join(SECTIONS[section])}")
            value = _convert(key, text, kinds[key])
            if key in PATH_KEYS and value and not os.path.isabs(value):
                value = os.path.normpath(os.path.join(base, value))
            elif key == "select_dna" and isinstance(value, str) and value.startswith("@"):
                rel = value[1:]
                if not os.path.isabs(rel):
                    value = "@" + os.path.normpath(os.path.join(base, rel))
            setattr(settings, key, value)
    return settings


def describe(settings: Settings) -> str:
    """One line per setting, for the run log and the report."""
    lines = []
    for section, keys in SECTIONS.items():
        lines.append(f"[{section}]")
        for key in keys:
            lines.append(f"{key} = {getattr(settings, key)}")
    lines.append("[tiling]")
    lines.append(f"default = {settings.tiling}")
    for pattern, fold in settings.tiling_rules.items():
        lines.append(f"{pattern} = {fold}")
    if settings.groups:
        lines.append("[groups]")
        for group, patterns in settings.groups.items():
            lines.append(f"{group} = {', '.join(patterns)}")
    return "\n".join(lines)
