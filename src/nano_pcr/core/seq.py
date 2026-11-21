"""Small sequence helpers used across the package."""
from __future__ import annotations

import re

_COMPLEMENT = str.maketrans(
    "ACGTRYMKWSBDHVNacgtrymkwsbdhvn",
    "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn",
)
_G4_MOTIF = re.compile(r"G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}[ACGT]{1,7}G{3,}")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence (including IUPAC ambiguity codes)."""
    return seq.translate(_COMPLEMENT)[::-1]


def gc_fraction(seq: str) -> float:
    """Fraction of bases that are G or C."""
    if not seq:
        return 0.0
    upper = seq.upper()
    return (upper.count("G") + upper.count("C")) / len(upper)


def longest_homopolymer(seq: str) -> int:
    """Length of the longest run of a single base."""
    best = run = 0
    previous = ""
    for base in seq.upper():
        run = run + 1 if base == previous else 1
        previous = base
        if run > best:
            best = run
    return best


def longest_dinucleotide_repeat(seq: str) -> int:
    """Largest number of consecutive copies of a two-base unit, for example 4 for ACACACAC."""
    upper = seq.upper()
    best = 0
    for offset in range(len(upper) - 1):
        unit = upper[offset:offset + 2]
        if unit[0] == unit[1]:
            continue
        count = 1
        position = offset + 2
        while upper[position:position + 2] == unit:
            count += 1
            position += 2
        if count > best:
            best = count
    return best


def lowercase_fraction(seq: str) -> float:
    """Fraction of bases written in lower case (soft-masked repeats in most reference files)."""
    if not seq:
        return 0.0
    return sum(1 for base in seq if base.islower()) / len(seq)


def is_plain_dna(seq: str) -> bool:
    """True when the sequence contains only A, C, G and T."""
    return bool(seq) and set(seq.upper()) <= set("ACGT")


def has_g_quadruplex(seq: str) -> bool:
    """True when the sequence contains four runs of at least three Gs separated by 1 to 7 bases."""
    return bool(_G4_MOTIF.search(seq.upper()))
