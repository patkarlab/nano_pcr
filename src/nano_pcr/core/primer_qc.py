"""Single-primer quality tiers, limits, and candidate scoring shared by DNA and RNA modules."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, List, Optional

from .oligo import examined, shared_segments
from .seq import (
    gc_fraction,
    has_g_quadruplex,
    longest_dinucleotide_repeat,
    longest_homopolymer,
    lowercase_fraction,
)
from .thermo import Thermo

NUMBER_OF_TIERS = 3


@dataclass
class Candidate:
    cid: int
    unit: int
    side: str             # "F" for the forward primer, "R" for the reverse primer
    seq: str              # 5' to 3', upper case, without any tail
    chrom: str
    start: int            # first coordinate base covered by the primer
    end: int              # last coordinate base covered by the primer
    tm: float
    gc: float
    hairpin_tm: float
    self_dimer_tm: float
    tier: int
    penalty: float
    max_variant_frequency: float = 0.0
    lowercase: float = 0.0
    offtarget_load: float = 0.0
    offtarget_sites: int = 0
    too_many_hits: bool = False
    tail_dg: float = 0.0  # free energy of the 3' end against the universal tails, 0 without tails
    notes: List[str] = field(default_factory=list)

    @property
    def three_prime(self) -> int:
        return self.end if self.side == "F" else self.start


@dataclass
class TierLimits:
    tm_min: float
    tm_max: float
    gc_min: float
    gc_max: float
    homopolymer: int
    dinucleotide: int
    end_gc: int
    hairpin_tm: float
    self_dimer_tm: float
    length_min: int
    variants: str          # "none", "outside_window" or "any"
    lowercase: str         # "none", "outside_window" or "any"


def tier_limits(settings: Any, tier: int) -> TierLimits:
    """Design limits for a tier. Tier 0 is strict; tiers 1 and 2 are used only where tier 0 gives too few primers."""
    lowercase = "none" if settings.avoid_lowercase else "any"
    if tier == 0:
        return TierLimits(settings.tm_min, settings.tm_max, settings.gc_min, settings.gc_max,
                          settings.max_homopolymer, settings.max_dinucleotide_repeats, settings.max_end_gc,
                          settings.max_hairpin_tm, settings.max_self_dimer_tm, settings.length_min,
                          "none", lowercase)
    if tier == 1:
        return TierLimits(settings.tm_min - 1.0, settings.tm_max + 1.5, max(0.0, settings.gc_min - 0.08),
                          min(1.0, settings.gc_max + 0.10), settings.max_homopolymer + 1,
                          settings.max_dinucleotide_repeats + 1, 5, settings.max_hairpin_tm + 8.0,
                          settings.max_self_dimer_tm + 8.0, settings.length_min,
                          "outside_window", "outside_window" if settings.avoid_lowercase else "any")
    return TierLimits(settings.tm_min - 2.0, settings.tm_max + 5.0, 0.15, 0.85, settings.max_homopolymer + 2,
                      settings.max_dinucleotide_repeats + 2, 5, settings.max_hairpin_tm + 15.0,
                      settings.max_self_dimer_tm + 15.0, max(16, settings.length_min - 2), "any", "any")


class PrimerEvaluator:
    """Evaluates single candidate primers against tier limits, variants, secondary structure, and tails."""

    def __init__(self, settings: Any, thermo: Thermo):
        self.settings = settings
        self.thermo = thermo
        self.limits = [tier_limits(settings, tier) for tier in range(NUMBER_OF_TIERS)]
        self.next_id = 0
        # Fixed parts of tails and identifiers. Every primer of one direction carries them, so a 3' end that
        # pairs with one of them pairs with half of the pool. The limit is therefore stricter than for the
        # interaction of two single primers, and loosens by one kilocalorie per mole with each set of limits.
        self.shared = list(shared_segments(settings).values())
        self.tail_limits = [settings.flag_dimer_dg + 1.0 - tier for tier in range(NUMBER_OF_TIERS)]

    def evaluate(self, unit_index: int, chrom: str, side: str, raw: str, start: int, end: int, tm: float,
                 tier: int, unit_variants) -> Optional[Candidate]:
        """Apply the filters of one tier to one primer. Return a candidate, or None if it fails."""
        limits = self.limits[tier]
        settings = self.settings
        seq = raw.upper()
        gc = gc_fraction(seq)
        if not limits.gc_min <= gc <= limits.gc_max:
            return None
        if longest_homopolymer(seq) > limits.homopolymer:
            return None
        if longest_dinucleotide_repeat(seq) > limits.dinucleotide:
            return None
        if sum(1 for base in seq[-5:] if base in "GC") > limits.end_gc:
            return None
        notes: List[str] = []
        g4_penalty = 0.0
        if has_g_quadruplex(seq):
            if tier == 0:
                return None
            g4_penalty = 15.0
            notes.append("G-quadruplex motif in primer")
        window = settings.three_prime_window
        # Soft-masked repeats: the 3' part of the primer is at the end of `raw` (already in primer orientation).
        lower = lowercase_fraction(raw)
        if lower > 0:
            if limits.lowercase == "none":
                return None
            if limits.lowercase == "outside_window" and any(base.islower() for base in raw[-10:]):
                return None
        # Common variants under the primer.
        worst = 0.0
        variant_penalty = 0.0
        three_prime_lo, three_prime_hi = (end - window + 1, end) if side == "F" else (start, start + window - 1)
        terminal_lo, terminal_hi = (end - 1, end) if side == "F" else (start, start + 1)
        terminal_variant = False
        for var_start, var_end, frequency in unit_variants:
            if var_end < start or var_start > end:
                continue
            in_window = not (var_end < three_prime_lo or var_start > three_prime_hi)
            in_terminal = not (var_end < terminal_lo or var_start > terminal_hi)
            if limits.variants == "none":
                return None
            if limits.variants == "outside_window" and (in_window or frequency >= 5 * settings.max_variant_frequency):
                return None
            worst = max(worst, frequency)
            variant_penalty += 50.0 * frequency * (3.0 if in_window else 1.0)
            if in_terminal:
                terminal_variant = True
                variant_penalty += 25.0
        if terminal_variant:
            notes.append("variant at 3' end of primer")
        examined_seq = examined(side, seq, settings)
        hairpin = self.thermo.hairpin_tm(seq)
        if examined_seq != seq:
            hairpin = max(hairpin, self.thermo.hairpin_tm(examined_seq))
        if hairpin > limits.hairpin_tm:
            return None
        self_dimer = self.thermo.self_dimer_tm(seq)
        if self_dimer > limits.self_dimer_tm:
            return None
        tail_dg = 0.0
        if self.shared:
            tail_dg = min(self.thermo.end_stability_once(examined_seq, segment) for segment in self.shared)
            if tail_dg <= self.tail_limits[tier]:
                return None
        penalty = (abs(tm - settings.tm_opt)
                   + 20.0 * max(0.0, 0.40 - gc, gc - 0.60)
                   + 0.05 * max(0.0, hairpin - 35.0) + 0.05 * max(0.0, self_dimer - 35.0)
                   + 3.0 * max(0.0, -4.5 - tail_dg)
                   + 10.0 * tier + variant_penalty + g4_penalty + 2.0 * lower)
        candidate = Candidate(self.next_id, unit_index, side, seq, chrom, start, end, tm, gc, hairpin,
                              self_dimer, tier, penalty, worst, lower, tail_dg=tail_dg, notes=notes)
        self.next_id += 1
        return candidate
