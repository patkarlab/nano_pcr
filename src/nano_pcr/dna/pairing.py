"""Candidate primers for each unit, and the pairs that give an amplicon of the wanted size."""
from __future__ import annotations

import bisect
from dataclasses import dataclass
from typing import List, Optional, Tuple

from ..core.primer_qc import NUMBER_OF_TIERS, Candidate, PrimerEvaluator, TierLimits, tier_limits
from ..core.seq import is_plain_dna, reverse_complement
from ..core.thermo import Thermo
from .config import Settings
from .genome import Genome
from .targets import Unit

__all__ = [
    "Candidate",
    "CandidateBuilder",
    "MAX_PAIRS_PER_UNIT",
    "MAX_POSITIONS",
    "MIN_PAIR_OPTIONS",
    "NUMBER_OF_TIERS",
    "Pair",
    "SIZE_STEPS",
    "TierLimits",
    "choose_pairs",
    "pairs_in_window",
    "tier_limits",
]

MAX_PAIRS_PER_UNIT = 200
MIN_PAIR_OPTIONS = 12     # fewer alternative pairs than this leave the optimiser too little room
MAX_POSITIONS = 800       # 3' end positions examined on one side of an amplicon; wider zones are sampled evenly
# Size windows tried in turn, as fractions of the amplicon size; None stands for the window in the
# settings and "any" for no limit. A wider window is used only when nothing fits a narrower one.
SIZE_STEPS = (None, 0.20, 0.35, 0.60, "any")


@dataclass
class Pair:
    forward: int          # candidate identifiers
    reverse: int
    size: int
    penalty: float
    size_relaxed: bool = False
    tm_relaxed: bool = False


class CandidateBuilder:
    def __init__(self, settings: Settings, genome: Genome, thermo: Thermo, variants=None):
        self.settings = settings
        self.genome = genome
        self.thermo = thermo
        self.variants = variants
        self.evaluator = PrimerEvaluator(settings, thermo)
        self.limits = self.evaluator.limits

    def _evaluate(self, unit: Unit, side: str, raw: str, start: int, end: int, tm: float,
                  tier: int, unit_variants) -> Optional[Candidate]:
        return self.evaluator.evaluate(unit.index, unit.chrom, side, raw, start, end, tm, tier, unit_variants)

    def _side_candidates(self, unit: Unit, side: str, unit_variants) -> List[Candidate]:
        """All acceptable primers on one side of a unit, at most one per 3' end position."""
        settings = self.settings
        lo, hi = (unit.left_lo, unit.left_hi) if side == "F" else (unit.right_lo, unit.right_hi)
        zone = self.genome.fetch(unit.chrom, lo, hi)
        shortest = self.limits[-1].length_min
        found: List[Candidate] = []
        zone_length = hi - lo + 1
        stride = max(1, zone_length // MAX_POSITIONS)
        for offset in range(0, zone_length, stride):
            # `offset` is the zone index of the 3' terminal base of the primer.
            options = []
            for length in range(shortest, settings.length_max + 1):
                if side == "F":
                    first = offset - length + 1
                    if first < 0:
                        break
                    raw = zone[first:offset + 1]
                    start, end = lo + first, lo + offset
                else:
                    last = offset + length - 1
                    if last >= zone_length:
                        break
                    raw = reverse_complement(zone[offset:last + 1])
                    start, end = lo + offset, lo + last
                if not is_plain_dna(raw):
                    break
                options.append((length, raw, start, end, self.thermo.tm(raw.upper())))
            if not options:
                continue
            for tier, limits in enumerate(self.limits):
                usable = [o for o in options if o[0] >= limits.length_min and limits.tm_min <= o[4] <= limits.tm_max]
                if not usable:
                    continue
                length, raw, start, end, tm = min(usable, key=lambda o: abs(o[4] - settings.tm_opt))
                candidate = self._evaluate(unit, side, raw, start, end, tm, tier, unit_variants)
                if candidate is not None:
                    found.append(candidate)
                    break
        return found

    def select(self, candidates: List[Candidate], lo: int, hi: int, wanted: int) -> List[Candidate]:
        """Keep a limited number of candidates, good ones first, spread across the zone."""
        if len(candidates) <= wanted:
            return sorted(candidates, key=lambda c: c.penalty)
        ordered = sorted(candidates, key=lambda c: c.penalty)
        bins = 5
        width = max(1, (hi - lo + 1) / bins)
        per_bin = max(1, wanted // bins)
        chosen: List[Candidate] = []
        counts = [0] * bins
        taken = set()

        def far_enough(candidate: Candidate) -> bool:
            return all(abs(candidate.three_prime - other.three_prime) >= 3 for other in chosen)

        for candidate in ordered:
            index = min(bins - 1, int((candidate.three_prime - lo) / width))
            if counts[index] < per_bin and far_enough(candidate):
                chosen.append(candidate)
                counts[index] += 1
                taken.add(candidate.cid)
        for candidate in ordered:
            if len(chosen) >= wanted:
                break
            if candidate.cid not in taken and far_enough(candidate):
                chosen.append(candidate)
                taken.add(candidate.cid)
        return sorted(chosen, key=lambda c: c.penalty)

    def side(self, unit: Unit, side: str) -> List[Candidate]:
        """Every acceptable primer on one side of a unit ("F" or "R"), without limiting their number."""
        unit_variants = []
        if self.variants is not None:
            unit_variants = self.variants.fetch(unit.chrom, unit.left_lo, unit.right_hi)
        return self._side_candidates(unit, side, unit_variants)

    def build(self, unit: Unit, wanted: int) -> Tuple[List[Candidate], List[Candidate]]:
        """Forward and reverse candidates for one unit, at most `wanted` per side."""
        unit_variants = []
        if self.variants is not None:
            unit_variants = self.variants.fetch(unit.chrom, unit.left_lo, unit.right_hi)
        forward = self.select(self._side_candidates(unit, "F", unit_variants), unit.left_lo, unit.left_hi, wanted)
        reverse = self.select(self._side_candidates(unit, "R", unit_variants), unit.right_lo, unit.right_hi, wanted)
        return forward, reverse


def pairs_in_window(forward: List[Candidate], reverse: List[Candidate], low: int, high: int,
                    relaxed: bool, settings: Settings) -> List[Pair]:
    """Primer pairs whose amplicon size lies between `low` and `high`, best first.

    The difference in melting temperature between the two primers is limited; the limit is
    loosened only if no pair meets it.
    """
    nominal = settings.amplicon_size
    width = settings.size_tolerance * nominal
    reverse = sorted(reverse, key=lambda r: r.end)
    ends = [r.end for r in reverse]
    for tm_limit in (settings.max_pair_tm_difference, settings.max_pair_tm_difference + 3.0, 99.0):
        tm_relaxed = tm_limit > settings.max_pair_tm_difference
        pairs = []
        for f in forward:
            first = bisect.bisect_left(ends, f.start + low - 1)
            last = bisect.bisect_right(ends, f.start + high - 1)
            for r in reverse[first:last]:
                difference = abs(f.tm - r.tm)
                if difference > tm_limit:
                    continue
                size = r.end - f.start + 1
                penalty = f.penalty + r.penalty + 2.0 * abs(size - nominal) / width + 0.5 * difference
                pairs.append(Pair(f.cid, r.cid, size, penalty, relaxed, tm_relaxed))
        if pairs:
            pairs.sort(key=lambda p: (p.penalty, p.forward, p.reverse))
            return pairs[:MAX_PAIRS_PER_UNIT]
    return []


def choose_pairs(builder: CandidateBuilder, unit: Unit, forward: List[Candidate], reverse: List[Candidate],
                 wanted: int) -> Tuple[List[Pair], int]:
    """Primer pairs for one unit from all usable candidates of its two sides.

    Only candidates that have at least one partner at an acceptable distance are considered. From these
    a limited number per side is kept, spread across the zone, so that the pairs offer different primers
    and positions. If that leaves few pairs, the best pairs are taken from all candidates instead.

    Returns the pairs and the rank of the size window that was needed (0 is the window in the settings).
    """
    settings = builder.settings
    nominal = settings.amplicon_size
    if not forward or not reverse:
        return [], len(SIZE_STEPS)
    reverse_ends = sorted(r.end for r in reverse)
    forward_starts = sorted(f.start for f in forward)

    def any_between(values: List[int], low: int, high: int) -> bool:
        index = bisect.bisect_left(values, low)
        return index < len(values) and values[index] <= high

    for rank, step in enumerate(SIZE_STEPS):
        if step is None:
            low, high = settings.amplicon_min, settings.amplicon_max
        elif step == "any":
            low, high = 1, 10 ** 9
        else:
            low, high = int(round(nominal * (1 - step))), int(round(nominal * (1 + step)))
        fitting_forward = [f for f in forward if any_between(reverse_ends, f.start + low - 1, f.start + high - 1)]
        fitting_reverse = [r for r in reverse if any_between(forward_starts, r.end - high + 1, r.end - low + 1)]
        if not fitting_forward or not fitting_reverse:
            continue
        relaxed = step is not None
        pairs = pairs_in_window(builder.select(fitting_forward, unit.left_lo, unit.left_hi, wanted),
                                builder.select(fitting_reverse, unit.right_lo, unit.right_hi, wanted),
                                low, high, relaxed, settings)
        if len(pairs) < MIN_PAIR_OPTIONS:
            direct = pairs_in_window(fitting_forward, fitting_reverse, low, high, relaxed, settings)
            if len(direct) > len(pairs):
                pairs = direct
        if pairs:
            return pairs, rank
    return [], len(SIZE_STEPS)
