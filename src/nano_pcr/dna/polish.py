"""Thermodynamic check of the chosen primers, and replacement of primers with strong 3' interactions.

A primer dimer is extended by the polymerase only if the 3' end of one primer is paired. The check
therefore asks, for every ordered pair of oligonucleotides that share a pool, how stable the best duplex
is that pairs the 3' end of the first with any part of the second (the end stability calculation of
primer3, nearest-neighbour model).

Where primers carry a universal tail or a unique molecular identifier, the target-specific part is
examined together with the few fixed bases that touch it, and the 3' end of every primer is also
examined against the fixed parts of the tails, which every primer of one direction carries.
"""
from __future__ import annotations

import logging
from typing import Dict, List

from ..core.oligo import examined, shared_segments
from ..core.pool_thermo import (
    KEPT,
    TAIL,
    Interaction,
    Member,
    interactions_by_label,
    is_clean,
    ordered_pairs,
)
from ..core.thermo import Thermo
from .config import Settings
from .optimize import Optimiser

__all__ = ["Interaction", "KEPT", "Member", "TAIL", "interactions", "polish", "pool_members"]

log = logging.getLogger("nano_pcr")

MAX_REPAIRS_PER_ROUND = 200    # strong interactions dealt with in one polishing round, strongest first
MAX_ALTERNATIVES = 40          # alternative primer pairs examined for one amplicon


def _member(optimiser: Optimiser, cid: int, name: str) -> Member:
    candidate = optimiser.candidates[cid]
    part = examined(candidate.side, candidate.seq, optimiser.settings)
    return Member(name, cid, part, part)


def pool_members(optimiser: Optimiser) -> Dict[tuple, List[Member]]:
    """The oligonucleotides of each pool: chosen primers, kept primers and the shared tails."""
    members: Dict[tuple, List[Member]] = {key: [] for key in optimiser.pools}
    labels = {optimiser.pool_label(key): key for key in optimiser.pools}
    for name, sequence, label in optimiser.fixed:
        sequence = sequence.upper()
        for key in ([labels[label]] if label in labels else list(optimiser.pools)):
            members[key].append(Member(name, KEPT, sequence[-60:], sequence))
    for position, unit in enumerate(optimiser.units):
        pair = optimiser.pairs[unit.index][optimiser.choice[position]]
        key = optimiser.pool_key(position)
        members[key].append(_member(optimiser, pair.forward, f"{unit.name}_F"))
        members[key].append(_member(optimiser, pair.reverse, f"{unit.name}_R"))
    for name, sequence in shared_segments(optimiser.settings).items():
        for key in members:
            members[key].append(Member(name, TAIL, "", sequence))
    return members


def interactions(optimiser: Optimiser, thermo: Thermo, threshold: float, processes: int = 1) -> List[Interaction]:
    """All 3'-anchored interactions at or below the threshold (more negative is stronger)."""
    labelled = {optimiser.pool_label(key): members for key, members in pool_members(optimiser).items()}
    return interactions_by_label(labelled, thermo, threshold, processes)


def _flagged(optimiser: Optimiser, thermo: Thermo, threshold: float, processes: int):
    """Strong interactions of the present choice as (free energy, candidate of the 3' end, other candidate)."""
    labelled = []
    for members in pool_members(optimiser).values():
        labelled.extend(ordered_pairs(members))
    values = thermo.end_stability_many([(first.query, second.target) for first, second in labelled], processes)
    flagged = [(dg, first.cid, second.cid) for (first, second), (dg, _tm) in zip(labelled, values) if dg <= threshold]
    flagged.sort()
    return flagged


def polish(optimiser: Optimiser, thermo: Thermo, settings: Settings) -> int:
    """Replace primers involved in strong 3' interactions where a clean alternative exists.

    Returns the number of amplicons whose primers were changed.
    """
    threshold = settings.flag_dimer_dg
    changed_positions = set()
    for round_number in range(settings.polish_rounds):
        flagged = _flagged(optimiser, thermo, threshold, settings.threads)
        if not flagged:
            break
        log.info("  polishing round %d: %d strong 3' interactions", round_number + 1, len(flagged))
        position_of = {}
        for position, unit in enumerate(optimiser.units):
            pair = optimiser.pairs[unit.index][optimiser.choice[position]]
            position_of[pair.forward] = position
            position_of[pair.reverse] = position
        touched = set()
        for _dg, cid_a, cid_b in flagged[:MAX_REPAIRS_PER_ROUND]:
            # Skip an interaction that an earlier replacement in this round has already removed.
            if any(cid >= 0 and position_of.get(cid) in touched for cid in (cid_a, cid_b)):
                continue
            for offender in dict.fromkeys((cid_a, cid_b)):
                if offender < 0 or offender not in position_of:
                    continue   # kept primers and tails cannot be replaced
                position = position_of[offender]
                if _replace(optimiser, thermo, threshold, position, offender):
                    touched.add(position)
                    break
        changed_positions |= touched
        if not touched:
            break
    return len(changed_positions)


def _replace(optimiser: Optimiser, thermo: Thermo, threshold: float, position: int, offender: int) -> bool:
    """Give one amplicon another primer pair that lacks the offending primer and has no strong interaction.

    The alternatives are tried in order of what they cost in the optimiser's terms, and the first clean one is taken.
    """
    unit = optimiser.units[position]
    options = optimiser.pairs[unit.index]
    start_index = optimiser.choice[position]
    current = options[start_index]
    key = optimiser.pool_key(position)
    others = [member for member in pool_members(optimiser)[key] if member.cid not in (current.forward, current.reverse)]
    start_cost = optimiser.cost()
    start_shared = optimiser.shared
    ranked = []
    for index, pair in enumerate(options):
        if index == start_index or offender in (pair.forward, pair.reverse):
            continue
        optimiser.set_pair(position, index)
        if optimiser.shared <= start_shared:
            ranked.append((optimiser.cost() - start_cost, index))
    optimiser.set_pair(position, start_index)
    ranked.sort()
    clean: Dict[int, bool] = {}
    for _increase, index in ranked[:MAX_ALTERNATIVES]:
        pair = options[index]
        forward = _member(optimiser, pair.forward, "")
        reverse = _member(optimiser, pair.reverse, "")
        acceptable = True
        for member in (forward, reverse):
            if member.cid not in clean:
                clean[member.cid] = is_clean(member, others, thermo, threshold)
            if not clean[member.cid]:
                acceptable = False
                break
        if not acceptable:
            continue
        if (thermo.end_stability(forward.query, reverse.target)[0] <= threshold
                or thermo.end_stability(reverse.query, forward.target)[0] <= threshold):
            continue
        optimiser.set_pair(position, index)
        return True
    return False
