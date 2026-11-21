"""Shared data structures and pool-wide 3' end-stability checks."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence

from .thermo import Thermo

KEPT = -1                      # identifier of a primer the user asked to keep
TAIL = -2                      # identifier of a universal tail shared by all primers of one direction


@dataclass
class Interaction:
    pool: str
    first: str        # the oligonucleotide whose 3' end is paired
    second: str
    dg: float         # kilocalories per mole
    tm: float


@dataclass(frozen=True)
class Member:
    """One oligonucleotide of a pool, as seen by the thermodynamic check."""
    name: str
    cid: int          # candidate identifier, or KEPT, or TAIL
    query: str        # the part with the free 3' end; empty for a tail, whose 3' end is not free
    target: str       # what the 3' ends of others may pair with


def ordered_pairs(members: Sequence[Member]):
    """Every ordered pair to examine: a free 3' end against any member, itself included."""
    for first in members:
        if not first.query:
            continue
        for second in members:
            yield first, second


def is_clean(new: Member, others: Sequence[Member], thermo: Thermo, threshold: float) -> bool:
    """True if the oligonucleotide has no strong 3' interaction with itself or with any of the others."""
    if thermo.end_stability(new.query, new.target)[0] <= threshold:
        return False
    for other in others:
        if thermo.end_stability(new.query, other.target)[0] <= threshold:
            return False
        if other.query and thermo.end_stability(other.query, new.target)[0] <= threshold:
            return False
    return True


def interactions_by_label(labelled_members: Dict[str, List[Member]], thermo: Thermo,
                          threshold: float, processes: int = 1) -> List[Interaction]:
    """All 3'-anchored interactions at or below the threshold across labelled pools."""
    labelled = []
    for label, members in labelled_members.items():
        labelled.extend((label, first, second) for first, second in ordered_pairs(members))
    values = thermo.end_stability_many([(first.query, second.target) for _, first, second in labelled], processes)
    found = [Interaction(label, first.name, second.name, dg, tm)
             for (label, first, second), (dg, tm) in zip(labelled, values) if dg <= threshold]
    found.sort(key=lambda i: (i.dg, i.first, i.second))
    return found
