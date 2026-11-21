"""What is ordered for each primer: an optional universal tail, an optional unique molecular identifier,
and the target-specific sequence, in that order from 5' to 3'.

The identifier is written with letters that stand for several bases (for example V for A, C or G).
Such positions differ from molecule to molecule, so they are left out of the dimer calculations;
the fixed parts are kept, at their true distance from the 3' end.
"""
from __future__ import annotations

import re
from typing import Any, Dict

DEFAULT_UMI_TAIL_FORWARD = "GTATCGTGTAGAGACTGCGTAGG"
DEFAULT_UMI_TAIL_REVERSE = "AGTGATCGAGTCAGTGCGAGTG"
DEFAULT_UMI_PATTERN = "TTTVVVVTTVVVVTTVVVVTTVVVVTTT"
IUPAC_LETTERS = set("ACGTRYSWKMBDHVN")

JUNCTION = 8            # fixed bases next to the target-specific part that are examined together with it
SHARED_MINIMUM = 6      # shorter fixed stretches of a tail or identifier are not examined on their own
_PLAIN_RUN = re.compile(r"[ACGT]+")
_PLAIN_END = re.compile(r"[ACGT]*$")


def head_of(side: str, settings: Any) -> str:
    """Tail and identifier of a forward ("F") or reverse ("R") primer."""
    return settings.head_forward if side == "F" else settings.head_reverse


def full_oligo(side: str, specific: str, settings: Any) -> str:
    """The complete sequence to order."""
    return head_of(side, settings) + specific.upper()


def junction(side: str, settings: Any) -> str:
    """The fixed bases of the head that touch the target-specific part, at most JUNCTION of them."""
    return _PLAIN_END.search(head_of(side, settings)).group(0)[-JUNCTION:]


def examined(side: str, specific: str, settings: Any) -> str:
    """The 3' part of a primer that takes part in the thermodynamic check."""
    return (junction(side, settings) + specific.upper())[-60:]


def shared_segments(settings: Any) -> Dict[str, str]:
    """Fixed stretches of the tails and identifiers, which every primer of one direction carries.

    A 3' end that pairs with one of these pairs with half of the pool, so they are examined separately.
    """
    found: Dict[str, str] = {}
    for label, head in (("forward tail", settings.head_forward), ("reverse tail", settings.head_reverse)):
        runs = [run for run in _PLAIN_RUN.findall(head) if len(run) >= SHARED_MINIMUM]
        for number, run in enumerate(runs, 1):
            if run not in found.values():
                found[label if len(runs) == 1 else f"{label}, part {number}"] = run
    return found
