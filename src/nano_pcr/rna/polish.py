"""Hub-aware 3' thermodynamic check and replacement for RNA fusion primer pools."""
from __future__ import annotations

import logging
from typing import Dict, List, Tuple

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
from .config import RnaSettings
from .optimize import RnaOptimiser

log = logging.getLogger("nano_pcr")

MAX_REPAIRS_PER_ROUND = 200
MAX_ALTERNATIVES = 30


def _member(optimiser: RnaOptimiser, cid: int, name: str) -> Member:
    rc = optimiser.by_cid[cid]
    part = examined(rc.side, rc.seq, optimiser.settings)
    return Member(name, cid, part, part)


def rna_pool_members(optimiser: RnaOptimiser) -> Dict[int, List[Member]]:
    """Oligonucleotides present in each RNA pool: active anchors, fixed primers, and shared tails."""
    members: Dict[int, List[Member]] = {p: [] for p in range(optimiser.num_pools)}
    label_to_idx = {optimiser.pool_label(p): p for p in range(optimiser.num_pools)}

    for name, sequence, label in optimiser.fixed:
        seq = sequence.upper()
        targets = [label_to_idx[label]] if label in label_to_idx else list(range(optimiser.num_pools))
        for p in targets:
            members[p].append(Member(name, KEPT, seq[-60:], seq))

    for anchor_idx in optimiser.active_anchors:
        anc = optimiser.anchors_by_idx[anchor_idx]
        rc = optimiser.chosen_candidate(anchor_idx)
        mem = _member(optimiser, rc.cid, anc.anchor_id)
        for p in optimiser.pools_of_anchor[anchor_idx]:
            members[p].append(mem)

    for name, sequence in shared_segments(optimiser.settings).items():
        for p in members:
            members[p].append(Member(name, TAIL, "", sequence))

    return members


def rna_interactions(
    optimiser: RnaOptimiser, thermo: Thermo, threshold: float, processes: int = 1
) -> List[Interaction]:
    labelled = {optimiser.pool_label(p): mems for p, mems in rna_pool_members(optimiser).items()}
    return interactions_by_label(labelled, thermo, threshold, processes)


def _flagged(optimiser: RnaOptimiser, thermo: Thermo, threshold: float, processes: int) -> List[Tuple[float, int, int]]:
    pairs = []
    for mems in rna_pool_members(optimiser).values():
        pairs.extend(ordered_pairs(mems))
    values = thermo.end_stability_many([(first.query, second.target) for first, second in pairs], processes)
    flagged = [(dg, first.cid, second.cid) for (first, second), (dg, _tm) in zip(pairs, values) if dg <= threshold]
    flagged.sort()
    return flagged


def polish_rna(optimiser: RnaOptimiser, thermo: Thermo, settings: RnaSettings) -> int:
    """Replace primers involved in strong 3' interactions without breaking any junction's primary window."""
    threshold = settings.flag_dimer_dg
    changed_anchors = set()

    for round_num in range(settings.polish_rounds):
        flagged = _flagged(optimiser, thermo, threshold, settings.threads)
        if not flagged:
            break
        log.info("  RNA polishing round %d: %d strong 3' interactions", round_num + 1, len(flagged))
        anchor_of_cid = {
            optimiser.chosen_candidate(idx).cid: idx for idx in optimiser.active_anchors
        }
        touched = set()
        for _dg, cid_a, cid_b in flagged[:MAX_REPAIRS_PER_ROUND]:
            if any(cid >= 0 and anchor_of_cid.get(cid) in touched for cid in (cid_a, cid_b)):
                continue
            # Prefer replacing leaf/partner anchors over high-degree promiscuous hub anchors.
            offenders = [cid for cid in dict.fromkeys((cid_a, cid_b)) if cid >= 0 and cid in anchor_of_cid]
            offenders.sort(key=lambda cid: len(optimiser.junctions_of_anchor[anchor_of_cid[cid]]))
            for offender_cid in offenders:
                anchor_idx = anchor_of_cid[offender_cid]
                if _replace_anchor(optimiser, thermo, threshold, anchor_idx):
                    touched.add(anchor_idx)
                    break
        changed_anchors |= touched
        if not touched:
            break

    return len(changed_anchors)


def _replace_anchor(optimiser: RnaOptimiser, thermo: Thermo, threshold: float, anchor_idx: int) -> bool:
    options = optimiser.candidates_by_anchor[anchor_idx]
    start_opt = optimiser.choice[anchor_idx]
    if len(options) <= 1:
        return False
    current_cid = options[start_opt].cid
    pools = optimiser.pools_of_anchor[anchor_idx]
    current_members = rna_pool_members(optimiser)
    others_by_pool = {
        p: [m for m in current_members[p] if m.cid != current_cid] for p in pools
    }

    start_cost = optimiser.cost()
    start_pairing = optimiser.pairing_total
    start_shared = optimiser.shared_product_weight

    ranked: List[Tuple[float, int]] = []
    for opt_i in range(len(options)):
        if opt_i == start_opt:
            continue
        optimiser.set_candidate(anchor_idx, opt_i)
        # Never allow polishing to push a covered junction outside its primary product window!
        if optimiser.pairing_total <= start_pairing + 100.0 and optimiser.shared_product_weight <= start_shared + 1e-6:
            ranked.append((optimiser.cost() - start_cost, opt_i))
    optimiser.set_candidate(anchor_idx, start_opt)
    ranked.sort()

    anc = optimiser.anchors_by_idx[anchor_idx]
    for _delta, opt_i in ranked[:MAX_ALTERNATIVES]:
        cand = options[opt_i]
        mem = _member(optimiser, cand.cid, anc.anchor_id)
        if all(is_clean(mem, others_by_pool[p], thermo, threshold) for p in pools):
            optimiser.set_candidate(anchor_idx, opt_i)
            return True
    return False
