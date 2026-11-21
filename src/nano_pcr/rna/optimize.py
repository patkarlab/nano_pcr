"""Single-tube-first RNA pool planning and simulated-annealing primer selection."""
from __future__ import annotations

import logging
import math
import random
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Set, Tuple

from ..core.dimer import make_burden, make_profile
from ..core.oligo import full_oligo
from .catalog import JunctionSpec
from .config import RnaSettings
from .model import AnchorZone, RnaCandidate, UncoveredJunction, evaluate_junction_pair
from .specificity import SpecificityResult
from .transcripts import TranscriptDB

log = logging.getLogger("nano_pcr")


@dataclass
class JunctionAssignment:
    junc: JunctionSpec
    primary_f_anchor: int
    primary_r_anchor: int
    pool_idx: int


def _colour_conflict_graph(
    num_nodes: int,
    adj: Dict[int, Set[int]],
    weights: List[int],
    min_pools: int,
) -> List[int]:
    """Colour `0..num_nodes-1` into the smallest `k >= min_pools` colours, balancing node weights."""
    if num_nodes == 0:
        return []
    if not any(adj.values()) and min_pools <= 1:
        return [0] * num_nodes

    # Greedy DSATUR upper bound, breaking ties toward the lightest pool so pools stay balanced.
    def greedy_dsatur(target_k: int) -> Tuple[List[int], int]:
        colours = [-1] * num_nodes
        load = [0] * max(target_k, num_nodes)
        sat: List[Set[int]] = [set() for _ in range(num_nodes)]
        for _ in range(num_nodes):
            uncoloured = [u for u in range(num_nodes) if colours[u] < 0]
            u = max(uncoloured, key=lambda x: (len(sat[x]), len(adj[x]), weights[x], -x))
            forbidden = {colours[v] for v in adj[u] if colours[v] >= 0}
            avail_existing = [c for c in range(target_k) if c not in forbidden]
            if avail_existing:
                chosen = min(avail_existing, key=lambda c: (load[c], c))
            else:
                chosen = next(c for c in range(num_nodes) if c not in forbidden)
            colours[u] = chosen
            load[chosen] += weights[u]
            for v in adj[u]:
                if colours[v] < 0:
                    sat[v].add(chosen)
        used = max(colours) + 1
        return colours, used

    greedy_cols, used_k = greedy_dsatur(max(1, min_pools))
    if used_k <= max(1, min_pools):
        return greedy_cols

    # Try exact backtracking for k in max(min_pools, 2)..used_k - 1.
    order = sorted(range(num_nodes), key=lambda x: (-len(adj[x]), -weights[x], x))

    def _try_k_colour(k_target: int) -> Optional[List[int]]:
        cols = [-1] * num_nodes
        steps = [0]

        def backtrack(pos: int) -> bool:
            if pos == num_nodes:
                return True
            steps[0] += 1
            if steps[0] > 60_000:
                return False
            u = order[pos]
            forbidden = {cols[v] for v in adj[u] if cols[v] >= 0}
            max_used = max((cols[order[i]] for i in range(pos)), default=-1)
            limit = min(k_target, max_used + 2)
            for c in range(limit):
                if c not in forbidden:
                    cols[u] = c
                    if backtrack(pos + 1):
                        return True
                    cols[u] = -1
            return False

        return cols if backtrack(0) else None

    for k in range(max(min_pools, 2), used_k):
        solved = _try_k_colour(k)
        if solved is not None:
            return solved

    return greedy_cols


def plan_junction_pools(
    junctions: Sequence[JunctionSpec],
    anchors: Sequence[AnchorZone],
    jmap: Dict[str, Tuple[List[int], List[int]]],
    candidates_by_anchor: Dict[int, List[RnaCandidate]],
    tx_db: TranscriptDB,
    spec: SpecificityResult,
    settings: RnaSettings,
) -> Tuple[List[JunctionAssignment], List[UncoveredJunction], int, List[str]]:
    """Select the primary `(f_anchor, r_anchor)` for each junction and assign junctions & anchors to pools."""
    hard_pairs: Set[Tuple[int, int]] = set()
    reason_by_pair: Dict[Tuple[int, int], str] = {}
    for hc in spec.hard_conflicts:
        pair = (min(hc.u, hc.v), max(hc.u, hc.v))
        hard_pairs.add(pair)
        reason_by_pair[pair] = hc.reason

    viable_reqs: List[Tuple[JunctionSpec, int, int]] = []
    newly_uncovered: List[UncoveredJunction] = []

    for junc in junctions:
        if junc.junction_id not in jmap:
            continue
        f_indices, r_indices = jmap[junc.junction_id]
        best_pair: Optional[Tuple[float, int, int]] = None
        for fi in f_indices:
            f_cands = candidates_by_anchor.get(fi, [])
            if not f_cands:
                continue
            for ri in r_indices:
                r_cands = candidates_by_anchor.get(ri, [])
                if not r_cands:
                    continue
                # Check whether at least one candidate pair yields a primary product in amplicon_min..amplicon_max.
                best_dev: Optional[float] = None
                for fc in f_cands:
                    for rc in r_cands:
                        ev = evaluate_junction_pair(junc, tx_db, fc, rc, settings)
                        if ev is not None and ev[5] == "primary":
                            dev = abs(ev[0] - settings.amplicon_size) + abs(fc.cand.tm - rc.cand.tm)
                            if best_dev is None or dev < best_dev:
                                best_dev = dev
                if best_dev is not None:
                    # Strongly prefer first/primary planned anchor pair unless another is much closer.
                    rank_pen = 5.0 * (f_indices.index(fi) + r_indices.index(ri))
                    score = best_dev + rank_pen
                    if best_pair is None or score < best_pair[0]:
                        best_pair = (score, fi, ri)

        if best_pair is None:
            win_s = f"{settings.amplicon_min}..{settings.amplicon_max}"
            newly_uncovered.append(
                UncoveredJunction(
                    junc.junction_id, junc.fusion_id, junc.pair_label,
                    junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
                    f"no candidate primer pair met limits and {win_s} bp primary window",
                )
            )
        else:
            viable_reqs.append((junc, best_pair[1], best_pair[2]))

    # Group junctions by their primary `(f_anchor, r_anchor)` pair (and group non-conflicting partners of the
    # same hub when `settings.pools == 1` so hubs are not needlessly split).
    pair_groups: Dict[Tuple[int, int], List[JunctionSpec]] = defaultdict(list)
    for junc, fi, ri in viable_reqs:
        pair_groups[(fi, ri)].append(junc)

    group_keys = sorted(pair_groups)
    adj: Dict[int, Set[int]] = {i: set() for i in range(len(group_keys))}
    triggered_reasons: List[str] = []
    seen_reasons: Set[str] = set()

    for i in range(len(group_keys)):
        fi_a, ri_a = group_keys[i]
        set_a = {fi_a, ri_a}
        for j in range(i + 1, len(group_keys)):
            fi_b, ri_b = group_keys[j]
            union = set_a | {fi_b, ri_b}
            # Check if union triggers any hard conflict that isn't already internal to a single junction pair.
            conflict_found = False
            for u in union:
                for v in union:
                    if u < v and (u, v) in hard_pairs:
                        if (u, v) == (min(fi_a, ri_a), max(fi_a, ri_a)) or (u, v) == (min(fi_b, ri_b), max(fi_b, ri_b)):
                            continue
                        conflict_found = True
                        rtext = reason_by_pair[(u, v)]
                        if rtext not in seen_reasons:
                            seen_reasons.add(rtext)
                            triggered_reasons.append(rtext)
            if conflict_found:
                adj[i].add(j)
                adj[j].add(i)

    weights = [len(pair_groups[k]) for k in group_keys]
    colours = _colour_conflict_graph(len(group_keys), adj, weights, max(1, settings.pools))
    num_pools = max([max(colours, default=0) + 1, max(1, settings.pools) if group_keys else 1])
    # Compact pool indices to 0..actual_pools-1 if some requested empty pool has zero items when group_keys < pools.
    used_sorted = sorted(set(colours)) if colours else [0]
    remap = {old: new for new, old in enumerate(used_sorted)}
    num_pools = len(used_sorted)

    assignments: List[JunctionAssignment] = []
    for idx, key in enumerate(group_keys):
        fi, ri = key
        p_idx = remap[colours[idx]]
        for junc in pair_groups[key]:
            assignments.append(JunctionAssignment(junc, fi, ri, p_idx))

    return assignments, newly_uncovered, num_pools, triggered_reasons


class RnaOptimiser:
    """Simulated annealing optimiser over candidate primer choices for each RNA anchor."""

    def __init__(
        self,
        anchors: Sequence[AnchorZone],
        candidates_by_anchor: Dict[int, List[RnaCandidate]],
        assignments: Sequence[JunctionAssignment],
        num_pools: int,
        tx_db: TranscriptDB,
        spec: SpecificityResult,
        fixed_primers: Sequence[Tuple[str, str, str]],
        settings: RnaSettings,
    ):
        self.anchors: List[AnchorZone] = list(anchors)
        self.anchors_by_idx: Dict[int, AnchorZone] = {a.index: a for a in anchors}
        self.candidates_by_anchor = candidates_by_anchor
        self.assignments = list(assignments)
        self.num_pools = max(1, num_pools)
        self.tx_db = tx_db
        self.spec = spec
        self.fixed = list(fixed_primers)
        self.settings = settings

        self.by_cid: Dict[int, RnaCandidate] = {
            rc.cid: rc for idx in candidates_by_anchor for rc in candidates_by_anchor[idx]
        }

        # Determine which pools each anchor participates in.
        anchor_pools: Dict[int, Set[int]] = defaultdict(set)
        for asgn in self.assignments:
            anchor_pools[asgn.primary_f_anchor].add(asgn.pool_idx)
            anchor_pools[asgn.primary_r_anchor].add(asgn.pool_idx)
        for anc in self.anchors:
            if anc.is_control and candidates_by_anchor.get(anc.index):
                for p in range(self.num_pools):
                    anchor_pools[anc.index].add(p)

        self.active_anchors: List[int] = sorted(
            idx for idx, pset in anchor_pools.items() if pset and candidates_by_anchor.get(idx)
        )
        self.pools_of_anchor: Dict[int, Tuple[int, ...]] = {
            idx: tuple(sorted(anchor_pools[idx])) for idx in self.active_anchors
        }

        # Precompute oligo dimer profiles for every candidate.
        self.profiles: Dict[int, object] = {}
        for cid, rc in self.by_cid.items():
            oligo = full_oligo(rc.side, rc.seq, settings)
            self.profiles[cid] = make_profile(oligo, settings.dimer_score, settings.kmer_min, settings.kmer_max)

        # Group junctions per active anchor so delta-cost evaluation is O(degree).
        self.junctions_of_anchor: Dict[int, List[JunctionAssignment]] = defaultdict(list)
        for asgn in self.assignments:
            self.junctions_of_anchor[asgn.primary_f_anchor].append(asgn)
            if asgn.primary_r_anchor != asgn.primary_f_anchor:
                self.junctions_of_anchor[asgn.primary_r_anchor].append(asgn)

        # Pair controls (`CTRL_F`, `CTRL_R`) by control_id.
        ctrl_by_id: Dict[str, List[int]] = defaultdict(list)
        for idx in self.active_anchors:
            anc = self.anchors_by_idx[idx]
            if anc.is_control:
                ctrl_by_id[anc.control_id].append(idx)
        self.control_pairs: List[Tuple[int, int]] = []
        self.controls_of_anchor: Dict[int, List[Tuple[int, int]]] = defaultdict(list)
        for _cid, pair_idxs in sorted(ctrl_by_id.items()):
            if len(pair_idxs) == 2:
                f_i = pair_idxs[0] if self.anchors_by_idx[pair_idxs[0]].side == "F" else pair_idxs[1]
                r_i = pair_idxs[1] if f_i == pair_idxs[0] else pair_idxs[0]
                tup = (f_i, r_i)
                self.control_pairs.append(tup)
                self.controls_of_anchor[f_i].append(tup)
                self.controls_of_anchor[r_i].append(tup)

        # Fast unintended-product lookup: cid -> dict[other_cid, weight].
        self.edge_map: Dict[int, Dict[int, float]] = {
            cid: dict(nbrs) for cid, nbrs in spec.edges.items()
        }

        self.choice: Dict[int, int] = {idx: 0 for idx in self.active_anchors}
        self.burdens = [make_burden(settings.dimer_score) for _ in range(self.num_pools)]
        self._fixed_profiles: List[Tuple[int, object]] = []
        for _name, seq, pool_label in self.fixed:
            prof = make_profile(seq.upper(), settings.dimer_score, settings.kmer_min, settings.kmer_max)
            for p in range(self.num_pools):
                if not pool_label or pool_label == self.pool_label(p):
                    self._fixed_profiles.append((p, prof))
        self._rebuild_state()

    def pool_label(self, pool_idx: int) -> str:
        return f"RNA_{pool_idx + 1}"

    def chosen_candidate(self, anchor_idx: int) -> RnaCandidate:
        return self.candidates_by_anchor[anchor_idx][self.choice[anchor_idx]]

    def _single_cost(self, rc: RnaCandidate, n_pools: int) -> float:
        s = self.settings
        base = rc.cand.penalty + s.offtarget_penalty * rc.cand.offtarget_load
        self_prod = self.spec.self_products.get(rc.cid, 0.0)
        return s.weight_primer * base + s.weight_product * self_prod * n_pools

    def _junction_cost(self, asgn: JunctionAssignment) -> float:
        s = self.settings
        fc = self.chosen_candidate(asgn.primary_f_anchor)
        rc = self.chosen_candidate(asgn.primary_r_anchor)
        ev = evaluate_junction_pair(asgn.junc, self.tx_db, fc, rc, s)
        tm_diff = abs(fc.cand.tm - rc.cand.tm)
        tm_pen = 4.0 * max(0.0, tm_diff - s.max_pair_tm_difference) ** 2 + 0.4 * tm_diff
        if ev is None:
            return 20_000.0 + tm_pen
        size, size_min, size_max, _d5, _d3, role, _seq = ev
        if role != "primary":
            miss = max(0, s.amplicon_min - size_min, size_max - s.amplicon_max)
            return 5_000.0 + 10.0 * miss + tm_pen
        size_pen = 0.015 * abs(size - s.amplicon_size)
        return size_pen + tm_pen

    def _control_cost(self, f_idx: int, r_idx: int) -> float:
        s = self.settings
        fc = self.chosen_candidate(f_idx)
        rc = self.chosen_candidate(r_idx)
        size = rc.tx_end - fc.tx_start + 1
        tm_diff = abs(fc.cand.tm - rc.cand.tm)
        pen = 4.0 * max(0.0, tm_diff - s.max_pair_tm_difference) ** 2 + 0.4 * tm_diff
        if not (s.amplicon_min <= size <= s.amplicon_max):
            pen += 2_000.0 + 5.0 * max(0, s.amplicon_min - size, size - s.amplicon_max)
        else:
            pen += 0.01 * abs(size - s.amplicon_size)
        return pen

    def _rebuild_state(self) -> None:
        self.burdens = [make_burden(self.settings.dimer_score) for _ in range(self.num_pools)]
        for p, prof in self._fixed_profiles:
            self.burdens[p].add(prof)

        self.pool_cids: List[Set[int]] = [set() for _ in range(self.num_pools)]
        self.single_total = 0.0
        for idx in self.active_anchors:
            rc = self.chosen_candidate(idx)
            pset = self.pools_of_anchor[idx]
            self.single_total += self._single_cost(rc, len(pset))
            prof = self.profiles[rc.cid]
            for p in pset:
                self.burdens[p].add(prof)
                self.pool_cids[p].add(rc.cid)

        self.shared_product_weight = 0.0
        for p in range(self.num_pools):
            cids = sorted(self.pool_cids[p])
            for i, ca in enumerate(cids):
                nbrs = self.edge_map.get(ca)
                if not nbrs:
                    continue
                for cb in cids[i + 1:]:
                    w = nbrs.get(cb, 0.0)
                    if w:
                        self.shared_product_weight += w

        self.pairing_total = sum(self._junction_cost(a) for a in self.assignments)
        self.pairing_total += sum(self._control_cost(fi, ri) for fi, ri in self.control_pairs)

    def cost(self) -> float:
        dimer_loss = sum(b.loss for b in self.burdens)
        return (
            self.settings.weight_dimer * dimer_loss
            + self.single_total
            + self.pairing_total
            + self.settings.weight_product * self.shared_product_weight
        )

    def set_candidate(self, anchor_idx: int, new_option: int) -> None:
        old_option = self.choice[anchor_idx]
        if old_option == new_option:
            return
        old_rc = self.candidates_by_anchor[anchor_idx][old_option]
        new_rc = self.candidates_by_anchor[anchor_idx][new_option]
        pset = self.pools_of_anchor[anchor_idx]

        # Subtract old pairing & product contributions.
        old_pair = sum(self._junction_cost(a) for a in self.junctions_of_anchor[anchor_idx])
        old_pair += sum(self._control_cost(fi, ri) for fi, ri in self.controls_of_anchor[anchor_idx])

        old_nbrs = self.edge_map.get(old_rc.cid, {})
        new_nbrs = self.edge_map.get(new_rc.cid, {})
        old_prof = self.profiles[old_rc.cid]
        new_prof = self.profiles[new_rc.cid]

        for p in pset:
            self.pool_cids[p].discard(old_rc.cid)
            if old_nbrs:
                for other_cid in self.pool_cids[p]:
                    w = old_nbrs.get(other_cid, 0.0)
                    if w:
                        self.shared_product_weight -= w
            self.burdens[p].remove(old_prof)

        self.choice[anchor_idx] = new_option
        self.single_total += self._single_cost(new_rc, len(pset)) - self._single_cost(old_rc, len(pset))

        for p in pset:
            if new_nbrs:
                for other_cid in self.pool_cids[p]:
                    w = new_nbrs.get(other_cid, 0.0)
                    if w:
                        self.shared_product_weight += w
            self.pool_cids[p].add(new_rc.cid)
            self.burdens[p].add(new_prof)

        new_pair = sum(self._junction_cost(a) for a in self.junctions_of_anchor[anchor_idx])
        new_pair += sum(self._control_cost(fi, ri) for fi, ri in self.controls_of_anchor[anchor_idx])
        self.pairing_total += new_pair - old_pair

    def _greedy_valid_start(self, rng: random.Random, randomise: bool) -> None:
        for idx in self.active_anchors:
            opts = self.candidates_by_anchor[idx]
            if randomise and len(opts) > 1:
                self.choice[idx] = rng.randrange(len(opts))
            else:
                self.choice[idx] = 0
        self._rebuild_state()
        # One fast coordinate-descent pass so every junction starts inside its primary window where possible.
        for idx in self.active_anchors:
            opts = self.candidates_by_anchor[idx]
            if len(opts) <= 1:
                continue
            best_opt = self.choice[idx]
            best_c = self.cost()
            for opt_i in range(len(opts)):
                if opt_i == best_opt:
                    continue
                self.set_candidate(idx, opt_i)
                c = self.cost()
                if c < best_c:
                    best_c = c
                    best_opt = opt_i
            self.set_candidate(idx, best_opt)

    def optimise(self) -> Tuple[float, float]:
        """Run multi-restart simulated annealing. Returns `(initial_dimer_loss, final_dimer_loss)`."""
        movable = [idx for idx in self.active_anchors if len(self.candidates_by_anchor[idx]) > 1]
        self._greedy_valid_start(random.Random(self.settings.seed), randomise=False)
        initial_dimer = sum(b.loss for b in self.burdens)
        if not movable:
            return initial_dimer, initial_dimer

        best_choice = dict(self.choice)
        best_cost = self.cost()
        steps = max(200, self.settings.iterations_per_anchor * len(movable))

        for restart in range(max(1, self.settings.restarts)):
            rng = random.Random(self.settings.seed + 1009 * restart)
            self._greedy_valid_start(rng, randomise=(restart > 0))
            curr_cost = self.cost()
            if curr_cost < best_cost:
                best_cost = curr_cost
                best_choice = dict(self.choice)

            # Calibrate starting temperature from sample random moves.
            deltas = []
            for _ in range(min(60, len(movable) * 4)):
                idx = rng.choice(movable)
                old_opt = self.choice[idx]
                new_opt = rng.randrange(len(self.candidates_by_anchor[idx]))
                if new_opt == old_opt:
                    continue
                self.set_candidate(idx, new_opt)
                d = abs(self.cost() - curr_cost)
                if 0 < d < 5_000:
                    deltas.append(d)
                self.set_candidate(idx, old_opt)
            t_start = max(1.0, (sum(deltas) / len(deltas)) if deltas else 25.0)
            t_end = 0.02

            for step in range(steps):
                temp = t_start * ((t_end / t_start) ** (step / steps))
                idx = rng.choice(movable)
                opts = self.candidates_by_anchor[idx]
                old_opt = self.choice[idx]
                new_opt = rng.randrange(len(opts) - 1)
                if new_opt >= old_opt:
                    new_opt += 1
                self.set_candidate(idx, new_opt)
                new_cost = self.cost()
                delta = new_cost - curr_cost
                if delta <= 0 or rng.random() < math.exp(-min(50.0, delta / max(1e-6, temp))):
                    curr_cost = new_cost
                    if curr_cost < best_cost:
                        best_cost = curr_cost
                        best_choice = dict(self.choice)
                else:
                    self.set_candidate(idx, old_opt)

        self.choice = best_choice
        self._rebuild_state()
        final_dimer = sum(b.loss for b in self.burdens)
        return initial_dimer, final_dimer
