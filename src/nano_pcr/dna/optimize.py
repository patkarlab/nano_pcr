"""Choice of one primer pair per unit, and of the pool of each chain of units, by simulated annealing.

The cost that is minimised has three parts:
  * the dimer burden of every pool (see dimer.py),
  * the penalties of the chosen primer pairs (melting temperature, composition, variants, size),
  * unintended products between primers that share a pool (see bwa_search.py).
The first two are divided by the size of a typical change so that the weights in the settings
file express relative importance.
"""
from __future__ import annotations

import logging
import math
import random
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Sequence, Tuple

from ..core.dimer import make_burden, make_profile
from ..core.oligo import full_oligo
from ..core.primer_qc import Candidate
from .config import Settings
from .pairing import Pair
from .targets import Unit

log = logging.getLogger("nano_pcr")

PoolKey = Tuple[str, int]
BALANCE_WEIGHT = 0.5
SHARED_PRIMER_WEIGHT = 100.0   # cost of one primer being used by two amplicons, which is to be avoided


@dataclass
class Solution:
    choice: List[int]
    shift: Dict[int, int]
    cost: float
    dimer: float
    penalty: float
    product: float
    trace: List[Tuple[int, float]] = field(default_factory=list)


class Optimiser:
    def __init__(self, settings: Settings, units: Sequence[Unit], pairs: Dict[int, List[Pair]],
                 candidates: Dict[int, Candidate], edges: Dict[int, List[Tuple[int, float]]],
                 fixed: Sequence[Tuple[str, str, str]] = ()):
        self.settings = settings
        self.units = list(units)
        self.pairs = pairs
        self.candidates = candidates
        self.edges = edges
        self.fixed = list(fixed)                      # (name, sequence, pool label or "")
        self.n_pools = settings.pools
        self.profiles: Dict[int, object] = {}
        self.chains: Dict[int, List[int]] = defaultdict(list)
        for position, unit in enumerate(self.units):
            self.chains[unit.chain].append(position)
        self.chain_ids = list(self.chains)
        self.movable = [i for i, unit in enumerate(self.units) if len(self.pairs[unit.index]) > 1]
        # For proposals that change only one primer of a pair.
        self.by_forward: List[Dict[int, List[int]]] = []
        self.by_reverse: List[Dict[int, List[int]]] = []
        for unit in self.units:
            forward, reverse = defaultdict(list), defaultdict(list)
            for index, pair in enumerate(self.pairs[unit.index]):
                forward[pair.forward].append(index)
                reverse[pair.reverse].append(index)
            self.by_forward.append(forward)
            self.by_reverse.append(reverse)
        self.scale_dimer = 1.0
        self.scale_penalty = 1.0
        self.groups = sorted({unit.group for unit in self.units})
        # Neighbouring amplicons can be offered the very same primer or primers whose 3' ends overlap.
        # Such candidates across different units are tied together so that one primer (or footprint) is not
        # used by two amplicons when avoidable.
        parent = {cid: cid for cid in candidates}

        def find_root(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a: int, b: int) -> None:
            ra, rb = find_root(a), find_root(b)
            if ra != rb:
                parent[rb] = ra

        by_seq: Dict[str, List[Candidate]] = defaultdict(list)
        by_strand: Dict[Tuple[str, str], List[Candidate]] = defaultdict(list)
        for candidate in candidates.values():
            by_seq[candidate.seq].append(candidate)
            by_strand[(candidate.chrom, candidate.side)].append(candidate)
        for same_seq in by_seq.values():
            first_unit = same_seq[0]
            for other in same_seq[1:]:
                if other.unit != first_unit.unit:
                    union(first_unit.cid, other.cid)
                else:
                    for prior in same_seq:
                        if prior.unit != other.unit:
                            union(prior.cid, other.cid)
                            break
        window = max(1, settings.three_prime_window)
        for strand_list in by_strand.values():
            ordered_strand = sorted(strand_list, key=lambda c: c.three_prime)
            for idx, cand_a in enumerate(ordered_strand):
                for jdx in range(idx + 1, len(ordered_strand)):
                    cand_b = ordered_strand[jdx]
                    if cand_b.three_prime - cand_a.three_prime >= window:
                        break
                    if cand_a.unit != cand_b.unit:
                        union(cand_a.cid, cand_b.cid)
        components: Dict[int, List[int]] = defaultdict(list)
        for cid in candidates:
            components[find_root(cid)].append(cid)
        self.twin: Dict[int, int] = {}
        for number, cids in enumerate(group for group in components.values() if len(group) > 1):
            for cid in cids:
                self.twin[cid] = number

    # ------------------------------------------------------------------ helpers
    def oligo(self, cid: int) -> str:
        """The complete oligonucleotide: tail, identifier and target-specific part."""
        candidate = self.candidates[cid]
        return full_oligo(candidate.side, candidate.seq, self.settings)

    def _make_profile(self, sequence: str):
        settings = self.settings
        return make_profile(sequence, settings.dimer_score, settings.kmer_min, settings.kmer_max)

    def _profile(self, cid: int):
        profile = self.profiles.get(cid)
        if profile is None:
            profile = self._make_profile(self.oligo(cid))
            self.profiles[cid] = profile
        return profile

    def pool_key(self, position: int) -> PoolKey:
        unit = self.units[position]
        return unit.group, (unit.base_pool + self.shift[unit.chain]) % self.n_pools

    @staticmethod
    def pool_label(key: PoolKey) -> str:
        group, index = key
        return str(index + 1) if group == "main" else f"{group}_{index + 1}"

    def _edge_sum(self, cid: int, key: PoolKey) -> float:
        selected = self.selected
        return sum(weight for other, weight in self.edges.get(cid, ()) if selected.get(other) == key)

    def _add(self, cid: int, key: PoolKey) -> None:
        self.pools[key].add(self._profile(cid))
        self.product += self._edge_sum(cid, key)
        self.selected[cid] = key
        twin = self.twin.get(cid)
        if twin is not None:
            if self.twin_count[twin] > 0:
                self.shared += 1
            self.twin_count[twin] += 1

    def _remove(self, cid: int, key: PoolKey) -> None:
        del self.selected[cid]
        self.product -= self._edge_sum(cid, key)
        self.pools[key].remove(self._profile(cid))
        twin = self.twin.get(cid)
        if twin is not None:
            self.twin_count[twin] -= 1
            if self.twin_count[twin] > 0:
                self.shared -= 1

    # ------------------------------------------------------------------ state
    def reset(self, choice: List[int], shift: Dict[int, int]) -> None:
        self.choice = list(choice)
        self.shift = dict(shift)
        self.pools: Dict[PoolKey, object] = {
            (group, index): make_burden(self.settings.dimer_score)
            for group in self.groups for index in range(self.n_pools)
        }
        self.selected: Dict[int, PoolKey] = {}
        self.twin_count: Dict[int, int] = defaultdict(int)
        self.shared = 0            # number of times a primer is used by more than one amplicon
        self.product = 0.0
        self.penalty = 0.0
        self.counts: Dict[PoolKey, int] = {key: 0 for key in self.pools}
        labels = {self.pool_label(key): key for key in self.pools}
        for _name, sequence, label in self.fixed:
            profile = self._make_profile(sequence)
            targets = [labels[label]] if label in labels else list(self.pools)
            for key in targets:
                self.pools[key].add(profile)
        for position, unit in enumerate(self.units):
            pair = self.pairs[unit.index][self.choice[position]]
            key = self.pool_key(position)
            self._add(pair.forward, key)
            self._add(pair.reverse, key)
            self.penalty += pair.penalty
            self.counts[key] += 1

    def without(self, positions: Sequence[int]) -> "Optimiser":
        """A copy without the units at the given positions. Every other unit keeps its primers and its pool.

        Used after the search to leave out amplicons that turned out not to be needed. The starting
        solution is worked out again for the units that remain, so that before and after are compared
        on the same amplicons.
        """
        dropped = set(positions)
        keep = [position for position in range(len(self.units)) if position not in dropped]
        other = Optimiser(self.settings, [self.units[position] for position in keep], self.pairs, self.candidates,
                          self.edges, self.fixed)
        other.n_pools = self.n_pools
        other.scale_dimer, other.scale_penalty = self.scale_dimer, self.scale_penalty
        other.profiles = self.profiles
        other.reset([0] * len(keep), self.start.shift)
        other.start = Solution(list(other.choice), dict(other.shift), other.cost(), other.dimer(), other.penalty,
                               other.product)
        other.reset([self.choice[position] for position in keep], self.shift)
        return other

    def dimer(self) -> float:
        return sum(pool.loss for pool in self.pools.values())

    def _balance(self) -> float:
        total = 0.0
        for group in self.groups:
            sizes = [self.counts[(group, index)] for index in range(self.n_pools)]
            mean = sum(sizes) / len(sizes)
            total += sum((size - mean) ** 2 for size in sizes) / max(1.0, mean)
        return total

    def cost(self) -> float:
        s = self.settings
        return (s.weight_dimer * self.dimer() / self.scale_dimer
                + s.weight_primer * self.penalty / self.scale_penalty
                + s.weight_product * self.product
                + SHARED_PRIMER_WEIGHT * self.shared
                + BALANCE_WEIGHT * self._balance())

    def set_pair(self, position: int, new_index: int) -> None:
        unit = self.units[position]
        old = self.pairs[unit.index][self.choice[position]]
        new = self.pairs[unit.index][new_index]
        key = self.pool_key(position)
        for cid in (old.forward, old.reverse):
            if cid != new.forward and cid != new.reverse:
                self._remove(cid, key)
        for cid in (new.forward, new.reverse):
            if cid != old.forward and cid != old.reverse:
                self._add(cid, key)
        self.penalty += new.penalty - old.penalty
        self.choice[position] = new_index

    def set_shift(self, chain: int, new_shift: int) -> None:
        members = self.chains[chain]
        for position in members:
            pair = self.pairs[self.units[position].index][self.choice[position]]
            key = self.pool_key(position)
            self._remove(pair.forward, key)
            self._remove(pair.reverse, key)
            self.counts[key] -= 1
        self.shift[chain] = new_shift
        for position in members:
            pair = self.pairs[self.units[position].index][self.choice[position]]
            key = self.pool_key(position)
            self._add(pair.forward, key)
            self._add(pair.reverse, key)
            self.counts[key] += 1

    # ------------------------------------------------------------------ proposals
    def _propose_pair(self, rng: random.Random):
        position = rng.choice(self.movable)
        unit = self.units[position]
        options = self.pairs[unit.index]
        current = self.choice[position]
        if rng.random() < 0.5:
            pair = options[current]
            pool = (self.by_forward[position][pair.forward] if rng.random() < 0.5
                    else self.by_reverse[position][pair.reverse])
            if len(pool) > 1:
                new = rng.choice(pool)
                if new != current:
                    return position, new
        new = rng.randrange(len(options) - 1)
        if new >= current:
            new += 1
        return position, new

    def _calibrate(self, rng: random.Random) -> None:
        """Typical size of a change in dimer burden and in pair penalty, to put them on one scale."""
        if not self.movable:
            return
        dimer_changes, penalty_changes = [], []
        for _ in range(min(300, 20 * len(self.movable))):
            position, new = self._propose_pair(rng)
            old = self.choice[position]
            dimer_before, penalty_before = self.dimer(), self.penalty
            self.set_pair(position, new)
            dimer_changes.append(abs(self.dimer() - dimer_before))
            penalty_changes.append(abs(self.penalty - penalty_before))
            self.set_pair(position, old)
        self.scale_dimer = max(1e-9, sum(dimer_changes) / len(dimer_changes))
        self.scale_penalty = max(1e-9, sum(penalty_changes) / len(penalty_changes))

    # ------------------------------------------------------------------ search
    def _anneal(self, rng: random.Random, iterations: int) -> Solution:
        current = self.cost()
        best = Solution(list(self.choice), dict(self.shift), current, self.dimer(), self.penalty, self.product)
        trace = [(0, current)]
        if not self.movable and (self.n_pools < 2 or len(self.chain_ids) < 2):
            best.trace = trace
            return best
        # Starting temperature: about half of the uphill moves are accepted at first.
        uphill = []
        for _ in range(min(200, 10 * max(1, len(self.movable)))):
            if not self.movable:
                break
            position, new = self._propose_pair(rng)
            old = self.choice[position]
            self.set_pair(position, new)
            change = self.cost() - current
            self.set_pair(position, old)
            if change > 0:
                uphill.append(change)
        start_temperature = (sum(uphill) / len(uphill)) / math.log(2.0) if uphill else 1.0
        end_temperature = start_temperature * 0.002
        report_every = max(1, iterations // 20)
        for iteration in range(1, iterations + 1):
            temperature = start_temperature * (end_temperature / start_temperature) ** (iteration / iterations)
            move_shift = self.n_pools > 1 and len(self.chain_ids) > 1 and (not self.movable or rng.random() < 0.1)
            if move_shift:
                chain = rng.choice(self.chain_ids)
                old = self.shift[chain]
                new = (old + rng.randrange(1, self.n_pools)) % self.n_pools
                self.set_shift(chain, new)
            else:
                position, new = self._propose_pair(rng)
                old = self.choice[position]
                self.set_pair(position, new)
            proposed = self.cost()
            change = proposed - current
            if change <= 0 or rng.random() < math.exp(-change / temperature):
                current = proposed
                if current < best.cost - 1e-12:
                    best = Solution(list(self.choice), dict(self.shift), current, self.dimer(), self.penalty,
                                    self.product)
            elif move_shift:
                self.set_shift(chain, old)
            else:
                self.set_pair(position, old)
            if iteration % report_every == 0:
                trace.append((iteration, current))
        best.trace = trace
        return best

    def _descend(self, rng: random.Random, sweeps: int = 2) -> None:
        """Deterministic improvement: for each unit in turn keep the best pair given all the others."""
        for _ in range(sweeps):
            improved = False
            order = list(self.movable)
            rng.shuffle(order)
            for position in order:
                unit = self.units[position]
                start = self.choice[position]
                best_index, best_cost = start, self.cost()
                for index in range(len(self.pairs[unit.index])):
                    if index == start:
                        continue
                    self.set_pair(position, index)
                    value = self.cost()
                    if value < best_cost - 1e-12:
                        best_index, best_cost = index, value
                self.set_pair(position, best_index)
                improved = improved or best_index != start
            if self.n_pools > 1:
                for chain in self.chain_ids:
                    start = self.shift[chain]
                    best_shift, best_cost = start, self.cost()
                    for candidate in range(self.n_pools):
                        if candidate == start:
                            continue
                        self.set_shift(chain, candidate)
                        value = self.cost()
                        if value < best_cost - 1e-12:
                            best_shift, best_cost = candidate, value
                    self.set_shift(chain, best_shift)
                    improved = improved or best_shift != start
            if not improved:
                break

    def initial_shifts(self) -> Dict[int, int]:
        """Start with neighbouring chains in different pools where that is possible."""
        shift: Dict[int, int] = {}
        previous_end: Dict[Tuple[str, str], Tuple[int, int]] = {}
        counts: Dict[PoolKey, int] = defaultdict(int)
        for chain in self.chain_ids:
            members = self.chains[chain]
            first, last = self.units[members[0]], self.units[members[-1]]
            key = (first.group, first.chrom)
            choice = None
            if key in previous_end:
                end_position, end_pool = previous_end[key]
                if first.left_lo - end_position < self.settings.product_limit:
                    choice = (end_pool + 1 - first.base_pool) % self.n_pools
            if choice is None:
                sizes = [counts[(first.group, index)] for index in range(self.n_pools)]
                choice = (sizes.index(min(sizes)) - first.base_pool) % self.n_pools
            shift[chain] = choice
            for position in members:
                unit = self.units[position]
                counts[(unit.group, (unit.base_pool + choice) % self.n_pools)] += 1
            previous_end[key] = (last.right_hi, (last.base_pool + choice) % self.n_pools)
        return shift

    def run(self) -> Solution:
        settings = self.settings
        rng = random.Random(settings.seed)
        first_choice = [0] * len(self.units)   # pairs are sorted, so index 0 is the best pair taken alone
        shifts = self.initial_shifts()
        self.reset(first_choice, shifts)
        self._calibrate(rng)
        start_cost = self.cost()
        start = Solution(list(self.choice), dict(self.shift), start_cost, self.dimer(), self.penalty, self.product)
        iterations = max(2000, settings.iterations_per_amplicon * max(1, len(self.movable)))
        best = None
        for restart in range(max(1, settings.restarts)):
            rng = random.Random(settings.seed + 1000 * restart)
            if restart == 0:
                self.reset(first_choice, shifts)
            else:
                random_choice = [rng.randrange(len(self.pairs[unit.index])) for unit in self.units]
                self.reset(random_choice, shifts)
            solution = self._anneal(rng, iterations)
            self.reset(solution.choice, solution.shift)
            self._descend(rng)
            final = Solution(list(self.choice), dict(self.shift), self.cost(), self.dimer(), self.penalty,
                             self.product, solution.trace)
            log.info("  restart %d: cost %.2f (dimer burden %.0f, pair penalties %.1f, product weight %.2f)",
                     restart + 1, final.cost, final.dimer, final.penalty, final.product)
            if best is None or final.cost < best.cost:
                best = final
        self.reset(best.choice, best.shift)
        self.start = start
        return best
