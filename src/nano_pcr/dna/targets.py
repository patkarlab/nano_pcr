"""Reading target intervals and planning the amplicons that will cover them.

Planning turns target intervals into "units". A unit is one amplicon to be designed.
It has a core, which must lie between the two primers, and a left and a right zone
in which the forward and the reverse primer may be placed.

Targets that fit into one amplicon together are covered together. A target short enough
for one amplicon becomes one unit. A longer target is split into overlapping units (tiles).
A target for which increased tiling was asked gets several staggered layers of tiles, so
that every base lies in that many different amplicons.

Neighbouring units whose amplicons could overlap form a chain and take turns in the pools.
Zones are limited so that two amplicons in the same pool can never overlap. The number of
pools is raised until overlapping amplicons in every chain have room for their primers.
"""
from __future__ import annotations

import fnmatch
import math
import re
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Set, Tuple

from .config import MAX_TILING, Settings
from .genome import Genome

MINIMUM_SPLIT_CORE = 100   # a region is given an extra amplicon only if each part stays at least this long
MINIMUM_STEP = 60          # smallest shift between neighbouring amplicons of a densely tiled region
PHASES = 4                 # alternative placements of the amplicons of a densely tiled region
MAX_POOLS = 16
TILING_TAG = re.compile(r"(?:^|[|;,:\s])tiling=(\d+)x?(?=$|[|;,:\s])", re.IGNORECASE)


@dataclass
class Target:
    chrom: str
    start: int
    end: int
    name: str
    group: str = "main"
    fold: int = 1          # how many different amplicons must cover every base


@dataclass
class Region:
    """One or more targets that will be covered together."""
    chrom: str
    start: int
    end: int
    group: str
    names: List[str] = field(default_factory=list)
    fold: int = 1
    parts: List[Tuple[int, int]] = field(default_factory=list)   # the targets (with padding) inside the region

    def holds_target(self, start: int, end: int) -> bool:
        """True if the interval contains at least one base of a target of this region."""
        return any(start <= part_end and end >= part_start for part_start, part_end in self.parts)


@dataclass
class Unit:
    """One amplicon to design."""
    index: int
    name: str
    chrom: str
    group: str
    core_start: int
    core_end: int
    left_lo: int
    left_hi: int
    right_lo: int
    right_hi: int
    targets: List[str]
    chain: int            # identifier of the chain (component) the unit belongs to
    chain_position: int   # position within the chain, 0 for a unit on its own
    chain_length: int
    base_pool: int = 0
    region_start: int = 0  # the region (joined targets) that this unit covers or helps to cover
    region_end: int = 0
    fold: int = 1          # tiling asked for the region

    @property
    def tiled(self) -> bool:
        return self.chain_length > 1

    @property
    def core_length(self) -> int:
        return self.core_end - self.core_start + 1


def _group_of(name: str, settings: Settings) -> str:
    for group, patterns in settings.groups.items():
        if any(fnmatch.fnmatchcase(name, pattern) for pattern in patterns):
            return group
    return "main"


def _fold_of(name: str, settings: Settings) -> int:
    """Tiling asked for a target: a tag 'tiling=N' in its name, else a matching rule, else the default."""
    tag = TILING_TAG.search(name)
    if tag:
        fold = int(tag.group(1))
    else:
        fold = settings.tiling
        for pattern, value in settings.tiling_rules.items():
            if fnmatch.fnmatchcase(name, pattern):
                fold = value
                break
    if not 1 <= fold <= MAX_TILING:
        raise ValueError(f"Target '{name}': tiling must be a whole number from 1 to {MAX_TILING}")
    return fold


def read_targets(path: str, genome: Genome, settings: Settings) -> List[Target]:
    """Read a coordinate file in BED format (0-based start, end exclusive)."""
    targets = []
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 3:
                raise ValueError(f"{path} line {line_number}: expected at least three columns")
            try:
                chrom = genome.resolve(parts[0])
                start, end = int(parts[1]) + 1, int(parts[2])
            except (KeyError, ValueError) as error:
                raise ValueError(f"{path} line {line_number}: {error}") from error
            if start > end:
                raise ValueError(f"{path} line {line_number}: start is after end")
            name = parts[3] if len(parts) > 3 and parts[3] not in ("", ".") else f"{chrom}:{start}-{end}"
            try:
                fold = _fold_of(name, settings)
            except ValueError as error:
                raise ValueError(f"{path} line {line_number}: {error}") from error
            targets.append(Target(chrom, start, end, name, _group_of(name, settings), fold))
    if not targets:
        raise ValueError(f"No targets found in {path}")
    if getattr(settings, "select_dna", ""):
        from .catalog import match_dna_token, parse_dna_select_tokens

        tokens = parse_dna_select_tokens(settings.select_dna)
        if tokens:
            unmatched = [
                tok for tok in tokens
                if not any(match_dna_token(tok, _label(t.name), t.name) for t in targets)
            ]
            if unmatched:
                raise ValueError(f"select_dna pattern(s) matched no targets in {path}: {', '.join(unmatched)}")
            targets = [
                t for t in targets
                if any(match_dna_token(tok, _label(t.name), t.name) for tok in tokens)
            ]
    return targets


def build_regions(
    targets: List[Target],
    genome: Genome,
    settings: Settings,
    extra_joins: Dict[Tuple[str, str], Set[Tuple[int, int]]] | None = None,
) -> Dict[Tuple[str, str], List[Region]]:
    """Merge targets that overlap, lie closer together than the join distance, or fit into one amplicon."""
    by_key: Dict[Tuple[str, str], List[Target]] = defaultdict(list)
    for target in targets:
        by_key[(target.group, target.chrom)].append(target)
    regions: Dict[Tuple[str, str], List[Region]] = {}
    pad = settings.target_padding
    for key in sorted(by_key, key=lambda k: (k[0], genome.order[k[1]])):
        group, chrom = key
        merged: List[Region] = []
        for target in sorted(by_key[key], key=lambda t: (t.start, t.end)):
            start = max(1, target.start - pad)
            end = min(genome.lengths[chrom], target.end + pad)
            if merged:
                last = merged[-1]
                gap = start - last.end - 1
                close = gap < settings.join_distance
                together = max(end, last.end) - last.start + 1 + 2 * settings.primer_margin
                fits = target.fold == last.fold == 1 and together <= settings.merge_capacity
                near_dense = False
                fold = max(target.fold, last.fold)
                if fold > 1:
                    # The amplicons of a densely tiled region reach beyond it. A neighbour within that reach
                    # is tiled together with it, which needs fewer amplicons and fewer pools.
                    reach = settings.core_max - settings.core_max // fold
                    near_dense = gap < (2 * reach if target.fold == last.fold else reach)
                if close or fits or near_dense:
                    last.end = max(last.end, end)
                    last.names.append(target.name)
                    last.fold = max(last.fold, target.fold)
                    last.parts.append((start, end))
                    continue
            merged.append(Region(chrom, start, end, group, [target.name], target.fold, [(start, end)]))
        # Joins requested by the planner because a region could not be designed on its own.
        # Keyed by coordinate boundary (left_region.end, right_region.start) so sequential merges never drift.
        forced = (extra_joins or {}).get(key, set())
        if forced:
            joined: List[Region] = []
            for region in merged:
                if joined and (joined[-1].end, region.start) in forced:
                    joined[-1].end = max(joined[-1].end, region.end)
                    joined[-1].names.extend(region.names)
                    joined[-1].fold = max(joined[-1].fold, region.fold)
                    joined[-1].parts.extend(region.parts)
                else:
                    joined.append(region)
            merged = joined
        regions[key] = merged
    return regions


def _label(name: str) -> str:
    """Short label for naming amplicons: the part of a target name before the first separator."""
    token = re.split(r"[|:;,\s]", name, maxsplit=1)[0]
    token = re.sub(r"[^A-Za-z0-9.\-]", "_", token)
    return token or "target"


def _tile_count(length: int, settings: Settings) -> int:
    """Number of amplicons that an interval of this length needs at ordinary (1-fold) tiling."""
    if length <= settings.single_capacity:
        return 1
    core_max = settings.core_max
    return max(2, math.ceil((length - settings.tile_overlap) / (core_max - settings.tile_overlap)))


def _tile_cores(start: int, end: int, count: int, settings: Settings) -> List[Tuple[int, int]]:
    """Split an interval into `count` overlapping cores of equal length."""
    length = end - start + 1
    overlap = settings.tile_overlap
    core = math.ceil((length + (count - 1) * overlap) / count)
    step = (length - core) / (count - 1)
    cores = []
    for i in range(count):
        core_start = start + int(round(i * step))
        cores.append((core_start, core_start + core - 1))
    cores[-1] = (end - core + 1, end)
    return cores


def _dense_cores(start: int, end: int, fold: int, settings: Settings,
                 phase: int = 0, chrom_length: int | None = None) -> Tuple[List[Tuple[int, int]], int]:
    """Cores for increased tiling: equal cores, each shifted by one step, so that every base of the
    interval lies in `fold` of them. Returns the cores and the step.

    The cores are as long as an amplicon allows. That fixes where each amplicon lies, so the amplicons
    that cover one base are properly staggered and have different primers.

    `phase` moves the whole row of cores. Phase 0 centres it on the interval with the fewest cores.
    Phases 1 to PHASES - 1 add one core and move the row left by that many quarters of a step,
    which puts the primers elsewhere; the design run tries them and keeps the best. After the move
    the core at one end of the row can lie wholly outside the targets; the caller leaves such a core out.
    """
    step = settings.core_max // fold
    if step < MINIMUM_STEP:
        raise ValueError(
            f"{fold}-fold tiling is too dense for amplicons of {settings.amplicon_size} bases: neighbouring "
            f"amplicons would be shifted by only {step} bases. Use a lower fold or longer amplicons."
        )
    core = step * fold
    length = end - start + 1
    count = fold - 1 + math.ceil(length / step)
    covered = (count - fold + 1) * step               # length of the stretch that lies in `fold` cores
    offset = (covered - length) // 2                  # how far that stretch begins before the interval
    if phase:
        count += 1
        offset += (phase * step) // PHASES
    first = start - offset - (fold - 1) * step
    if chrom_length is not None:
        # When centring pushes a core off either end of the chromosome, shift the row within the
        # range that still covers [start, end] at full `fold` depth so primers keep room inside [1, chrom_length].
        dense_room = max(100, int(round(0.06 * settings.amplicon_size)))
        natural = settings.amplicon_max - settings.length_min - core
        min_room = max(settings.length_max + 15, min(dense_room, natural, step))
        cov_lo = end - count * step + 1
        cov_hi = start - (fold - 1) * step
        room_lo = min_room + 1
        room_hi = chrom_length - ((count - 1) * step + core - 1) - min_room
        if first < room_lo and cov_hi >= cov_lo:
            first = min(cov_hi, max(first, room_lo))
        elif first > room_hi and cov_hi >= cov_lo:
            first = max(cov_lo, min(first, room_hi))
    return [(first + i * step, first + i * step + core - 1) for i in range(count)], step


def _filter_ordinary_tiles(raw_cores: List[Tuple[int, int]], region: Region,
                           margin: int, chrom_length: int) -> List[Tuple[int, int]]:
    """Keep only tile cores that hold at least one target base while preserving margin around each target part."""
    kept = [[s, e] for s, e in raw_cores if region.holds_target(s, e)]
    if not kept:
        return [(s, e) for s, e in raw_cores]
    for part_start, part_end in region.parts:
        want_lo = max(1, part_start - margin)
        want_hi = min(chrom_length, part_end + margin)
        for tile in kept:
            if tile[0] <= part_start <= tile[1]:
                tile[0] = min(tile[0], want_lo)
                break
        for tile in reversed(kept):
            if tile[0] <= part_end <= tile[1]:
                tile[1] = max(tile[1], want_hi)
                break
    return [(s, e) for s, e in kept]


def plan(targets: List[Target], genome: Genome, settings: Settings,
         more_tiles: Dict[Tuple[str, str, int, int], int] | None = None,
         phases: Dict[Tuple[str, str, int, int], int] | None = None) -> Tuple[List[Unit], int]:
    """Turn targets into units. Returns the units and the number of pools they need.

    The number of pools starts at the number in the settings and is raised until overlapping amplicons
    no longer have to share a pool. Regions that cannot be designed alone are joined to a neighbour.

    `more_tiles` names regions, as (group, chromosome, start, end), that are to be covered by more
    amplicons than their length requires, which leaves more room for the primers of each.
    `phases` names densely tiled regions in the same way and gives the placement to use for each.
    """
    for pools in range(max(1, settings.pools), MAX_POOLS + 1):
        extra_joins: Dict[Tuple[str, str], Set[Tuple[int, int]]] = defaultdict(set)
        for _attempt in range(50):
            regions = build_regions(targets, genome, settings, extra_joins)
            units, joins, crowded = _units_from_regions(regions, genome, settings, more_tiles or {}, pools,
                                                        phases or {})
            if crowded or not joins:
                break
            added = False
            for key, boundary in joins:
                if boundary not in extra_joins[key]:
                    extra_joins[key].add(boundary)
                    added = True
            if not added:
                break
        else:
            raise RuntimeError("Planning did not converge; please report the target file that caused this.")
        if not crowded:
            return units, pools
    raise ValueError(f"The tiling asked for needs more than {MAX_POOLS} pools. Use a lower fold or longer amplicons.")


def plan_units(targets: List[Target], genome: Genome, settings: Settings,
               more_tiles: Dict[Tuple[str, str, int, int], int] | None = None) -> List[Unit]:
    """The units of `plan`, for callers that do not need the number of pools."""
    return plan(targets, genome, settings, more_tiles)[0]


def _units_from_regions(regions, genome: Genome, settings: Settings, more_tiles, pools: int, phases):
    """Units for the given regions with a fixed number of pools.

    Returns (units, joins, crowded). `joins` lists coordinate boundaries of regions to join because a
    single amplicon had no room between neighbours. `crowded` is True when overlapping amplicons would
    have to share a pool, which means that more pools are needed.
    """
    amp_min, amp_max = settings.amplicon_min, settings.amplicon_max
    len_min = settings.length_min
    margin = settings.primer_margin
    dense_room = max(100, int(round(0.06 * settings.amplicon_size)))
    units: List[Unit] = []
    joins: List[Tuple[Tuple[str, str], Tuple[int, int]]] = []
    crowded = False
    label_counts: Dict[str, int] = defaultdict(int)
    chain_id = 0
    for key, region_list in regions.items():
        group, chrom = key
        chrom_length = genome.lengths[chrom]
        # 1. The cores of every region: (start, end, rank of the region, step of dense tiling or 0, tiled).
        cores: List[Tuple[int, int, int, int, bool]] = []
        for rank, region in enumerate(region_list):
            span_start, span_end = max(1, region.start - margin), min(chrom_length, region.end + margin)
            span = span_end - span_start + 1
            # A core that holds no base of a target would give an amplicon that covers nothing, so it is left
            # out. This happens at the end of a row of cores that was moved, and in a gap between two targets
            # that are tiled together. Every target base stays in as many cores as before.
            if region.fold > 1:
                phase = phases.get((group, chrom, region.start, region.end), 0)
                dense, step = _dense_cores(span_start, span_end, region.fold, settings, phase, chrom_length)
                raw_dense = [(max(1, start), min(chrom_length, end))
                             for start, end in dense if region.holds_target(start, end)]
                # Drop any chromosome-clamped end core whose primer flank is shorter than len_min if the
                # remaining cores already cover every target base at `region.fold` depth.
                filtered_dense = []
                for idx, (c_start, c_end) in enumerate(raw_dense):
                    clamped_tip = (c_start - 1 < len_min) or (chrom_length - c_end < len_min)
                    if clamped_tip:
                        others = [c for k, c in enumerate(raw_dense) if k != idx]
                        if all(
                            sum(1 for o_s, o_e in others if o_s <= pos <= o_e) >= region.fold
                            for p_s, p_e in region.parts for pos in (p_s, p_e)
                        ):
                            continue
                    filtered_dense.append((c_start, c_end))
                cores.extend((c_start, c_end, rank, step, True) for c_start, c_end in filtered_dense)
                continue
            count = _tile_count(span, settings)
            extra = more_tiles.get((group, chrom, region.start, region.end), 0)
            if extra and span / (count + extra) >= MINIMUM_SPLIT_CORE:
                count += extra
            if count == 1:
                cores.append((span_start, span_end, rank, 0, False))
            else:
                raw_tiles = _tile_cores(span_start, span_end, count, settings)
                kept_tiles = _filter_ordinary_tiles(raw_tiles, region, margin, chrom_length)
                cores.extend((start, end, rank, 0, True) for start, end in kept_tiles)
        cores.sort()
        # 2. How far the primers of each core could lie if nothing else were nearby.
        free_left = [max(1, end + len_min - amp_max + 1) for _start, end, *_rest in cores]
        free_right = [min(chrom_length, start - len_min + amp_max - 1) for start, *_rest in cores]
        # 3. Chains: neighbouring cores whose amplicons could overlap. They take turns in the pools.
        chains: List[List[int]] = []
        reach = 0
        for j in range(len(cores)):
            if chains and free_left[j] <= reach:
                chains[-1].append(j)
            else:
                chains.append([j])
            reach = max(reach, free_right[j]) if len(chains[-1]) > 1 else free_right[j]
        # 4. Zones. Two amplicons of one chain that share a pool may not cross the midpoint between their cores.
        for members in chains:
            count = len(members)
            for position, j in enumerate(members):
                core_start, core_end, rank, step, tiled = cores[j]
                left_bound, right_bound = 1, chrom_length
                if position - pools >= 0:
                    left_bound = (cores[members[position - pools]][1] + core_start) // 2 + 1
                if position + pools < count:
                    right_bound = (core_end + cores[members[position + pools]][0]) // 2
                left_lo = max(left_bound, free_left[j])
                right_hi = min(right_bound, free_right[j])
                if step:
                    # Keep the primers of neighbouring amplicons of a densely tiled region apart.
                    left_lo = max(left_lo, core_start - step)
                    right_hi = min(right_hi, core_end + step)
                left_hi = core_start - 1
                right_lo = core_end + 1
                room_left = left_hi - left_lo + 1
                room_right = right_hi - right_lo + 1
                largest = right_hi - left_lo + 1
                needed = settings.length_max + 15
                if step:
                    # Amplicons of a densely tiled region are fixed in place, so each needs decent room.
                    natural = amp_max - len_min - (core_end - core_start + 1)
                    needed = max(needed, min(dense_room, natural, step))
                if room_left < needed or room_right < needed or largest < amp_min + 40:
                    limited = (
                        (position - pools >= 0 and left_bound > free_left[j])
                        or (position + pools < count and right_bound < free_right[j])
                    )
                    if tiled and limited:
                        crowded = True     # overlapping amplicons would have to share a pool
                    elif limited and len(region_list) > 1:
                        # A single amplicon limited by a neighbour: cover its region together with the nearer neighbour.
                        region = region_list[rank]
                        before = region.start - region_list[rank - 1].end if rank > 0 else None
                        after = region_list[rank + 1].start - region.end if rank + 1 < len(region_list) else None
                        if before is not None and (after is None or before <= after):
                            joins.append((key, (region_list[rank - 1].end, region.start)))
                        else:
                            joins.append((key, (region.end, region_list[rank + 1].start)))
                    elif limited:
                        crowded = True
                    elif room_left < len_min or room_right < len_min or largest < amp_min:
                        region = region_list[rank]
                        raise ValueError(
                            f"Target '{region.names[0]}' ({chrom}:{region.start}-{region.end}) lies too close to the "
                            f"end of {chrom} ({chrom_length} bases) to leave room for primers."
                        )
                region = region_list[rank]
                label = _label(region.names[0])
                label_counts[label] += 1
                units.append(Unit(
                    index=-1, name=f"{label}_{label_counts[label]}", chrom=chrom, group=group,
                    core_start=core_start, core_end=core_end, left_lo=left_lo, left_hi=left_hi,
                    right_lo=right_lo, right_hi=right_hi, targets=list(region.names),
                    chain=chain_id, chain_position=position, chain_length=count, base_pool=position % pools,
                    region_start=region.start, region_end=region.end, fold=region.fold,
                ))
            chain_id += 1
    if crowded or joins:
        return [], joins, crowded
    for index, unit in enumerate(units):
        unit.index = index
    return units, [], False


def covered_bases(
    targets: List[Target],
    inserts: List[Tuple[str, int, int]],
    groups: List[str] | None = None,
) -> List[Tuple[Target, int, List[Tuple[int, int]]]]:
    """For each target, the number of bases inside at least one insert of its group and the uncovered stretches."""
    by_place: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
    for index, (chrom, start, end) in enumerate(inserts):
        group = groups[index] if groups else "main"
        by_place[(group, chrom)].append((start, end))
    for intervals in by_place.values():
        intervals.sort()
    results = []
    for target in targets:
        position = target.start
        gaps = []
        for start, end in by_place.get((target.group, target.chrom), []):
            if end < position:
                continue
            if start > target.end:
                break
            if start > position:
                gaps.append((position, start - 1))
            position = max(position, end + 1)
            if position > target.end:
                break
        if position <= target.end:
            gaps.append((position, target.end))
        missing = sum(e - s + 1 for s, e in gaps)
        results.append((target, target.end - target.start + 1 - missing, gaps))
    return results


def unneeded_inserts(targets: List[Target], inserts: List[Tuple[str, int, int]], margin: int,
                     penalties: List[float] | None = None, groups: List[str] | None = None) -> List[int]:
    """Indices of inserts (amplicons without their primers) that can be left out together.

    An insert can be left out if every target base inside it also lies in as many of the other inserts
    as the tiling asks for, and at least `margin` bases from their ends. The plan cannot know this in
    advance, because it depends on where the primers were finally placed. Inserts that hold the fewest
    target bases are tried first, then those with the highest penalty; each removal is taken into account
    before the next insert is tried, so the inserts returned can all be left out at once.

    `groups` gives the group of each insert. A target counts only for the inserts of its own group,
    because groups are separate sets of tubes: an amplicon in one cannot stand in for one in another.
    """
    by_place: Dict[Tuple[str, str], List[Target]] = defaultdict(list)
    for target in targets:
        by_place[(target.group, target.chrom)].append(target)
    held: List[List[Tuple[str, str, int]]] = []               # target bases inside each insert
    wanted: Dict[Tuple[str, str, int], int] = {}              # target base -> tiling asked for it
    depth: Dict[Tuple[str, str, int], int] = defaultdict(int)  # target base -> inserts holding it well inside
    for index, (chrom, start, end) in enumerate(inserts):
        group = groups[index] if groups else "main"
        bases = set()
        for target in by_place.get((group, chrom), []):
            for position in range(max(start, target.start), min(end, target.end) + 1):
                key = (group, chrom, position)
                bases.add(key)
                if wanted.get(key, 0) < target.fold:
                    wanted[key] = target.fold
        held.append(sorted(bases))
        for key in held[-1]:
            if start + margin <= key[2] <= end - margin:
                depth[key] += 1
    order = sorted(range(len(inserts)),
                   key=lambda index: (len(held[index]), -(penalties[index] if penalties else 0.0), index))
    unneeded = []
    for index in order:
        _chrom, start, end = inserts[index]
        inside = [key for key in held[index] if start + margin <= key[2] <= end - margin]
        well_inside = set(inside)
        if all(depth[key] - (1 if key in well_inside else 0) >= wanted[key] for key in held[index]):
            unneeded.append(index)
            for key in inside:
                depth[key] -= 1
    return sorted(unneeded)


def tiling_reached(
    targets: List[Target],
    inserts: List[Tuple[str, int, int]],
    groups: List[str] | None = None,
) -> List[Tuple[int, int]]:
    """For each target: the smallest number of inserts of its group that cover any one of its bases,
    and the number of its bases that lie in at least as many inserts as were asked for."""
    by_place: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
    for index, (chrom, start, end) in enumerate(inserts):
        group = groups[index] if groups else "main"
        by_place[(group, chrom)].append((start, end))
    results = []
    for target in targets:
        # Changes in the number of covering inserts along the target.
        changes: Dict[int, int] = defaultdict(int)
        for start, end in by_place.get((target.group, target.chrom), []):
            if end < target.start or start > target.end:
                continue
            changes[max(start, target.start)] += 1
            changes[min(end, target.end) + 1] -= 1
        lowest = None
        enough = 0
        depth = 0
        position = target.start
        for point in sorted(changes) + [target.end + 1]:
            point = min(point, target.end + 1)
            if point > position:
                lowest = depth if lowest is None else min(lowest, depth)
                if depth >= target.fold:
                    enough += point - position
                position = point
            depth += changes.get(point, 0) if point <= target.end else 0
        results.append((lowest or 0, enough))
    return results
