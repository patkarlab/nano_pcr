"""The genomic DNA design run from targets to chosen primers."""
from __future__ import annotations

import logging
import os
import time
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Tuple

from .. import __version__
from ..core.bwa_search import (
    GRCH38_EXCLUSIONS,
    BindingSiteFinder,
    Site,
    find_products,
    intended_sites,
    size_factor,
)
from ..core.io_utils import peak_memory_gb, read_fixed_primers, setup_logging
from ..core.primer_qc import NUMBER_OF_TIERS, Candidate
from ..core.thermo import Thermo
from .config import Settings, describe
from .genome import Genome
from .optimize import Optimiser, Solution
from .pairing import MIN_PAIR_OPTIONS, CandidateBuilder, Pair, choose_pairs
from .polish import Interaction, interactions, polish
from .targets import MINIMUM_SPLIT_CORE, PHASES, Target, Unit, plan, read_targets, unneeded_inserts

log = logging.getLogger("nano_pcr")

ROOMY_ZONE = 200   # amplicons whose primers have at least this many bases to lie in are not examined for crowding
PLACEMENT_LIMIT = 150    # alternative placements are tried only for up to this many densely tiled amplicons
PLACEMENT_SAMPLE = 40    # candidates per side examined when comparing placements
PLACEMENT_CAP = 6        # more usable primers than this on one side make no further difference
# Length of chromosome 1 in the common human reference builds, used to recognise them.
CHROMOSOME_1 = {248956422: "GRCh38 (hg38)", 249250621: "GRCh37 (hg19)", 248387328: "T2T-CHM13"}


def recognise_build(genome: Genome) -> str:
    """Name of the human reference build, or an empty string if it is not recognised."""
    for name in ("chr1", "1"):
        if name in genome.lengths:
            return CHROMOSOME_1.get(genome.lengths[name], "")
    return ""


@dataclass
class DesignResult:
    settings: Settings
    genome: Genome
    targets: List[Target]
    units: List[Unit]
    designed: List[Unit]
    failed: List[Tuple[Unit, str]]
    candidates: Dict[int, Candidate]
    pairs: Dict[int, List[Pair]]
    optimiser: Optimiser
    solution: Solution
    start: Solution
    sites: Dict[int, List[Site]]
    product_examples: dict
    interactions: List[Interaction]
    strong_before: int
    strong_after: int
    listed_before: int
    strongest_before: float
    strongest_after: float
    polished_units: int
    specificity_checked: bool
    variants_checked: bool
    seconds: float = 0.0
    notes: List[str] = field(default_factory=list)
    left_out: List[Unit] = field(default_factory=list)   # planned amplicons that turned out not to be needed


def _self_product(site_list: List[Site], settings: Settings) -> float:
    """Weight of products that one primer could make on its own (two of its sites facing each other)."""
    total = 0.0
    forwards = [s for s in site_list if s.forward]
    reverses = [s for s in site_list if not s.forward]
    for f in forwards:
        for r in reverses:
            if f.chrom == r.chrom and 0 < r.end - f.start + 1 <= settings.product_limit and r.start > f.start:
                total += f.strength * r.strength * size_factor(r.end - f.start + 1, settings)
    return total


def run_design(settings: Settings) -> DesignResult:
    started = time.time()
    used_default_tails = settings.apply_umi_defaults()
    settings.validate()
    os.makedirs(settings.output_directory, exist_ok=True)
    setup_logging(settings.output_directory, settings.prefix)
    log.info("nano_pcr %s", __version__)
    notes: List[str] = []
    if used_default_tails:
        notes.append("Unique molecular identifiers were asked for and no tails were given, so the universal tails of "
                     "the Oxford Nanopore identifier protocol were used. Give tail_forward and tail_reverse to change them.")

    genome = Genome(settings.genome)
    build = recognise_build(genome)
    if build:
        log.info("The reference genome is %s", build)
    if build.startswith("GRCh38") and not settings.ignore_regions and os.path.exists(GRCH38_EXCLUSIONS):
        settings.ignore_regions = GRCH38_EXCLUSIONS
        log.info("Regions listed by the Genome Reference Consortium as false duplications or contamination "
                 "are ignored in the genome search")
    targets = read_targets(settings.targets, genome, settings)
    pools_asked = settings.pools

    def make_plan(more=None, placements=None) -> List[Unit]:
        """Plan the amplicons and set the number of pools to the smallest that the plan needs."""
        settings.pools = pools_asked
        planned, settings.pools = plan(targets, genome, settings, more, placements)
        return planned

    def region_of(unit: Unit) -> Tuple[str, str, int, int]:
        return unit.group, unit.chrom, unit.region_start, unit.region_end

    units = make_plan()
    target_bases = sum(t.end - t.start + 1 for t in targets)
    log.info("%d targets (%d bases) will be covered by %d amplicons in %d pools; amplicon size %d to %d",
             len(targets), target_bases, len(units), settings.pools, settings.amplicon_min, settings.amplicon_max)

    thermo = Thermo(settings)
    variants = None
    if settings.variants:
        from ..core.variants import VariantLookup
        variants = VariantLookup(settings)
        log.info("Common variants are read from %s (fields: %s)", settings.variants, settings.variant_frequency_fields)
    else:
        notes.append("No variant file was given, so primers were not checked against common variants.")
        log.info("No variant file given: primers are not checked against common variants")

    # ---------------------------------------------------------------- candidates
    builder = CandidateBuilder(settings, genome, thermo, variants)
    specificity_checked = bool(settings.bwa_index)
    finder = None
    if specificity_checked:
        log.info("Loading the BWA index")
        finder = BindingSiteFinder(settings, genome)

    def acceptable(candidate: Candidate) -> bool:
        return not candidate.too_many_hits and candidate.offtarget_load <= settings.max_offtarget_load

    # An amplicon that fills most of the size window leaves little room for its primers. Where that room
    # holds no primer within the strict or the first relaxed limits, the region gets one amplicon more.
    more_tiles: Dict[Tuple[str, str, int, int], int] = {}
    crowded: List[str] = []
    if settings.pools > 1:
        for unit in units:
            room = min(unit.left_hi - unit.left_lo + 1, unit.right_hi - unit.right_lo + 1)
            if unit.fold > 1 or room >= ROOMY_ZONE or unit.core_length < 2 * MINIMUM_SPLIT_CORE:
                continue
            for side in "FR":
                good = sum(1 for c in builder.side(unit, side) if c.tier <= 1)
                if good < settings.min_candidates_per_side:
                    more_tiles[region_of(unit)] = 1
                    crowded.append(unit.name)
                    break
    # The amplicons of a densely tiled region are fixed in place by the tiling, so where they lie decides
    # which primers they can have. A few placements are tried and, for each region, the one whose worst
    # amplicon has the most usable primers is kept. The first placement never needs more amplicons than
    # another and is kept unless another is better.
    placements: Dict[Tuple[str, str, int, int], int] = {}
    dense_regions = sorted({region_of(unit) for unit in units if unit.fold > 1})
    dense_units = sum(1 for unit in units if unit.fold > 1)
    tried = False
    if dense_regions and dense_units > PLACEMENT_LIMIT:
        log.info("%d densely tiled amplicons: too many to try alternative placements", dense_units)
    elif dense_regions:
        tried = True
        log.info("Trying %d placements for the amplicons of %d densely tiled %s", PHASES, len(dense_regions),
                 "region" if len(dense_regions) == 1 else "regions")
        best: Dict[Tuple[str, str, int, int], Tuple[tuple, int]] = {}
        for phase in range(PHASES):
            trial = make_plan(more_tiles, {key: phase for key in dense_regions})
            sampled = []
            for unit in trial:
                if unit.fold > 1:
                    sides = [builder.select([c for c in builder.side(unit, side) if c.tier <= 1], lo, hi,
                                            PLACEMENT_SAMPLE)
                             for side, lo, hi in (("F", unit.left_lo, unit.left_hi), ("R", unit.right_lo, unit.right_hi))]
                    sampled.append((unit, sides))
            if finder is not None:
                finder.find([c for _unit, sides in sampled for side in sides for c in side])
            usable: Dict[Tuple[str, str, int, int], List[int]] = defaultdict(list)
            for unit, sides in sampled:
                usable[region_of(unit)].append(min(min(PLACEMENT_CAP, sum(1 for c in side if acceptable(c)))
                                                   for side in sides))
            for key in dense_regions:
                counts = usable.get(key) or [0]
                # Worst amplicon first; then the first placement; then the average over the amplicons.
                score = (min(counts), 1 if phase == 0 else 0, sum(counts) / len(counts))
                if key not in best or score > best[key][0]:
                    best[key] = (score, phase)
        placements = {key: phase for key, (_score, phase) in best.items() if phase}
        if placements:
            log.info("%d of %d densely tiled regions are placed differently from the first placement",
                     len(placements), len(dense_regions))
    if more_tiles or tried:
        # Planning again also sets the number of pools to that of the plan that is kept. The trial plans
        # above can need a different number, and the last of them must not decide it.
        units = make_plan(more_tiles, placements)
        if more_tiles or placements:
            log.info("The plan now has %d amplicons in %d pools", len(units), settings.pools)
    if more_tiles:
        log.info("No room for good primers in: %s. Each of these regions is covered by one amplicon more, "
                 "which gives %d amplicons", ", ".join(crowded), len(units))
        notes.append(f"One amplicon left too little room for good primers in {len(more_tiles)} "
                     f"{'region' if len(more_tiles) == 1 else 'regions'}, which {'was' if len(more_tiles) == 1 else 'were'} "
                     f"therefore covered by one amplicon more. Names in the first plan: {', '.join(crowded)}.")
    if variants is not None and variants.flank is not None:
        reach = max(max(unit.region_start - unit.left_lo, unit.right_hi - unit.region_end) for unit in units)
        if reach > variants.flank:
            wanted = int(-(-reach // 500) * 500)
            log.warning("The variant file reaches %d bases around each target, but primers can lie up to %d bases "
                        "away", variants.flank, reach)
            notes.append(f"The variant file holds variants within {variants.flank} bases of each target, but in this "
                         f"design primers can lie up to {reach} bases from a target. Primers further out than "
                         f"{variants.flank} bases were not checked against common variants. Download the variants "
                         f"again with --flank {wanted} and repeat the design.")
    if settings.pools != pools_asked:
        log.info("Overlapping amplicons cannot share a pool, so %d pools are used instead of %d",
                 settings.pools, pools_asked)
        notes.append(f"The settings asked for {pools_asked} {'pool' if pools_asked == 1 else 'pools'}. Amplicons that "
                     f"overlap cannot share a pool, and the targets and tiling asked for need {settings.pools} pools.")
    preselect = 3 * settings.candidates_per_side   # searched in the genome before the final choice
    raw: Dict[int, List[List[Candidate]]] = {}     # unit -> [forward candidates, reverse candidates]
    log.info("Generating candidate primers")
    for count, unit in enumerate(units, 1):
        raw[unit.index] = list(builder.build(unit, preselect))
        if count % 50 == 0 or count == len(units):
            log.info("  %d of %d amplicons", count, len(units))
    everything = [c for forward, reverse in raw.values() for c in forward + reverse]
    log.info("%d candidate primers pass the single-primer filters", len(everything))

    # ---------------------------------------------------------------- specificity
    if finder is not None:
        log.info("Searching the genome for binding sites of %d candidates", len(everything))
        sites = finder.find(everything)
        # Where repeats leave too few specific primers on one side of an amplicon, every remaining
        # candidate of that side is searched as well, so that unique sequence further out is not missed.
        extra: List[Candidate] = []
        sides_extended = 0
        for unit in units:
            for side_index, side in enumerate("FR"):
                present = raw[unit.index][side_index]
                if len(present) < preselect:
                    continue   # nothing was left out the first time
                if sum(1 for c in present if acceptable(c)) >= settings.candidates_per_side:
                    continue
                seen = {(c.start, c.end) for c in present}
                more = [c for c in builder.side(unit, side) if (c.start, c.end) not in seen]
                if more:
                    present.extend(more)
                    extra.extend(more)
                    sides_extended += 1
        if extra:
            log.info("Repeats left few specific primers on %d amplicon sides; searching %d further candidates",
                     sides_extended, len(extra))
            sites.update(finder.find(extra))
            everything.extend(extra)
        del finder
        log.info("Genome search finished (peak memory so far %.1f gigabytes)", peak_memory_gb())
    else:
        notes.append("No BWA index was given, so primers were not checked for binding elsewhere in the genome.")
        log.info("No BWA index given: primers are not checked for binding elsewhere in the genome")
        sites = intended_sites(everything)
    for candidate in everything:
        own = _self_product(sites[candidate.cid], settings)
        candidate.penalty += settings.offtarget_penalty * (candidate.offtarget_load + own)

    # ---------------------------------------------------------------- final candidates and pairs
    wanted = settings.candidates_per_side
    minimum = settings.min_candidates_per_side
    candidates: Dict[int, Candidate] = {}
    pairs: Dict[int, List[Pair]] = {}
    designed: List[Unit] = []
    failed: List[Tuple[Unit, str]] = []
    for unit in units:
        sides: List[List[Candidate]] = []   # usable forward candidates, usable reverse candidates
        for side_candidates in raw[unit.index]:
            usable = [c for c in side_candidates if acceptable(c)]
            if len(usable) < minimum:
                # Too few specific primers: let the least bad of the others back in, marked as risky.
                rest = sorted((c for c in side_candidates if not acceptable(c)),
                              key=lambda c: (c.too_many_hits, c.offtarget_load, c.offtarget_sites))
                for candidate in rest[:minimum - len(usable)]:
                    candidate.notes.append("binds elsewhere in the genome")
                    candidate.penalty += 50.0
                    usable.append(candidate)
            sides.append(usable)
        if not sides[0] or not sides[1]:
            which = "forward" if not sides[0] else "reverse"
            failed.append((unit, f"no acceptable {which} primer"))
            continue
        # Strict limits first. Relaxed limits are used only where strict ones give no pair of acceptable
        # size, or so few alternative pairs that the optimiser would have no room to avoid dimers.
        unit_pairs: List[Pair] = []
        best_rank = None
        for max_tier in range(NUMBER_OF_TIERS):
            last_tier = max_tier == NUMBER_OF_TIERS - 1
            forward = [c for c in sides[0] if c.tier <= max_tier]
            reverse = [c for c in sides[1] if c.tier <= max_tier]
            if not last_tier and (len(forward) < minimum or len(reverse) < minimum):
                continue
            found, rank = choose_pairs(builder, unit, forward, reverse, wanted)
            if not found:
                continue
            if best_rank is None or rank < best_rank or (rank == best_rank and len(found) > len(unit_pairs)):
                unit_pairs, best_rank = found, rank
            if best_rank == 0 and len(unit_pairs) >= MIN_PAIR_OPTIONS:
                break
        if not unit_pairs:
            failed.append((unit, "no primer pair gives an amplicon"))
            continue
        used = {p.forward for p in unit_pairs} | {p.reverse for p in unit_pairs}
        for candidate in sides[0] + sides[1]:
            if candidate.cid in used:
                candidates[candidate.cid] = candidate
        pairs[unit.index] = unit_pairs
        designed.append(unit)
    del raw, everything
    log.info("%d amplicons can be designed, %d cannot", len(designed), len(failed))
    if not designed:
        raise RuntimeError("No amplicon could be designed. Check the genome file and the settings.")

    final_sites = {cid: sites[cid] for cid in candidates}
    del sites
    edges, _self, examples = find_products(candidates, final_sites, settings)

    # ---------------------------------------------------------------- optimisation
    fixed = read_fixed_primers(settings.fixed_primers)
    if fixed:
        log.info("%d existing primers are kept and included in the dimer calculation", len(fixed))
    optimiser = Optimiser(settings, designed, pairs, candidates, edges, fixed)
    log.info("Optimising primer choice in %d pools by simulated annealing", settings.pools * len(optimiser.groups))
    solution = optimiser.run()
    start = optimiser.start
    log.info("Dimer burden %.0f before and %.0f after optimisation", start.dimer, solution.dimer)

    # ---------------------------------------------------------------- thermodynamic check
    log.info("Checking 3' interactions thermodynamically")
    polished = polish(optimiser, thermo, settings) if settings.polish_rounds > 0 else 0

    # ---------------------------------------------------------------- amplicons that are not needed
    # The plan is made before the primers are known. Once they are, an amplicon can turn out to be
    # unnecessary: every target base inside it lies in enough other amplicons. This happens at the end of
    # a densely tiled region and where one amplicon reaches across two neighbouring targets. Such
    # amplicons are left out; all others keep their primers and pools.
    left_out: List[Unit] = []
    if settings.remove_redundant:
        chosen = [pairs[unit.index][optimiser.choice[position]] for position, unit in enumerate(optimiser.units)]
        inserts = [(unit.chrom, candidates[pair.forward].end + 1, candidates[pair.reverse].start - 1)
                   for unit, pair in zip(optimiser.units, chosen)]
        spare = unneeded_inserts(targets, inserts, settings.primer_margin, [pair.penalty for pair in chosen],
                                 [unit.group for unit in optimiser.units])
        if spare:
            left_out = [optimiser.units[position] for position in spare]
            optimiser = optimiser.without(spare)
            start = optimiser.start
            designed = list(optimiser.units)
            names = ", ".join(unit.name for unit in left_out)
            log.info("%d of the planned amplicons %s not needed and %s left out: %s", len(left_out),
                     "is" if len(left_out) == 1 else "are", "is" if len(left_out) == 1 else "are", names)
            notes.append(f"{len(left_out)} of the planned amplicons {'was' if len(left_out) == 1 else 'were'} left "
                         f"out ({names}), because every target base between {'its' if len(left_out) == 1 else 'their'} "
                         f"primers lies in enough other amplicons, at least {settings.primer_margin} bases from their "
                         f"primers. Set remove_redundant = no to keep such amplicons.")

    final_choice, final_shift = list(optimiser.choice), dict(optimiser.shift)
    optimiser.reset(start.choice, start.shift)
    before = interactions(optimiser, thermo, settings.report_dimer_dg, settings.threads)
    strong_before = sum(1 for i in before if i.dg <= settings.flag_dimer_dg)
    optimiser.reset(final_choice, final_shift)
    solution = Solution(final_choice, final_shift, optimiser.cost(), optimiser.dimer(),
                        optimiser.penalty, optimiser.product, solution.trace)
    reported = interactions(optimiser, thermo, settings.report_dimer_dg, settings.threads)
    strong_after = sum(1 for i in reported if i.dg <= settings.flag_dimer_dg)
    log.info("Strong 3' interactions (%.1f kilocalories per mole or below): %d before optimisation, %d after",
             settings.flag_dimer_dg, strong_before, strong_after)

    result = DesignResult(
        settings=settings, genome=genome, targets=targets, units=units, designed=designed, failed=failed,
        left_out=left_out,
        candidates=candidates, pairs=pairs, optimiser=optimiser, solution=solution, start=start, sites=final_sites,
        product_examples=examples, interactions=reported, strong_before=strong_before, strong_after=strong_after,
        listed_before=len(before), strongest_before=before[0].dg if before else 0.0,
        strongest_after=reported[0].dg if reported else 0.0,
        polished_units=polished, specificity_checked=specificity_checked, variants_checked=variants is not None,
        notes=notes,
    )
    result.seconds = time.time() - started
    return result


def settings_text(settings: Settings) -> str:
    return f"# nano_pcr {__version__}\n" + describe(settings) + "\n"
