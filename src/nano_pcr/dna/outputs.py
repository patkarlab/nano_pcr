"""Writing the result of a genomic DNA design run."""
from __future__ import annotations

import os
import statistics
from collections import defaultdict
from typing import Dict, List

from .. import __version__
from ..core.io_utils import cut_two_decimals, pool_order, write_table
from ..core.oligo import full_oligo, shared_segments
from ..core.seq import gc_fraction
from .pipeline import DesignResult, settings_text
from .targets import covered_bases, tiling_reached


def write_outputs(result: DesignResult) -> Dict[str, str]:
    settings = result.settings
    optimiser = result.optimiser
    base = os.path.join(settings.output_directory, settings.prefix)
    paths: Dict[str, str] = {}

    # Detect any unavoidable shared or overlapping primers among the chosen pairs.
    exact_uses: Dict[tuple, List[str]] = defaultdict(list)
    seq_uses: Dict[str, List[str]] = defaultdict(list)
    for position, unit in enumerate(optimiser.units):
        pair = result.pairs[unit.index][optimiser.choice[position]]
        for cid in (pair.forward, pair.reverse):
            cand = result.candidates[cid]
            exact_uses[(cand.chrom, cand.side, cand.start, cand.end)].append(unit.name)
            seq_uses[cand.seq].append(unit.name)
    exact_shared_units = {
        name for names in list(exact_uses.values()) + list(seq_uses.values()) if len(set(names)) > 1 for name in names
    }

    amplicons = []
    for position, unit in enumerate(optimiser.units):
        pair = result.pairs[unit.index][optimiser.choice[position]]
        forward, reverse = result.candidates[pair.forward], result.candidates[pair.reverse]
        pool = optimiser.pool_label(optimiser.pool_key(position))
        sequence = result.genome.fetch(unit.chrom, forward.start, reverse.end)
        notes = []
        if pair.size_relaxed:
            notes.append("size outside the requested window")
        if pair.tm_relaxed:
            notes.append("pair melting temperature difference outside limit")
        if max(forward.tier, reverse.tier) > 0:
            notes.append(f"relaxed primer limits (tier {max(forward.tier, reverse.tier)})")
        if gc_fraction(sequence) > 0.68:
            notes.append("amplicon rich in G and C")
        if gc_fraction(sequence) < 0.30:
            notes.append("amplicon poor in G and C")
        if unit.name in exact_shared_units:
            notes.append("shares the same primer with another amplicon")
        elif any(optimiser.twin_count.get(optimiser.twin.get(cid, -1), 0) > 1 for cid in (forward.cid, reverse.cid)):
            notes.append("primer overlaps another amplicon's primer")
        notes.extend(forward.notes + reverse.notes)
        amplicons.append(dict(unit=unit, pair=pair, forward=forward, reverse=reverse, pool=pool,
                              gc=gc_fraction(sequence), notes=sorted(set(notes))))
    amplicons.sort(key=lambda a: (pool_order(a["pool"]), result.genome.order[a["unit"].chrom], a["forward"].start))

    # ---------------------------------------------------------------- primers
    rows, order_rows, bed_rows = [], [], []
    for a in amplicons:
        for candidate, direction, strand in ((a["forward"], "forward", "+"), (a["reverse"], "reverse", "-")):
            name = f"{a['unit'].name}_{'F' if direction == 'forward' else 'R'}"
            full = full_oligo(candidate.side, candidate.seq, settings)
            rows.append([a["pool"], a["unit"].name, name, direction, candidate.seq, full, len(candidate.seq),
                         f"{candidate.tm:.1f}", f"{100 * candidate.gc:.0f}", candidate.chrom, candidate.start,
                         candidate.end, strand, candidate.tier, f"{candidate.max_variant_frequency:.4f}",
                         f"{candidate.offtarget_load:.2f}", candidate.offtarget_sites,
                         f"{max(0.0, candidate.hairpin_tm):.0f}", f"{max(0.0, candidate.self_dimer_tm):.0f}",
                         f"{candidate.tail_dg:.1f}"])
            order_rows.append([name, full, a["pool"]])
            bed_rows.append((candidate.chrom, candidate.start - 1, candidate.end,
                             f"{a['unit'].name}_{'LEFT' if direction == 'forward' else 'RIGHT'}", a["pool"], strand,
                             candidate.seq))
    paths["primers"] = base + ".primers.tsv"
    write_table(paths["primers"],
                ["pool", "amplicon", "primer", "direction", "sequence", "sequence_to_order", "length",
                 "melting_temperature", "percent_g_and_c", "chrom", "start", "end", "strand", "tier",
                 "highest_variant_frequency", "offtarget_load", "offtarget_sites", "hairpin_melting_temperature",
                 "self_dimer_melting_temperature", "free_energy_against_tails"],
                rows)
    paths["order"] = base + ".order.tsv"
    write_table(paths["order"], ["name", "sequence", "pool"], order_rows)

    # ---------------------------------------------------------------- amplicons
    rows = []
    for a in amplicons:
        unit, forward, reverse = a["unit"], a["forward"], a["reverse"]
        rows.append([unit.name, a["pool"], unit.chrom, forward.start, reverse.end, a["pair"].size,
                     forward.end + 1, reverse.start - 1, f"{100 * a['gc']:.0f}", f"{forward.tm:.1f}",
                     f"{reverse.tm:.1f}", unit.chain_position + 1 if unit.tiled else "",
                     unit.chain_length if unit.tiled else "", unit.fold, ";".join(unit.targets),
                     "; ".join(a["notes"])])
    paths["amplicons"] = base + ".amplicons.tsv"
    write_table(paths["amplicons"],
                ["amplicon", "pool", "chrom", "start", "end", "size", "insert_start", "insert_end",
                 "percent_g_and_c", "melting_temperature_forward", "melting_temperature_reverse",
                 "position_in_chain", "chain_length", "tiling_asked", "targets", "notes"], rows)

    # ---------------------------------------------------------------- coordinate files (BED, 0-based start)
    order = result.genome.order
    paths["primer_bed"] = base + ".primer.bed"
    with open(paths["primer_bed"], "w") as handle:
        for row in sorted(bed_rows, key=lambda r: (order[r[0]], r[1])):
            handle.write("\t".join(map(str, row)) + "\n")
    paths["amplicon_bed"] = base + ".amplicon.bed"
    paths["insert_bed"] = base + ".insert.bed"
    with open(paths["amplicon_bed"], "w") as amplicon_bed, open(paths["insert_bed"], "w") as insert_bed:
        for a in sorted(amplicons, key=lambda a: (order[a["unit"].chrom], a["forward"].start)):
            unit, forward, reverse = a["unit"], a["forward"], a["reverse"]
            amplicon_bed.write(f"{unit.chrom}\t{forward.start - 1}\t{reverse.end}\t{unit.name}\t{a['pool']}\t+\n")
            insert_bed.write(f"{unit.chrom}\t{forward.end}\t{reverse.start - 1}\t{unit.name}\t{a['pool']}\t+\n")

    # ---------------------------------------------------------------- coverage of the targets
    inserts = [(a["unit"].chrom, a["forward"].end + 1, a["reverse"].start - 1) for a in amplicons]
    insert_groups = [a["unit"].group for a in amplicons]
    coverage = covered_bases(result.targets, inserts, groups=insert_groups)
    reached = tiling_reached(result.targets, inserts, groups=insert_groups)
    rows = []
    for (target, covered, gaps), (lowest, enough) in zip(coverage, reached):
        length = target.end - target.start + 1
        rows.append([target.name, target.chrom, target.start, target.end, length, covered,
                     f"{100 * covered / length:.1f}", ",".join(f"{s}-{e}" for s, e in gaps),
                     target.fold, lowest, enough])
    paths["coverage"] = base + ".coverage.tsv"
    write_table(paths["coverage"], ["target", "chrom", "start", "end", "length", "covered_bases",
                                    "covered_percent", "uncovered", "tiling_asked", "lowest_tiling_reached",
                                    "bases_at_tiling_asked"], rows)

    # ---------------------------------------------------------------- failures
    paths["failed"] = base + ".failed.tsv"
    write_table(paths["failed"], ["amplicon", "chrom", "core_start", "core_end", "targets", "reason"],
                [[u.name, u.chrom, u.core_start, u.core_end, ";".join(u.targets), reason]
                 for u, reason in result.failed])

    # ---------------------------------------------------------------- interactions and unintended products
    paths["interactions"] = base + ".interactions.tsv"
    write_table(paths["interactions"],
                ["pool", "primer_with_paired_3_end", "partner", "free_energy_kilocalories_per_mole",
                 "melting_temperature", "strong"],
                [[i.pool, i.first, i.second, cut_two_decimals(i.dg), f"{i.tm:.0f}",
                  "yes" if i.dg <= settings.flag_dimer_dg else ""] for i in result.interactions])
    name_of: Dict[int, List[str]] = defaultdict(list)
    for a in amplicons:
        name_of[a["forward"].cid].append(f"{a['unit'].name}_F")
        name_of[a["reverse"].cid].append(f"{a['unit'].name}_R")
    product_rows = []
    for cid, key in optimiser.selected.items():
        label = optimiser.pool_label(key)
        primer_a = "/".join(name_of[cid])
        # Single-primer inverted-repeat products (cid == other).
        for chrom, start, end, size, _both, locus_weight in result.product_examples.get((cid, cid), ()):
            product_rows.append([label, primer_a, primer_a, chrom, start, end, size,
                                 "off-target", f"{locus_weight:.2f}"])
        # Two-primer products in the same pool.
        for other, _edge_weight in optimiser.edges.get(cid, ()):
            if other > cid and optimiser.selected.get(other) == key:
                primer_b = "/".join(name_of[other])
                for chrom, start, end, size, both_intended, locus_weight in result.product_examples.get((cid, other), ()):
                    product_rows.append([label, primer_a, primer_b, chrom, start, end, size,
                                         "between neighbouring amplicons" if both_intended else "off-target",
                                         f"{locus_weight:.2f}"])
    product_rows.sort(key=lambda r: (r[7], -float(r[8]), r[3], int(r[4])))
    paths["products"] = base + ".products.tsv"
    write_table(paths["products"], ["pool", "primer_a", "primer_b", "chrom", "start", "end", "size", "kind",
                                    "weight"], product_rows)

    paths["settings"] = base + ".settings.txt"
    with open(paths["settings"], "w") as handle:
        handle.write(settings_text(settings))

    # ---------------------------------------------------------------- report
    sizes = [a["pair"].size for a in amplicons]
    tms = [c.tm for a in amplicons for c in (a["forward"], a["reverse"])]
    target_bases = sum(t.end - t.start + 1 for t in result.targets)
    covered_total = sum(c for _, c, _ in coverage)
    incomplete = [t.name for t, c, gaps in coverage if gaps]
    dense_targets = [t for t in result.targets if t.fold > 1]
    dense_bases = sum(t.end - t.start + 1 for t in dense_targets)
    dense_reached = sum(enough for t, (_lowest, enough) in zip(result.targets, reached) if t.fold > 1)
    dense_short = [f"{t.name} ({lowest}-fold)" for t, (lowest, _enough) in zip(result.targets, reached)
                   if t.fold > 1 and lowest < t.fold]
    folds = sorted({t.fold for t in dense_targets})
    tails = shared_segments(settings)
    pools: Dict[str, int] = {}
    for a in amplicons:
        pools[a["pool"]] = pools.get(a["pool"], 0) + 1
    relaxed = [a["unit"].name for a in amplicons if max(a["forward"].tier, a["reverse"].tier) > 0]
    size_relaxed = [a["unit"].name for a in amplicons if a["pair"].size_relaxed]
    tm_relaxed = [a["unit"].name for a in amplicons if a["pair"].tm_relaxed]
    shared_flagged = [a["unit"].name for a in amplicons if any("primer" in n and ("shares" in n or "overlaps" in n)
                                                               for n in a["notes"])]
    risky = [a["unit"].name for a in amplicons if any("binds elsewhere" in n for n in a["notes"])]
    gc_extreme = [a["unit"].name for a in amplicons if a["gc"] > 0.68 or a["gc"] < 0.30]
    with_variant = [a["unit"].name for a in amplicons
                    if max(a["forward"].max_variant_frequency, a["reverse"].max_variant_frequency) > 0]
    offtarget_products = [r for r in product_rows if r[7] == "off-target"]
    neighbour_products = [r for r in product_rows if r[7] != "off-target"]

    def listing(names: List[str], limit: int = 12) -> str:
        if not names:
            return "none"
        shown = ", ".join(names[:limit])
        return shown + (f" and {len(names) - limit} more" if len(names) > limit else "")

    lines = [
        f"nano_pcr {__version__} design report",
        "",
        f"Targets: {len(result.targets)} intervals, {target_bases} bases.",
        f"Amplicons designed: {len(amplicons)} of {len(result.units)} planned. "
        f"Amplicons that could not be designed: {len(result.failed)} ({listing([u.name for u, _ in result.failed])})."
        + (f" Amplicons left out because they were not needed: {len(result.left_out)} "
           f"({listing([u.name for u in result.left_out])})." if result.left_out else ""),
        "Amplicons per pool: " + ", ".join(
            f"pool {pool}: {count}" for pool, count in sorted(pools.items(), key=lambda item: pool_order(item[0]))
        ) + ".",
        f"Amplicon size: smallest {min(sizes)}, median {int(statistics.median(sizes))}, largest {max(sizes)} "
        f"(requested {settings.amplicon_min} to {settings.amplicon_max}).",
        f"Primer melting temperature: lowest {min(tms):.1f}, median {statistics.median(tms):.1f}, "
        f"highest {max(tms):.1f} (requested {settings.tm_min:.1f} to {settings.tm_max:.1f}).",
        f"Target bases lying between primers of at least one amplicon: {covered_total} of {target_bases} "
        f"({100 * covered_total / target_bases:.2f} percent). Targets not fully covered: {listing(incomplete)}.",
    ]
    if dense_targets:
        lines.append(
            f"Increased tiling ({', '.join(str(f) for f in folds)}-fold) was asked for {len(dense_targets)} "
            f"{'target' if len(dense_targets) == 1 else 'targets'} "
            f"with {dense_bases} bases. Bases lying in at least the number of amplicons asked for: {dense_reached} "
            f"({100 * dense_reached / dense_bases:.2f} percent). Targets that fall short: {listing(dense_short)}.")
    if settings.head_forward or settings.head_reverse:
        example = full_oligo("F", "[target-specific part]", settings).replace(
            "[TARGET-SPECIFIC PART]", "[target-specific part]"
        )
        shared_word = "stretch" if len(tails) == 1 else "stretches"
        lines.append(
            "Every primer is ordered with "
            + ("a universal tail and a unique molecular identifier" if settings.umi else "a tail")
            + f" in front of its target-specific part. Forward primers: {example}. "
            + f"Reverse primers: {full_oligo('R', '', settings)}[target-specific part]. "
            + "Letters other than A, C, G and T stand for mixed bases. The fixed parts were included in the dimer "
            + f"calculations ({len(tails)} shared {shared_word} examined against every 3' end).")
    score_desc = (
        "the form in the Olivar software"
        if settings.dimer_score == "olivar"
        else "Equation 2 of the SADDLE paper"
    )
    lines += [
        "",
        "Primer-dimer optimisation.",
        f"Dimer score used: {score_desc}.",
        f"Dimer burden of the pools (arbitrary units): {result.start.dimer:.0f} with the best primer pair of each "
        f"amplicon taken alone, {result.solution.dimer:.0f} after optimisation "
        f"({100 * (1 - result.solution.dimer / max(1e-9, result.start.dimer)):.0f} percent lower).",
        f"Interactions that pair the 3' end of one primer with another primer in the same pool, by nearest-neighbour "
        f"thermodynamics: {result.listed_before} at {settings.report_dimer_dg:.1f} kilocalories per mole or below "
        f"before optimisation and {len(result.interactions)} after; of these, {result.strong_before} before and "
        f"{result.strong_after} after are at {settings.flag_dimer_dg:.1f} kilocalories per mole or below. "
        + (f"Strongest before: {cut_two_decimals(result.strongest_before)}. " if result.listed_before else "")
        + (f"Strongest after: {cut_two_decimals(result.strongest_after)}. " if result.interactions else "")
        + f"Amplicons changed in the final thermodynamic pass: {result.polished_units}.",
        "",
        "Specificity and variants.",
        ("Primers were searched against the whole genome. " if result.specificity_checked
         else "Primers were NOT searched against the genome (no BWA index given). ")
        + f"Predicted off-target products between primers sharing a pool: {len(offtarget_products)}. "
        f"Possible longer products between neighbouring amplicons sharing a pool: {len(neighbour_products)}.",
        f"Amplicons with a primer that also binds elsewhere in the genome: {listing(risky)}.",
        ("Primers were checked against common variants. " if result.variants_checked
         else "Primers were NOT checked against common variants (no variant file given). ")
        + f"Amplicons with a primer over a variant at or above the frequency limit: {listing(with_variant)}.",
        "",
        "Items to look at before ordering.",
        f"Amplicons designed with relaxed primer limits: {listing(relaxed)}.",
        f"Amplicons outside the requested size window: {listing(size_relaxed)}.",
        f"Amplicons with primer melting temperature difference above limit: {listing(tm_relaxed)}.",
        f"Amplicons sharing or overlapping a primer with another amplicon: {listing(shared_flagged)}.",
        f"Amplicons with extreme base composition, which often amplify poorly: {listing(gc_extreme)}.",
    ]
    lines.extend(["", "Notes."] + (result.notes or ["None."]))
    lines.extend(["", f"Run time: {result.seconds:.0f} seconds."])
    paths["report"] = base + ".report.txt"
    with open(paths["report"], "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return paths
