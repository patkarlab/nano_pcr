"""End-to-end orchestration of an RNA fusion-transcript panel design run."""
from __future__ import annotations

import logging
import os
import time
from dataclasses import dataclass
from typing import Dict, List, Optional, Set, Tuple

from ..core.fasta import Genome
from ..core.io_utils import peak_memory_gb, read_fixed_primers, setup_logging
from ..core.pool_thermo import Interaction
from ..core.primer_qc import PrimerEvaluator
from ..core.thermo import Thermo
from ..core.variants import VariantLookup
from .catalog import (
    ControlSpec,
    JunctionSpec,
    TranscriptEntry,
    load_controls_catalog,
    load_fusions_catalog,
    load_transcript_catalog,
    select_junctions,
)
from .config import RnaSettings
from .model import (
    AnchorZone,
    ExpectedProduct,
    RnaCandidate,
    UncoveredJunction,
    evaluate_junction_pair,
    generate_anchor_candidates,
    plan_anchors,
)
from .optimize import JunctionAssignment, RnaOptimiser, plan_junction_pools
from .polish import polish_rna, rna_interactions
from .qc import (
    RtPrimerEntry,
    SyntheticConstruct,
    ValidationMate,
    build_qc_constructs,
    build_rt_primers,
    build_validation_mates,
)
from .specificity import SpecificityResult, evaluate_rna_specificity
from .transcripts import TranscriptDB, load_transcript_db

log = logging.getLogger("nano_pcr")


@dataclass
class ControlAmplicon:
    control_id: str
    gene: str
    tx_id: str
    expression_level: str
    pools: List[str]
    f_anchor_id: str
    r_anchor_id: str
    f_cand: RnaCandidate
    r_cand: RnaCandidate
    spliced_size: int
    intron_bp: int
    expected_sequence: str


@dataclass
class RnaDesignResult:
    settings: RnaSettings
    used_default_tails: bool
    selected_junctions: List[JunctionSpec]
    controls_specs: List[ControlSpec]
    tx_entries: Dict[str, TranscriptEntry]
    tx_db: TranscriptDB
    anchors: List[AnchorZone]
    candidates_by_anchor: Dict[int, List[RnaCandidate]]
    assignments: List[JunctionAssignment]
    optimiser: RnaOptimiser
    spec: SpecificityResult
    expected_products: List[ExpectedProduct]
    control_amplicons: List[ControlAmplicon]
    uncovered: List[UncoveredJunction]
    pool_split_reasons: List[str]
    initial_dimer_loss: float
    after_sa_dimer_loss: float
    final_dimer_loss: float
    polished_anchors: int
    flagged_before_polish: int
    flagged_after_polish: int
    interactions_reported: List[Interaction]
    qc_constructs: List[SyntheticConstruct]
    validation_mates: List[ValidationMate]
    rt_primers: List[RtPrimerEntry]
    seconds: float
    peak_gb: float


def run_rna_design(settings: RnaSettings) -> RnaDesignResult:
    """Run the full RNA fusion-transcript primer design pipeline."""
    t0 = time.monotonic()
    used_default_tails = settings.apply_umi_defaults()
    settings.validate()

    os.makedirs(settings.output_directory, exist_ok=True)
    setup_logging(settings.output_directory, settings.prefix)
    log.info("Starting RNA fusion panel design (panel=%s, umi=%s)", settings.panel, "yes" if settings.umi else "no")

    tx_entries = load_transcript_catalog(settings.transcripts)
    all_junctions = load_fusions_catalog(settings.fusions)
    selected_junctions = select_junctions(all_junctions, settings)
    controls_specs = load_controls_catalog(settings.controls) if settings.include_controls else []
    fixed_primers = read_fixed_primers(settings.fixed_primers)

    log.info("Selected %d fusion junctions across %d distinct gene pairs",
             len(selected_junctions), len({j.pair_label for j in selected_junctions}))

    genome = Genome(settings.genome)
    variant_lookup: Optional[VariantLookup] = None
    try:
        wanted_tx = (
            {j.tx5 for j in selected_junctions}
            | {j.tx3 for j in selected_junctions}
            | {c.tx_id for c in controls_specs}
        )
        tx_db = load_transcript_db(
            settings.gff3,
            genome,
            wanted_accessions=wanted_tx,
            include_all_for_transcriptome=settings.check_transcriptome,
        )
        log.info("Loaded %d spliced transcripts from %s", len(tx_db.by_id), settings.gff3)

        if settings.variants:
            variant_lookup = VariantLookup(settings)

        anchors, jmap, uncovered_initial = plan_anchors(
            selected_junctions, controls_specs, tx_entries, tx_db, settings
        )
        log.info("Planned %d primer anchor zones (%d controls)",
                 len(anchors), sum(1 for a in anchors if a.is_control))

        thermo = Thermo(settings)
        evaluator = PrimerEvaluator(settings, thermo)
        candidates_by_anchor = generate_anchor_candidates(
            anchors, tx_db, thermo, evaluator, variant_lookup, settings
        )
        total_cands = sum(len(v) for v in candidates_by_anchor.values())
        log.info("Generated %d candidate primers across %d anchors", total_cands, len(anchors))

        spec = evaluate_rna_specificity(
            anchors, candidates_by_anchor, tx_entries, tx_db, genome, settings
        )
        if spec.hard_conflicts:
            log.info("Detected %d hard wild-type transcript conflicts between anchors", len(spec.hard_conflicts))

        assignments, uncovered_cand, num_pools, pool_split_reasons = plan_junction_pools(
            selected_junctions, anchors, jmap, candidates_by_anchor, tx_db, spec, settings
        )
        uncovered = uncovered_initial + uncovered_cand
        log.info("Assigned %d junctions across %d RNA pool(s); %d uncovered",
                 len(assignments), num_pools, len(uncovered))

        optimiser = RnaOptimiser(
            anchors=anchors,
            candidates_by_anchor=candidates_by_anchor,
            assignments=assignments,
            num_pools=num_pools,
            tx_db=tx_db,
            spec=spec,
            fixed_primers=fixed_primers,
            settings=settings,
        )
        initial_dimer, after_sa_dimer = optimiser.optimise()

        before_flagged = rna_interactions(optimiser, thermo, settings.flag_dimer_dg, settings.threads)
        polished_count = polish_rna(optimiser, thermo, settings)
        after_flagged = rna_interactions(optimiser, thermo, settings.flag_dimer_dg, settings.threads)
        reported_interactions = rna_interactions(optimiser, thermo, settings.report_dimer_dg, settings.threads)
        final_dimer = sum(b.loss for b in optimiser.burdens)

        # Enumerate all primary and in-tube co-amplified stepped products across pools.
        expected_products = _collect_expected_products(selected_junctions, assignments, jmap, optimiser, tx_db, settings)
        # Verify every assigned junction actually produced a primary product; if any fell back, record accurately.
        covered_primary_ids = {ep.junction_id for ep in expected_products if ep.product_role == "primary"}
        already_uncovered_ids = {u.junction_id for u in uncovered}
        for junc in selected_junctions:
            if junc.junction_id not in covered_primary_ids and junc.junction_id not in already_uncovered_ids:
                win_s = f"{settings.amplicon_min}..{settings.amplicon_max}"
                uncovered.append(
                    UncoveredJunction(
                        junc.junction_id, junc.fusion_id, junc.pair_label,
                        junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
                        f"chosen anchor pair produced no primary amplicon inside {win_s} bp",
                    )
                )

        control_amplicons = _collect_control_amplicons(controls_specs, optimiser, tx_db)
        qc_constructs = build_qc_constructs(optimiser, tx_db, settings)
        validation_mates = build_validation_mates(optimiser, tx_db, thermo, settings)
        rt_primers = build_rt_primers(optimiser, tx_db, thermo, settings)

        elapsed = time.monotonic() - t0
        return RnaDesignResult(
            settings=settings,
            used_default_tails=used_default_tails,
            selected_junctions=selected_junctions,
            controls_specs=controls_specs,
            tx_entries=tx_entries,
            tx_db=tx_db,
            anchors=anchors,
            candidates_by_anchor=candidates_by_anchor,
            assignments=assignments,
            optimiser=optimiser,
            spec=spec,
            expected_products=expected_products,
            control_amplicons=control_amplicons,
            uncovered=uncovered,
            pool_split_reasons=pool_split_reasons,
            initial_dimer_loss=initial_dimer,
            after_sa_dimer_loss=after_sa_dimer,
            final_dimer_loss=final_dimer,
            polished_anchors=polished_count,
            flagged_before_polish=len(before_flagged),
            flagged_after_polish=len(after_flagged),
            interactions_reported=reported_interactions,
            qc_constructs=qc_constructs,
            validation_mates=validation_mates,
            rt_primers=rt_primers,
            seconds=elapsed,
            peak_gb=peak_memory_gb(),
        )
    finally:
        if variant_lookup is not None:
            variant_lookup.close()
        genome.close()


def _collect_expected_products(
    selected_junctions: List[JunctionSpec],
    assignments: List[JunctionAssignment],
    jmap: Dict[str, Tuple[List[int], List[int]]],
    optimiser: RnaOptimiser,
    tx_db: TranscriptDB,
    settings: RnaSettings,
) -> List[ExpectedProduct]:
    asgn_by_id = {a.junc.junction_id: a for a in assignments}
    products: List[ExpectedProduct] = []

    # Map pool -> active F anchors and active R/R_PTD anchors.
    pool_anchors: Dict[int, set] = {p: set() for p in range(optimiser.num_pools)}
    for idx in optimiser.active_anchors:
        for p in optimiser.pools_of_anchor[idx]:
            pool_anchors[p].add(idx)

    for junc in selected_junctions:
        if junc.junction_id not in jmap or junc.junction_id not in asgn_by_id:
            continue
        primary_asgn = asgn_by_id[junc.junction_id]
        f_list, r_list = jmap[junc.junction_id]
        seen_keys: Set[Tuple[int, int, int]] = set()

        # Check primary assigned pool first, then any other pool where stepped anchors coexist.
        pool_order = [primary_asgn.pool_idx] + [p for p in range(optimiser.num_pools) if p != primary_asgn.pool_idx]
        for p in pool_order:
            present = pool_anchors[p]
            for fi in f_list:
                if fi not in present:
                    continue
                for ri in r_list:
                    if ri not in present:
                        continue
                    if (p, fi, ri) in seen_keys:
                        continue
                    seen_keys.add((p, fi, ri))
                    fc = optimiser.chosen_candidate(fi)
                    rc = optimiser.chosen_candidate(ri)
                    ev = evaluate_junction_pair(junc, tx_db, fc, rc, settings)
                    if ev is None:
                        continue
                    size, smin, smax, d5, d3, p_role, seq = ev
                    # Only mark primary on the assigned primary anchor pair (or if primary window is met in that pool).
                    is_designated = (
                        p == primary_asgn.pool_idx
                        and fi == primary_asgn.primary_f_anchor
                        and ri == primary_asgn.primary_r_anchor
                    )
                    final_role = "primary" if (p_role == "primary" and is_designated) else (
                        "primary" if (p_role == "primary" and not any(
                            ep.junction_id == junc.junction_id and ep.product_role == "primary" for ep in products
                        )) else "co_amplified"
                    )
                    notes: List[str] = []
                    if junc.background_note:
                        notes.append(junc.background_note)
                    if len(fc.declared_genes) > 1:
                        notes.append("5p_paralog:" + ",".join(fc.declared_genes))
                    if len(rc.declared_genes) > 1:
                        notes.append("3p_paralog:" + ",".join(rc.declared_genes))
                    products.append(
                        ExpectedProduct(
                            junction_id=junc.junction_id,
                            fusion_id=junc.fusion_id,
                            pair_label=junc.pair_label,
                            junction_class=junc.junction_class,
                            pool=optimiser.pool_label(p),
                            f_anchor_id=optimiser.anchors_by_idx[fi].anchor_id,
                            r_anchor_id=optimiser.anchors_by_idx[ri].anchor_id,
                            f_cid=fc.cid,
                            r_cid=rc.cid,
                            product_role=final_role,
                            size=size,
                            size_min=smin,
                            size_max=smax,
                            offset_5p=d5,
                            offset_3p=d3,
                            expected_sequence=seq,
                            tm_diff=abs(fc.cand.tm - rc.cand.tm),
                            notes="; ".join(notes),
                        )
                    )

    return products


def _collect_control_amplicons(
    controls_specs: List[ControlSpec],
    optimiser: RnaOptimiser,
    tx_db: TranscriptDB,
) -> List[ControlAmplicon]:
    spec_by_id = {c.control_id: c for c in controls_specs}
    amps: List[ControlAmplicon] = []
    for fi, ri in optimiser.control_pairs:
        anc_f = optimiser.anchors_by_idx[fi]
        cspec = spec_by_id.get(anc_f.control_id)
        if cspec is None:
            continue
        fc = optimiser.chosen_candidate(fi)
        rc = optimiser.chosen_candidate(ri)
        tx = tx_db.resolve(anc_f.tx_id)
        spliced_seq = tx.seq[fc.tx_start - 1:rc.tx_end]
        intron_bp = tx.genomic_intron_span(fc.tx_end, rc.tx_start)
        shared_pools = sorted(set(optimiser.pools_of_anchor[fi]) & set(optimiser.pools_of_anchor[ri]))
        amps.append(
            ControlAmplicon(
                control_id=cspec.control_id,
                gene=cspec.gene,
                tx_id=tx.tx_id,
                expression_level=cspec.expression_level,
                pools=[optimiser.pool_label(p) for p in shared_pools],
                f_anchor_id=anc_f.anchor_id,
                r_anchor_id=optimiser.anchors_by_idx[ri].anchor_id,
                f_cand=fc,
                r_cand=rc,
                spliced_size=len(spliced_seq),
                intron_bp=intron_bp,
                expected_sequence=spliced_seq,
            )
        )
    return amps
