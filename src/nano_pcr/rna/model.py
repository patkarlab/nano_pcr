"""Anchor-zone planning, spliced-transcript candidate primer generation, and expected product modelling."""
from __future__ import annotations

import logging
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

from ..core.primer_qc import NUMBER_OF_TIERS, Candidate, PrimerEvaluator
from ..core.seq import reverse_complement
from ..core.thermo import Thermo
from ..core.variants import VariantLookup
from .catalog import ControlSpec, JunctionSpec, TranscriptEntry
from .config import RnaSettings
from .transcripts import SplicedTranscript, TranscriptDB

log = logging.getLogger("nano_pcr")


@dataclass
class AnchorZone:
    index: int
    anchor_id: str
    gene: str
    tx_id: str
    role: str                          # "F", "R", "R_PTD", "CTRL_F", "CTRL_R", "RT_OUTER"
    side: str                          # "F" or "R"
    tx_lo: int                         # 1-based inclusive transcript start of search window
    tx_hi: int                         # 1-based inclusive transcript end of search window
    opt_tx_pos: int                    # ideal 5'-end position (f_start for F, r_end for R)
    junction_ids: List[str] = field(default_factory=list)
    is_control: bool = False
    control_id: str = ""
    paralog_family: str = ""
    excluded_tx_spans: List[Tuple[int, int]] = field(default_factory=list)


@dataclass
class RnaCandidate:
    cand: Candidate                    # core Candidate (chrom=tx_id, start=tx_start, end=tx_end on spliced mRNA)
    anchor_index: int
    anchor_id: str
    gene: str
    tx_id: str
    role: str
    tx_start: int                      # 1-based inclusive on spliced transcript
    tx_end: int                        # 1-based inclusive on spliced transcript
    exons: List[int]                   # 1-based exon numbers spanned
    genomic_blocks: List[Tuple[str, int, int]]
    strand: str
    declared_genes: List[str] = field(default_factory=list)
    declared_transcripts: List[str] = field(default_factory=list)
    tx_offtarget_load: float = 0.0
    tx_offtarget_sites: int = 0
    gdna_offtarget_load: float = 0.0
    gdna_offtarget_sites: int = 0

    @property
    def cid(self) -> int:
        return self.cand.cid

    @property
    def side(self) -> str:
        return self.cand.side

    @property
    def seq(self) -> str:
        return self.cand.seq

    @property
    def spans_splice_junction(self) -> bool:
        return len(self.genomic_blocks) > 1

    def genomic_blocks_str(self) -> str:
        return ";".join(f"{c}:{lo}-{hi}({self.strand})" for c, lo, hi in self.genomic_blocks)


@dataclass
class ExpectedProduct:
    junction_id: str
    fusion_id: str
    pair_label: str
    junction_class: str
    pool: str
    f_anchor_id: str
    r_anchor_id: str
    f_cid: int
    r_cid: int
    product_role: str                  # "primary" or "co_amplified"
    size: int                          # canonical expected size
    size_min: int                      # min size (differs from size_max for exonic_breakpoint_zone)
    size_max: int                      # max size
    offset_5p: int                     # 1-based index of last 5'-partner base in expected_sequence
    offset_3p: int                     # bases contributed by 3' partner
    expected_sequence: str
    tm_diff: float
    notes: str = ""


@dataclass
class UncoveredJunction:
    junction_id: str
    fusion_id: str
    pair_label: str
    gene5: str
    tx5: str
    exon5: int
    gene3: str
    tx3: str
    exon3: int
    reason: str


@dataclass
class _JunctionWindowReq:
    junc: JunctionSpec
    tx5: SplicedTranscript
    tx3: SplicedTranscript
    bp5: int                           # 1-based transcript position of 5' donor end
    bp3_min: int                       # earliest 1-based transcript position of 3' acceptor start
    bp3_max: int                       # latest 1-based transcript position of 3' acceptor start
    f_start_lo: int
    f_start_hi: int
    f_start_opt: int
    r_end_lo: int
    r_end_hi: int
    r_end_opt: int
    excluded3: Optional[Tuple[int, int]] = None


def _compute_junction_req(
    junc: JunctionSpec,
    tx_db: TranscriptDB,
    settings: RnaSettings,
    min_chimeric_f_start_by_tx: Dict[str, int],
) -> Tuple[Optional[_JunctionWindowReq], Optional[UncoveredJunction]]:
    try:
        tx5 = tx_db.resolve(junc.tx5)
        tx3 = tx_db.resolve(junc.tx3)
    except KeyError as err:
        return None, UncoveredJunction(
            junc.junction_id, junc.fusion_id, junc.pair_label,
            junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3, str(err),
        )
    if not (1 <= junc.exon5 <= tx5.exon_count) or not (1 <= junc.exon3 <= tx3.exon_count):
        return None, UncoveredJunction(
            junc.junction_id, junc.fusion_id, junc.pair_label,
            junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
            f"exon number out of bounds ({tx5.tx_id} has {tx5.exon_count}, {tx3.tx_id} has {tx3.exon_count})",
        )

    ex5 = tx5.get_exon(junc.exon5)
    ex3 = tx3.get_exon(junc.exon3)
    bp5 = ex5.tx_end
    margin = settings.junction_margin
    lmin = settings.length_min

    if junc.junction_class == "exonic_breakpoint_zone":
        z_lo = max(1, junc.exonic_zone3_lo)
        z_hi = max(z_lo, junc.exonic_zone3_hi)
        bp3_min = ex3.tx_start + z_lo - 1
        bp3_max = min(ex3.tx_end, ex3.tx_start + z_hi - 1)
        excluded3 = (bp3_min, bp3_max)
        delta = (bp3_max - bp3_min) + max(0, junc.cryptic_insertion_max)
    else:
        bp3_min = ex3.tx_start
        bp3_max = ex3.tx_start
        excluded3 = None
        delta = 0

    d5_phys_min = margin + lmin
    d5_phys_max = bp5
    d3_phys_min = margin + lmin
    d3_phys_max = tx3.length - bp3_max + 1

    if d5_phys_max < d5_phys_min or d3_phys_max < d3_phys_min:
        return None, UncoveredJunction(
            junc.junction_id, junc.fusion_id, junc.pair_label,
            junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
            "insufficient spliced sequence flanking junction for primer and junction_margin",
        )

    w_min = settings.amplicon_min
    w_max = max(w_min, settings.amplicon_max - delta)
    if settings.amplicon_max - delta < w_min:
        # Exonic zone + cryptic insertion wider than window width: target midpoint around amplicon_size.
        w_max = w_min + 40

    if junc.junction_class == "itd_ptd":
        span_wt = bp5 - bp3_min + 1
        # Enforce r_end < f_start on linear wild-type mRNA (d5 + d3 <= span_wt - lmin).
        max_sum = span_wt - lmin - 4
        if max_sum < w_min:
            return None, UncoveredJunction(
                junc.junction_id, junc.fusion_id, junc.pair_label,
                junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
                f"PTD duplicated span ({span_wt} bp) < amplicon_min ({w_min} bp) under divergent orientation",
            )
        w_max = min(w_max, max_sum)
        # If this gene also has 5' chimeric anchors, prefer capping R_PTD upstream of the 5'-most F anchor
        # so 5' chimeric F primers and R_PTD coexist in 1 single tube without amplifying wild-type mRNA.
        chim_f_min = min_chimeric_f_start_by_tx.get(tx3.tx_id)
        if chim_f_min is not None:
            safe_d3_cap = chim_f_min - lmin - 4 - bp3_max + 1
            if safe_d3_cap >= d3_phys_min and safe_d3_cap + min(d5_phys_max, w_max - d3_phys_min) >= w_min:
                d3_phys_max = min(d3_phys_max, safe_d3_cap)

    if d5_phys_max + d3_phys_max < w_min or d5_phys_min + d3_phys_min > settings.amplicon_max:
        ach_s = f"{d5_phys_min + d3_phys_min}..{d5_phys_max + d3_phys_max}"
        return None, UncoveredJunction(
            junc.junction_id, junc.fusion_id, junc.pair_label,
            junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
            f"achievable product sizes ({ach_s} bp) miss window {w_min}..{settings.amplicon_max}",
        )

    half_lo = w_min // 2
    half_hi = w_max // 2
    # Start symmetric, then shift if either side is short (e.g. P2RY8 exon 1 or short 3' terminal exon).
    if d5_phys_max < half_lo + 25:
        d5_hi = d5_phys_max
        d5_lo = max(d5_phys_min, d5_hi - 70)
        d3_lo = max(d3_phys_min, w_min - d5_lo)
        d3_hi = min(d3_phys_max, w_max - d5_hi)
        if d3_lo > d3_hi:
            d3_lo = max(d3_phys_min, w_min - d5_hi)
            d3_hi = min(d3_phys_max, w_max - d5_lo)
    elif d3_phys_max < half_lo + 25:
        d3_hi = d3_phys_max
        d3_lo = max(d3_phys_min, d3_hi - 70)
        d5_lo = max(d5_phys_min, w_min - d3_lo)
        d5_hi = min(d5_phys_max, w_max - d3_hi)
        if d5_lo > d5_hi:
            d5_lo = max(d5_phys_min, w_min - d3_hi)
            d5_hi = min(d5_phys_max, w_max - d3_lo)
    else:
        d5_lo = max(d5_phys_min, half_lo)
        d5_hi = min(d5_phys_max, half_hi)
        if d5_lo > d5_hi:
            d5_lo = max(d5_phys_min, min(d5_phys_max - 30, half_lo))
            d5_hi = d5_phys_max
        d3_lo = max(d3_phys_min, w_min - d5_lo)
        d3_hi = min(d3_phys_max, w_max - d5_hi)
        if d3_lo > d3_hi:
            # Rebalance symmetrically inside w_min..w_max
            mid_3 = max(d3_phys_min, min(d3_phys_max, (w_min + w_max) // 4))
            d3_lo = max(d3_phys_min, mid_3 - 40)
            d3_hi = min(d3_phys_max, mid_3 + 40)
            d5_lo = max(d5_phys_min, w_min - d3_lo)
            d5_hi = min(d5_phys_max, w_max - d3_hi)
            if d5_lo > d5_hi:
                d5_lo = max(d5_phys_min, w_min - d3_hi)
                d5_hi = min(d5_phys_max, w_max - d3_lo)

    f_start_lo = max(1, bp5 - d5_hi + 1)
    f_start_hi = min(bp5 - margin - lmin + 1, bp5 - d5_lo + 1)
    if f_start_lo > f_start_hi:
        return None, UncoveredJunction(
            junc.junction_id, junc.fusion_id, junc.pair_label,
            junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
            "5' primer search interval collapsed under window constraints",
        )
    f_start_opt = (f_start_lo + f_start_hi) // 2

    r_end_lo = max(bp3_max + margin + lmin - 1, bp3_max + d3_lo - 1)
    r_end_hi = min(tx3.length, bp3_max + d3_hi - 1)
    if r_end_lo > r_end_hi:
        return None, UncoveredJunction(
            junc.junction_id, junc.fusion_id, junc.pair_label,
            junc.gene5, junc.tx5, junc.exon5, junc.gene3, junc.tx3, junc.exon3,
            "3' primer search interval collapsed under window constraints",
        )
    r_end_opt = (r_end_lo + r_end_hi) // 2

    return _JunctionWindowReq(
        junc=junc,
        tx5=tx5,
        tx3=tx3,
        bp5=bp5,
        bp3_min=bp3_min,
        bp3_max=bp3_max,
        f_start_lo=f_start_lo,
        f_start_hi=f_start_hi,
        f_start_opt=f_start_opt,
        r_end_lo=r_end_lo,
        r_end_hi=r_end_hi,
        r_end_opt=r_end_opt,
        excluded3=excluded3,
    ), None


def _stab_intervals(
    items: List[Tuple[str, int, int, int, Optional[Tuple[int, int]]]],
    side: str,
    tx_len: int,
    settings: RnaSettings,
) -> List[Tuple[int, int, int, List[str], List[Tuple[int, int]]]]:
    """Greedy 1D interval stabbing (exact minimum anchor count for 1D intervals).
    Each item is (junction_id, pos_lo, pos_hi, pos_opt, excluded_span), where `pos` is `f_start` (for F)
    or `r_end` (for R). Require at least `min_overlap` bases of primer-position freedom per cluster."""
    min_width = 25
    ordered = sorted(items, key=lambda it: (it[2], it[1]))
    clusters: List[Tuple[int, int, int, List[str], List[Tuple[int, int]]]] = []
    used = [False] * len(ordered)

    for idx, (_jid, lo, hi, _opt, _excl) in enumerate(ordered):
        if used[idx]:
            continue
        cur_lo, cur_hi = lo, hi
        members = [idx]
        used[idx] = True
        for jdx in range(idx + 1, len(ordered)):
            if used[jdx]:
                continue
            n_lo = max(cur_lo, ordered[jdx][1])
            n_hi = min(cur_hi, ordered[jdx][2])
            if n_hi - n_lo + 1 >= min_width or (n_lo <= n_hi and cur_hi - cur_lo < min_width):
                cur_lo, cur_hi = n_lo, n_hi
                members.append(jdx)
                used[jdx] = True

        jids = [ordered[m][0] for m in members]
        excls = [ordered[m][4] for m in members if ordered[m][4] is not None]  # type: ignore[misc]
        opt_avg = round(sum(ordered[m][3] for m in members) / len(members))
        opt_pos = max(cur_lo, min(cur_hi, opt_avg))
        # Convert f_start / r_end range into full transcript search window [tx_lo, tx_hi] covering primer bodies.
        if side == "F":
            tx_lo = max(1, cur_lo)
            tx_hi = min(tx_len, cur_hi + settings.length_max - 1)
        else:
            tx_lo = max(1, cur_lo - settings.length_max + 1)
            tx_hi = min(tx_len, cur_hi)
        clusters.append((tx_lo, tx_hi, opt_pos, jids, excls))

    return clusters


def plan_anchors(
    junctions: Sequence[JunctionSpec],
    controls: Sequence[ControlSpec],
    tx_entries: Dict[str, TranscriptEntry],
    tx_db: TranscriptDB,
    settings: RnaSettings,
) -> Tuple[List[AnchorZone], Dict[str, Tuple[List[int], List[int]]], List[UncoveredJunction]]:
    """Plan minimal stepped AnchorZones for all selected junctions and endogenous controls.

    Returns `(anchors, junction_anchor_map, uncovered)` where `junction_anchor_map[junction_id]`
    holds `(f_anchor_indices, r_anchor_indices)`.
    """
    # Pass 1: estimate earliest chimeric 5' F start per transcript so PTD R_PTD anchors stay upstream of it.
    min_chimeric_f: Dict[str, int] = {}
    for junc in junctions:
        if junc.junction_class == "itd_ptd":
            continue
        try:
            tx5 = tx_db.resolve(junc.tx5)
            if 1 <= junc.exon5 <= tx5.exon_count:
                bp5 = tx5.get_exon(junc.exon5).tx_end
                est_lo = max(1, bp5 - (settings.amplicon_max // 2) + 1)
                if tx5.tx_id not in min_chimeric_f or est_lo < min_chimeric_f[tx5.tx_id]:
                    min_chimeric_f[tx5.tx_id] = est_lo
        except KeyError:
            continue

    reqs: List[_JunctionWindowReq] = []
    uncovered: List[UncoveredJunction] = []
    for junc in junctions:
        req, unc = _compute_junction_req(junc, tx_db, settings, min_chimeric_f)
        if unc is not None:
            uncovered.append(unc)
        elif req is not None:
            reqs.append(req)

    # Group 5' F requirements by tx5.tx_id (shared across chimeric 5' fusions AND itd_ptd of that gene!).
    f_groups: Dict[str, List[Tuple[str, int, int, int, Optional[Tuple[int, int]]]]] = defaultdict(list)
    # Group 3' R requirements by (tx3.tx_id, role) where role is "R" or "R_PTD".
    r_groups: Dict[Tuple[str, str], List[Tuple[str, int, int, int, Optional[Tuple[int, int]]]]] = defaultdict(list)

    for req in reqs:
        jid = req.junc.junction_id
        f_groups[req.tx5.tx_id].append((jid, req.f_start_lo, req.f_start_hi, req.f_start_opt, None))
        r_role = "R_PTD" if req.junc.junction_class == "itd_ptd" else "R"
        r_groups[(req.tx3.tx_id, r_role)].append((jid, req.r_end_lo, req.r_end_hi, req.r_end_opt, req.excluded3))

    anchors: List[AnchorZone] = []
    junction_f_anchors: Dict[str, List[int]] = defaultdict(list)
    junction_r_anchors: Dict[str, List[int]] = defaultdict(list)

    def _paralog_of(tx_id: str, gene: str) -> str:
        if tx_id in tx_entries and tx_entries[tx_id].paralog_family:
            return tx_entries[tx_id].paralog_family
        for entry in tx_entries.values():
            if entry.gene == gene and entry.paralog_family:
                return entry.paralog_family
        return ""

    for tx_id in sorted(f_groups):
        tx = tx_db.resolve(tx_id)
        clusters = _stab_intervals(f_groups[tx_id], "F", tx.length, settings)
        for step_num, (tx_lo, tx_hi, opt_pos, jids, excls) in enumerate(clusters, 1):
            idx = len(anchors)
            aid = f"{tx.gene}_F{step_num}" if len(clusters) > 1 else f"{tx.gene}_F"
            anchors.append(
                AnchorZone(
                    index=idx,
                    anchor_id=aid,
                    gene=tx.gene,
                    tx_id=tx.tx_id,
                    role="F",
                    side="F",
                    tx_lo=tx_lo,
                    tx_hi=tx_hi,
                    opt_tx_pos=opt_pos,
                    junction_ids=jids,
                    paralog_family=_paralog_of(tx.tx_id, tx.gene),
                    excluded_tx_spans=excls,
                )
            )
            for jid in jids:
                junction_f_anchors[jid].append(idx)

    for tx_id, r_role in sorted(r_groups):
        tx = tx_db.resolve(tx_id)
        clusters = _stab_intervals(r_groups[(tx_id, r_role)], "R", tx.length, settings)
        prefix_tag = "PTD_R" if r_role == "R_PTD" else "R"
        for step_num, (tx_lo, tx_hi, opt_pos, jids, excls) in enumerate(clusters, 1):
            idx = len(anchors)
            aid = f"{tx.gene}_{prefix_tag}{step_num}" if len(clusters) > 1 else f"{tx.gene}_{prefix_tag}"
            anchors.append(
                AnchorZone(
                    index=idx,
                    anchor_id=aid,
                    gene=tx.gene,
                    tx_id=tx.tx_id,
                    role=r_role,
                    side="R",
                    tx_lo=tx_lo,
                    tx_hi=tx_hi,
                    opt_tx_pos=opt_pos,
                    junction_ids=jids,
                    paralog_family=_paralog_of(tx.tx_id, tx.gene),
                    excluded_tx_spans=excls,
                )
            )
            for jid in jids:
                junction_r_anchors[jid].append(idx)

    # Also record secondary stepped anchor pairs on multi-anchor transcripts so co-amplified stepped products
    # are tracked accurately.
    f_by_tx: Dict[str, List[int]] = defaultdict(list)
    r_by_tx_role: Dict[Tuple[str, str], List[int]] = defaultdict(list)
    for anc in anchors:
        if anc.role == "F":
            f_by_tx[anc.tx_id].append(anc.index)
        elif anc.role in ("R", "R_PTD"):
            r_by_tx_role[(anc.tx_id, anc.role)].append(anc.index)

    jmap: Dict[str, Tuple[List[int], List[int]]] = {}
    for req in reqs:
        jid = req.junc.junction_id
        r_role = "R_PTD" if req.junc.junction_class == "itd_ptd" else "R"
        f_list = list(dict.fromkeys(junction_f_anchors[jid] + f_by_tx[req.tx5.tx_id]))
        r_list = list(dict.fromkeys(junction_r_anchors[jid] + r_by_tx_role[(req.tx3.tx_id, r_role)]))
        jmap[jid] = (f_list, r_list)

    # Plan intron-spanning endogenous controls.
    if settings.include_controls:
        for ctrl in controls:
            try:
                tx = tx_db.resolve(ctrl.tx_id)
            except KeyError:
                log.warning("Control transcript %s (%s) not in annotation; skipping control", ctrl.tx_id, ctrl.gene)
                continue
            if not (1 <= ctrl.exon_f < ctrl.exon_r <= tx.exon_count):
                log.warning("Control %s exons %d->%d out of range for %s; skipping",
                            ctrl.control_id, ctrl.exon_f, ctrl.exon_r, tx.tx_id)
                continue
            ex_f = tx.get_exon(ctrl.exon_f)
            ex_r = tx.get_exon(ctrl.exon_r)
            intron_bp = tx.genomic_intron_span(ex_f.tx_end, ex_r.tx_start)
            req_intron = max(settings.min_control_intron, ctrl.min_intron_bp)
            if intron_bp < req_intron:
                log.warning("Control %s intron span (%d bp) < %d bp; skipping", ctrl.control_id, intron_bp, req_intron)
                continue

            # Aim for spliced control amplicon around settings.amplicon_size inside [amplicon_min, amplicon_max].
            # Place F inside/around ex_f and R inside/around ex_r while preserving the >= req_intron span!
            # Keeping f_end <= ex_f.tx_end and r_start >= ex_r.tx_start guarantees genomic intron >= intron_bp!
            base_span = ex_r.tx_start - ex_f.tx_end - 1
            rem_min = max(2 * settings.length_min + 10, settings.amplicon_min - base_span)
            rem_max = max(rem_min + 20, settings.amplicon_max - base_span)
            half_lo = max(settings.length_min, rem_min // 2)
            half_hi = max(half_lo + 25, rem_max // 2)

            f_lo = max(1, ex_f.tx_end - half_hi + 1)
            f_hi = ex_f.tx_end
            r_lo = ex_r.tx_start
            r_hi = min(tx.length, ex_r.tx_start + half_hi - 1)
            if r_hi - f_lo + 1 < settings.amplicon_min:
                extra = settings.amplicon_min - (r_hi - f_lo + 1) + 40
                f_lo = max(1, f_lo - extra // 2)
                r_hi = min(tx.length, r_hi + (extra - extra // 2))

            idx_f = len(anchors)
            anchors.append(
                AnchorZone(
                    index=idx_f,
                    anchor_id=f"CTRL_{ctrl.gene}_F",
                    gene=ctrl.gene,
                    tx_id=tx.tx_id,
                    role="CTRL_F",
                    side="F",
                    tx_lo=f_lo,
                    tx_hi=f_hi,
                    opt_tx_pos=(f_lo + max(f_lo, f_hi - settings.length_min)) // 2,
                    is_control=True,
                    control_id=ctrl.control_id,
                )
            )
            idx_r = len(anchors)
            anchors.append(
                AnchorZone(
                    index=idx_r,
                    anchor_id=f"CTRL_{ctrl.gene}_R",
                    gene=ctrl.gene,
                    tx_id=tx.tx_id,
                    role="CTRL_R",
                    side="R",
                    tx_lo=r_lo,
                    tx_hi=r_hi,
                    opt_tx_pos=(min(r_hi, r_lo + settings.length_min) + r_hi) // 2,
                    is_control=True,
                    control_id=ctrl.control_id,
                )
            )

    return anchors, jmap, uncovered


def generate_anchor_candidates(
    anchors: Sequence[AnchorZone],
    tx_db: TranscriptDB,
    thermo: Thermo,
    evaluator: PrimerEvaluator,
    variant_lookup: Optional[VariantLookup],
    settings: RnaSettings,
) -> Dict[int, List[RnaCandidate]]:
    """Generate tiered candidate primers on spliced transcripts and lift coordinates to genomic exon blocks."""
    tx_variants_cache: Dict[str, List[Tuple[int, int, float]]] = {}
    result: Dict[int, List[RnaCandidate]] = {}

    for anchor in anchors:
        tx = tx_db.resolve(anchor.tx_id)
        if tx.tx_id not in tx_variants_cache:
            tx_variants_cache[tx.tx_id] = tx.project_variants(variant_lookup)
        tx_vars = tx_variants_cache[tx.tx_id]

        chosen_tier_cands: List[RnaCandidate] = []
        seen_seqs: Set[str] = set()

        for tier in range(NUMBER_OF_TIERS):
            lim = evaluator.limits[tier]
            lmin = lim.length_min
            lmax = settings.length_max
            tier_found: List[RnaCandidate] = []

            for start in range(anchor.tx_lo, anchor.tx_hi - lmin + 2):
                for length in range(lmin, lmax + 1):
                    end = start + length - 1
                    if end > anchor.tx_hi:
                        break
                    if any(start <= ex_hi and end >= ex_lo for ex_lo, ex_hi in anchor.excluded_tx_spans):
                        continue
                    sub_raw = tx.raw_seq[start - 1:end]
                    primer_raw = sub_raw if anchor.side == "F" else reverse_complement(sub_raw)
                    seq_up = primer_raw.upper()
                    if seq_up in seen_seqs or "N" in seq_up:
                        continue
                    tm = thermo.tm(seq_up)
                    if not (lim.tm_min <= tm <= lim.tm_max):
                        continue
                    core_cand = evaluator.evaluate(
                        anchor.index, tx.tx_id, anchor.side, primer_raw, start, end, tm, tier, tx_vars
                    )
                    if core_cand is None:
                        continue
                    pos_anchor = start if anchor.side == "F" else end
                    pos_pen = 0.015 * abs(pos_anchor - anchor.opt_tx_pos)
                    core_cand.penalty += pos_pen
                    blocks = tx.tx_to_genomic_blocks(start, end)
                    exons = tx.exons_spanned(start, end)
                    seen_seqs.add(seq_up)
                    tier_found.append(
                        RnaCandidate(
                            cand=core_cand,
                            anchor_index=anchor.index,
                            anchor_id=anchor.anchor_id,
                            gene=anchor.gene,
                            tx_id=tx.tx_id,
                            role=anchor.role,
                            tx_start=start,
                            tx_end=end,
                            exons=exons,
                            genomic_blocks=blocks,
                            strand=tx.strand,
                            declared_genes=[anchor.gene],
                            declared_transcripts=[tx.tx_id],
                        )
                    )

            tier_found.sort(key=lambda rc: (rc.cand.penalty, rc.tx_start, len(rc.seq)))
            chosen_tier_cands.extend(tier_found)
            if len(chosen_tier_cands) >= settings.min_candidates_per_side:
                break

        chosen_tier_cands.sort(key=lambda rc: (rc.cand.tier, rc.cand.penalty, rc.tx_start))
        # Keep diverse positions across the anchor zone as well as top-scoring candidates.
        kept = _diversify_candidates(chosen_tier_cands, settings.candidates_per_side)
        result[anchor.index] = kept
        if not kept:
            log.warning("Anchor %s (%s %s:%d-%d) yielded 0 candidate primers",
                        anchor.anchor_id, anchor.tx_id, anchor.role, anchor.tx_lo, anchor.tx_hi)

    return result


def _diversify_candidates(candidates: List[RnaCandidate], limit: int) -> List[RnaCandidate]:
    if len(candidates) <= limit:
        return candidates
    half = max(4, limit // 2)
    selected = list(candidates[:half])
    used_ids = {c.cid for c in selected}
    # Sample remaining across distinct start positions so junction window edge constraints always have options.
    remaining = [c for c in candidates[half:] if c.cid not in used_ids]
    remaining.sort(key=lambda c: (c.tx_start, c.cand.penalty))
    if remaining:
        step = max(1, len(remaining) // max(1, limit - len(selected)))
        for idx in range(0, len(remaining), step):
            if len(selected) >= limit:
                break
            selected.append(remaining[idx])
            used_ids.add(remaining[idx].cid)
    for c in candidates:
        if len(selected) >= limit:
            break
        if c.cid not in used_ids:
            selected.append(c)
            used_ids.add(c.cid)
    return selected


def evaluate_junction_pair(
    junc: JunctionSpec,
    tx_db: TranscriptDB,
    f_cand: RnaCandidate,
    r_cand: RnaCandidate,
    settings: RnaSettings,
) -> Optional[Tuple[int, int, int, int, int, str, str]]:
    """Check whether `(f_cand, r_cand)` forms a valid amplicon across `junc`.

    Returns `(size, size_min, size_max, d5, d3, role, expected_seq)` where `role` is
    `'primary'` (within `amplicon_min..amplicon_max`) or `'co_amplified'` (within `secondary_min..secondary_max`),
    or `None` if primers are on the wrong side of the breakpoint, violate `junction_margin`, or violate
    wild-type divergence for `itd_ptd`.
    """
    tx5 = tx_db.resolve(junc.tx5)
    tx3 = tx_db.resolve(junc.tx3)
    if f_cand.tx_id != tx5.tx_id and tx5.tx_id not in f_cand.declared_transcripts:
        return None
    if r_cand.tx_id != tx3.tx_id and tx3.tx_id not in r_cand.declared_transcripts:
        return None

    # Map primer coordinates onto tx5/tx3 (exact if primary transcript; sequence lookup if paralog-shared).
    if f_cand.tx_id == tx5.tx_id:
        f_start, f_end = f_cand.tx_start, f_cand.tx_end
    else:
        pos = tx5.seq.find(f_cand.seq)
        if pos < 0:
            return None
        f_start, f_end = pos + 1, pos + len(f_cand.seq)

    if r_cand.tx_id == tx3.tx_id:
        r_start, r_end = r_cand.tx_start, r_cand.tx_end
    else:
        rc = reverse_complement(r_cand.seq)
        pos = tx3.seq.find(rc)
        if pos < 0:
            return None
        r_start, r_end = pos + 1, pos + len(r_cand.seq)

    bp5 = tx5.get_exon(junc.exon5).tx_end
    margin = settings.junction_margin
    if f_end > bp5 - margin:
        return None

    ex3 = tx3.get_exon(junc.exon3)
    if junc.junction_class == "exonic_breakpoint_zone":
        z_lo = max(1, junc.exonic_zone3_lo)
        z_hi = max(z_lo, junc.exonic_zone3_hi)
        bp3_min = ex3.tx_start + z_lo - 1
        bp3_max = min(ex3.tx_end, ex3.tx_start + z_hi - 1)
        if r_start < bp3_max + margin:
            return None
        d5 = bp5 - f_start + 1
        d3_min = r_end - bp3_max + 1
        d3_max = (r_end - bp3_min + 1) + max(0, junc.cryptic_insertion_max)
        size_min = d5 + d3_min
        size_max = d5 + d3_max
        bp3_rep = (bp3_min + bp3_max) // 2
        d3_rep = r_end - bp3_rep + 1
        size = d5 + d3_rep
        expected_seq = tx5.seq[f_start - 1:bp5] + tx3.seq[bp3_rep - 1:r_end]
        if size_min >= settings.amplicon_min and size_max <= settings.amplicon_max:
            p_role = "primary"
        elif settings.amplicon_min <= size <= settings.amplicon_max:
            p_role = "primary"
        elif size_min <= settings.secondary_max and size_max >= settings.secondary_min:
            p_role = "co_amplified"
        else:
            return None
        return size, size_min, size_max, d5, d3_rep, p_role, expected_seq

    bp3 = ex3.tx_start
    if r_start < bp3 + margin:
        return None
    if junc.junction_class == "itd_ptd":
        # Divergent requirement on linear wild-type transcript: reverse primer must end strictly before forward primer starts.
        if r_end >= f_start:
            return None

    d5 = bp5 - f_start + 1
    d3 = r_end - bp3 + 1
    size = d5 + d3
    if settings.amplicon_min <= size <= settings.amplicon_max:
        p_role = "primary"
    elif settings.secondary_min <= size <= settings.secondary_max:
        p_role = "co_amplified"
    else:
        return None
    expected_seq = tx5.seq[f_start - 1:bp5] + tx3.seq[bp3 - 1:r_end]
    return size, size, size, d5, d3, p_role, expected_seq
