"""Wet-lab primer qualification constructs, wild-type cognate mates, and GSP-RT primer lists."""
from __future__ import annotations

import random
from dataclasses import dataclass
from typing import List, Optional, Set, Tuple

from ..core.seq import (
    gc_fraction,
    has_g_quadruplex,
    longest_dinucleotide_repeat,
    longest_homopolymer,
    reverse_complement,
)
from ..core.thermo import Thermo
from .config import RnaSettings
from .optimize import RnaOptimiser
from .transcripts import TranscriptDB

T7_PROMOTER = "TAATACGACTCACTATAGGGAGA"
SPACER_5P = "CATGTC"
SPACER_3P = "GACTGA"


@dataclass(frozen=True)
class SyntheticConstruct:
    construct_id: str
    pool: str
    forward_anchors: List[str]
    reverse_anchors: List[str]
    stuffer_seq: str
    sequence: str                      # full DNA template (5' T7 promoter -> F cassette -> stuffer -> rc(R) cassette -> A25)


@dataclass(frozen=True)
class ValidationMate:
    anchor_id: str
    clinical_side: str
    gene: str
    tx_id: str
    clinical_seq: str
    mate_id: str
    mate_side: str
    mate_tx_start: int
    mate_tx_end: int
    mate_tm: float
    mate_seq: str
    expected_wt_size: int
    intron_bp: int
    notes: str = ""


@dataclass(frozen=True)
class RtPrimerEntry:
    pool: str
    rt_primer_id: str
    target_anchor_id: str
    gene: str
    tx_id: str
    tx_start: int
    tx_end: int
    tm: float
    mode: str                          # "pooled_3p_reverse" or "outer_gsp"
    sequence: str                      # always untailed 5' -> 3'


def _build_nonhuman_stuffer(seed_num: int, length: int, forbidden_kmers: Set[str], k: int = 14) -> str:
    """Deterministic GC-balanced (~50%), homopolymer-free synthetic stuffer sharing zero k-mers with human panel mRNAs."""
    rng = random.Random(91_827 + 7_919 * seed_num)
    chars: List[str] = []
    alphabet = ("A", "C", "G", "T")
    while len(chars) < length:
        order = list(alphabet)
        rng.shuffle(order)
        # Encourage ~50% GC in local 20-nt windows.
        win = chars[-20:]
        if win:
            gc_recent = sum(1 for b in win if b in "GC") / len(win)
            if gc_recent > 0.55:
                order.sort(key=lambda b: 1 if b in "GC" else 0)
            elif gc_recent < 0.45:
                order.sort(key=lambda b: 0 if b in "GC" else 1)

        picked = None
        for base in order:
            if len(chars) >= 2 and chars[-1] == base and chars[-2] == base:
                continue
            if len(chars) >= 3 and chars[-2:] == [chars[-3], base] and chars[-3] == chars[-1]:
                continue
            cand_tail = "".join(chars[-(k - 1):]) + base
            if len(cand_tail) == k and (cand_tail in forbidden_kmers or reverse_complement(cand_tail) in forbidden_kmers):
                continue
            picked = base
            break
        if picked is None:
            # Backtrack 4 bases if boxed in.
            del chars[-4:]
            continue
        chars.append(picked)

    stuffer = "".join(chars)
    if has_g_quadruplex(stuffer):
        stuffer = stuffer.replace("GGG", "GAG")
    return stuffer


def build_qc_constructs(
    optimiser: RnaOptimiser,
    tx_db: TranscriptDB,
    settings: RnaSettings,
) -> List[SyntheticConstruct]:
    """Pack 100% of clinical primers per pool into concatenated T7-IVT synthetic positive-control minigenes."""
    if not settings.emit_qc_constructs or not optimiser.active_anchors:
        return []

    k = 14
    forbidden: Set[str] = set()
    # Index k-mers of panel transcripts so the synthetic stuffer never cross-aligns to a human panel gene.
    panel_tx_ids = {optimiser.anchors_by_idx[i].tx_id for i in optimiser.active_anchors}
    for tx_id in sorted(panel_tx_ids):
        tx = tx_db.by_id.get(tx_id)
        if tx is None:
            continue
        s = tx.seq
        for pos in range(len(s) - k + 1):
            forbidden.add(s[pos:pos + k])

    max_side = max(2, settings.max_primers_per_construct // 2)
    constructs: List[SyntheticConstruct] = []
    c_counter = 0

    for p in range(optimiser.num_pools):
        pool_name = optimiser.pool_label(p)
        f_list: List[Tuple[str, str]] = []
        r_list: List[Tuple[str, str]] = []
        for idx in optimiser.active_anchors:
            if p not in optimiser.pools_of_anchor[idx]:
                continue
            anc = optimiser.anchors_by_idx[idx]
            rc = optimiser.chosen_candidate(idx)
            if anc.side == "F":
                f_list.append((anc.anchor_id, rc.seq))
            else:
                r_list.append((anc.anchor_id, rc.seq))

        if not f_list or not r_list:
            continue

        n_chunks = max(
            (len(f_list) + max_side - 1) // max_side,
            (len(r_list) + max_side - 1) // max_side,
        )
        for ch in range(n_chunks):
            c_counter += 1
            f_chunk = f_list[ch * max_side:(ch + 1) * max_side]
            r_chunk = r_list[ch * max_side:(ch + 1) * max_side]
            # If one side has more primers than the other (e.g. 1 hub F x 20 partner Rs), include the primary
            # anchor from the opposite side so every primer on this construct produces a ~300-700 bp amplicon!
            if not f_chunk:
                f_chunk = [f_list[0]]
            if not r_chunk:
                r_chunk = [r_list[0]]

            stuffer = _build_nonhuman_stuffer(c_counter, 260, forbidden, k=k)
            left_parts = [seq for _aid, seq in f_chunk]
            # Place rc(R) in reverse order so outermost F_1..innermost F_m balances innermost R_n..outermost R_1.
            right_parts = [reverse_complement(seq) for _aid, seq in reversed(r_chunk)]

            full_seq = (
                T7_PROMOTER
                + "ACGTAC"
                + SPACER_5P.join(left_parts)
                + stuffer
                + SPACER_3P.join(right_parts)
                + "GTACGT"
                + ("A" * 25)
            )
            cid = f"SYNTHETIC_QC_CONSTRUCT_{c_counter}"
            constructs.append(
                SyntheticConstruct(
                    construct_id=cid,
                    pool=pool_name,
                    forward_anchors=[aid for aid, _ in f_chunk],
                    reverse_anchors=[aid for aid, _ in r_chunk],
                    stuffer_seq=stuffer,
                    sequence=full_seq,
                )
            )

    return constructs


def _pick_untail_primer(
    tx_seq: str,
    side: str,
    win_lo: int,
    win_hi: int,
    opt_pos: int,
    thermo: Thermo,
    settings: RnaSettings,
) -> Optional[Tuple[int, int, float, str]]:
    """Pick the cleanest untailed primer in `win_lo..win_hi` (1-based inclusive) on `tx_seq`."""
    win_lo = max(1, win_lo)
    win_hi = min(len(tx_seq), win_hi)
    if win_hi - win_lo + 1 < settings.length_min:
        return None

    best: Optional[Tuple[float, int, int, float, str]] = None
    for start in range(win_lo, win_hi - settings.length_min + 2):
        for length in range(settings.length_min, min(26, settings.length_max) + 1):
            end = start + length - 1
            if end > win_hi:
                break
            raw = tx_seq[start - 1:end]
            seq = raw if side == "F" else reverse_complement(raw)
            if "N" in seq:
                continue
            gc = gc_fraction(seq)
            if not (0.30 <= gc <= 0.68):
                continue
            if longest_homopolymer(seq) > 4 or longest_dinucleotide_repeat(seq) > 4 or has_g_quadruplex(seq):
                continue
            tm = thermo.tm(seq)
            if not (settings.tm_min - 1.5 <= tm <= settings.tm_max + 2.0):
                continue
            hp = thermo.hairpin_tm(seq)
            if hp > settings.max_hairpin_tm + 5.0:
                continue
            score = abs(tm - settings.tm_opt) + 0.01 * abs((start if side == "F" else end) - opt_pos)
            if best is None or score < best[0]:
                best = (score, start, end, tm, seq)

    if best is None:
        return None
    return best[1], best[2], best[3], best[4]


def build_validation_mates(
    optimiser: RnaOptimiser,
    tx_db: TranscriptDB,
    thermo: Thermo,
    settings: RnaSettings,
) -> List[ValidationMate]:
    """Generate wild-type cognate primers on native mRNA for wet-lab qualification (used in a separate QC tube)."""
    if not settings.emit_validation_mates:
        return []

    mates: List[ValidationMate] = []
    for idx in optimiser.active_anchors:
        anc = optimiser.anchors_by_idx[idx]
        if anc.is_control:
            continue
        rc = optimiser.chosen_candidate(idx)
        tx = tx_db.resolve(anc.tx_id)
        if anc.side == "F":
            mate_side = "R"
            w_lo = rc.tx_start + 260
            w_hi = min(tx.length, rc.tx_start + 540)
            if w_lo > tx.length - settings.length_min:
                w_lo = min(tx.length - settings.length_min, rc.tx_end + 40)
                w_hi = tx.length
            opt = (w_lo + w_hi) // 2
            picked = _pick_untail_primer(tx.seq, mate_side, w_lo, w_hi, opt, thermo, settings)
            if picked is None:
                continue
            m_start, m_end, m_tm, m_seq = picked
            wt_size = m_end - rc.tx_start + 1
            intron = tx.genomic_intron_span(rc.tx_end, m_start) if rc.tx_end < m_start else 0
        else:
            mate_side = "F"
            w_hi = rc.tx_end - 260
            w_lo = max(1, rc.tx_end - 540)
            if w_hi < settings.length_min:
                w_lo = 1
                w_hi = max(1, rc.tx_start - 40)
            opt = (w_lo + w_hi) // 2
            picked = _pick_untail_primer(tx.seq, mate_side, w_lo, w_hi, opt, thermo, settings)
            if picked is None:
                continue
            m_start, m_end, m_tm, m_seq = picked
            wt_size = rc.tx_end - m_start + 1
            intron = tx.genomic_intron_span(m_end, rc.tx_start) if m_end < rc.tx_start else 0

        note = "intron_spanning" if intron >= 500 else "same_or_short_intron_dnase_treat_rna"
        mates.append(
            ValidationMate(
                anchor_id=anc.anchor_id,
                clinical_side=anc.side,
                gene=anc.gene,
                tx_id=tx.tx_id,
                clinical_seq=rc.seq,
                mate_id=f"VAL_{anc.anchor_id}_COGNATE_{mate_side}",
                mate_side=mate_side,
                mate_tx_start=m_start,
                mate_tx_end=m_end,
                mate_tm=m_tm,
                mate_seq=m_seq,
                expected_wt_size=wt_size,
                intron_bp=intron,
                notes=note,
            )
        )
    return mates


def build_rt_primers(
    optimiser: RnaOptimiser,
    tx_db: TranscriptDB,
    thermo: Thermo,
    settings: RnaSettings,
) -> List[RtPrimerEntry]:
    """Emit untailed 3' reverse primers per pool (Mode A `pooled_3p_reverse` or Mode B `outer_gsp`)."""
    entries: List[RtPrimerEntry] = []
    mode = "outer_gsp" if settings.rt_priming == "outer_gsp" else "pooled_3p_reverse"

    for p in range(optimiser.num_pools):
        pool_name = optimiser.pool_label(p)
        for idx in optimiser.active_anchors:
            if p not in optimiser.pools_of_anchor[idx]:
                continue
            anc = optimiser.anchors_by_idx[idx]
            if anc.side != "R":
                continue
            rc = optimiser.chosen_candidate(idx)
            tx = tx_db.resolve(anc.tx_id)
            if mode == "outer_gsp":
                w_lo = rc.tx_end + 12
                w_hi = min(tx.length, rc.tx_end + max(35, settings.rt_downstream_margin + 25))
                picked = _pick_untail_primer(tx.seq, "R", w_lo, w_hi, w_lo + 15, thermo, settings)
                if picked is not None:
                    s_lo, s_hi, s_tm, s_seq = picked
                    entries.append(
                        RtPrimerEntry(
                            pool=pool_name,
                            rt_primer_id=f"RT_{anc.anchor_id}",
                            target_anchor_id=anc.anchor_id,
                            gene=anc.gene,
                            tx_id=tx.tx_id,
                            tx_start=s_lo,
                            tx_end=s_hi,
                            tm=s_tm,
                            mode="outer_gsp",
                            sequence=s_seq,
                        )
                    )
                    continue
            # Default / fallback: untailed 3' reverse PCR primer itself (`pooled_3p_reverse`).
            entries.append(
                RtPrimerEntry(
                    pool=pool_name,
                    rt_primer_id=f"RT_{anc.anchor_id}",
                    target_anchor_id=anc.anchor_id,
                    gene=anc.gene,
                    tx_id=tx.tx_id,
                    tx_start=rc.tx_start,
                    tx_end=rc.tx_end,
                    tm=rc.cand.tm,
                    mode="pooled_3p_reverse",
                    sequence=rc.seq,
                )
            )
    return entries
