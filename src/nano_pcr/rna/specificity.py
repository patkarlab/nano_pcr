"""Dual transcriptome + genome specificity search, paralog resolution, and wild-type conflict graph."""
from __future__ import annotations

import bisect
import logging
import os
from collections import defaultdict
from dataclasses import dataclass
from types import SimpleNamespace
from typing import Dict, List, Sequence, Set, Tuple

from ..core.bwa_search import (
    MINIMUM_PRODUCT,
    MINIMUM_PRODUCT_WEIGHT,
    REPEAT_LOAD,
    STRONG_SITE,
    BindingSiteFinder,
    ProductLocus,
    Site,
)
from ..core.fasta import Genome
from ..core.primer_qc import Candidate
from .catalog import TranscriptEntry
from .config import RnaSettings
from .model import AnchorZone, RnaCandidate
from .transcripts import TranscriptDB

log = logging.getLogger("nano_pcr")


@dataclass(frozen=True)
class AnchorConflict:
    u: int
    v: int
    tx_id: str
    gene: str
    approx_size: int
    reason: str


@dataclass
class SpecificityResult:
    hard_conflicts: List[AnchorConflict]
    edges: Dict[int, List[Tuple[int, float]]]
    self_products: Dict[int, float]
    examples: Dict[Tuple[int, int], List[ProductLocus]]


def _edit_distance_capped(seq_a: str, seq_b: str, cap: int = 12) -> int:
    if seq_a == seq_b:
        return 0
    if abs(len(seq_a) - len(seq_b)) > cap:
        return cap + 1
    # Banded Levenshtein for short internal amplicon inserts (~25-400 bp).
    la, lb = len(seq_a), len(seq_b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        curr = [i] + [cap + 1] * lb
        lo = max(1, i - cap)
        hi = min(lb, i + cap)
        ca = seq_a[i - 1]
        for j in range(lo, hi + 1):
            cost = 0 if ca == seq_b[j - 1] else 1
            curr[j] = min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost)
        if min(curr[lo:hi + 1], default=cap + 1) > cap:
            return cap + 1
        prev = curr
    return prev[lb]


def _ensure_transcriptome_index(tx_db: TranscriptDB, settings: RnaSettings) -> Tuple[str, str]:
    """Return `(fasta_path, bwa_prefix)` for the spliced transcriptome, building and indexing if needed."""
    import pysam

    if settings.transcriptome_fasta:
        fa_path = settings.transcriptome_fasta
        if not os.path.exists(fa_path + ".fai"):
            pysam.faidx(fa_path)
    else:
        os.makedirs(settings.output_directory, exist_ok=True)
        fa_path = os.path.join(settings.output_directory, f".{settings.prefix}_transcriptome.fa")
        tx_db.write_fasta(fa_path)

    prefix = settings.transcriptome_bwa_index or fa_path
    if not os.path.exists(prefix + ".bwt"):
        import pybwa

        log.info("Building BWA index for spliced transcriptome (%d transcripts)", len(tx_db.by_id))
        pybwa.BwaIndex.index(fasta=fa_path, prefix=prefix)
    return fa_path, prefix


def _intended_tx_sites(rna_cands: Sequence[RnaCandidate], tx_db: TranscriptDB) -> Dict[int, List[Site]]:
    """Fallback exact site lookup across `tx_db` when `check_transcriptome` is disabled or pybwa is unavailable."""
    sites: Dict[int, List[Site]] = {rc.cid: [] for rc in rna_cands}
    for rc in rna_cands:
        own: List[Site] = [
            Site(rc.cid, rc.tx_id, rc.tx_start, rc.tx_end, rc.side == "F", 0, 1.0, True)
        ]
        # Also scan other panel transcripts for exact sense/antisense occurrences so wild-type conflicts and paralogs work.
        from ..core.seq import reverse_complement

        rc_seq = reverse_complement(rc.seq)
        for tx_id, tx in tx_db.by_id.items():
            pos_f = tx.seq.find(rc.seq)
            while pos_f >= 0:
                s_lo, s_hi = pos_f + 1, pos_f + len(rc.seq)
                if not (tx_id == rc.tx_id and s_lo == rc.tx_start and s_hi == rc.tx_end and rc.side == "F"):
                    own.append(Site(rc.cid, tx_id, s_lo, s_hi, True, 0, 1.0, False))
                pos_f = tx.seq.find(rc.seq, pos_f + 1)
            pos_r = tx.seq.find(rc_seq)
            while pos_r >= 0:
                s_lo, s_hi = pos_r + 1, pos_r + len(rc.seq)
                if not (tx_id == rc.tx_id and s_lo == rc.tx_start and s_hi == rc.tx_end and rc.side == "R"):
                    own.append(Site(rc.cid, tx_id, s_lo, s_hi, False, 0, 1.0, False))
                pos_r = tx.seq.find(rc_seq, pos_r + 1)
        sites[rc.cid] = own
    return sites


def evaluate_rna_specificity(
    anchors: Sequence[AnchorZone],
    candidates_by_anchor: Dict[int, List[RnaCandidate]],
    tx_entries: Dict[str, TranscriptEntry],
    tx_db: TranscriptDB,
    genome: Genome,
    settings: RnaSettings,
) -> SpecificityResult:
    """Run transcriptome + genomic specificity searches, resolve paralogs, and build wild-type conflict graph."""
    all_rna_cands: List[RnaCandidate] = [
        rc for idx in sorted(candidates_by_anchor) for rc in candidates_by_anchor[idx]
    ]
    by_cid: Dict[int, RnaCandidate] = {rc.cid: rc for rc in all_rna_cands}
    anchors_by_idx: Dict[int, AnchorZone] = {a.index: a for a in anchors}

    # Panel genes by side and paralog family for `allow_declared` check.
    panel_anchors_by_gene_side: Dict[Tuple[str, str], List[AnchorZone]] = defaultdict(list)
    paralog_of_gene: Dict[str, str] = {}
    for entry in tx_entries.values():
        if entry.paralog_family:
            paralog_of_gene[entry.gene] = entry.paralog_family
    for a in anchors:
        if a.paralog_family:
            paralog_of_gene[a.gene] = a.paralog_family
        if not a.is_control:
            panel_anchors_by_gene_side[(a.gene, a.side)].append(a)

    # 1. Spliced transcriptome search.
    tx_sites: Dict[int, List[Site]]
    if settings.check_transcriptome and all_rna_cands:
        try:
            tx_fa, tx_prefix = _ensure_transcriptome_index(tx_db, settings)
            tx_genome = Genome(tx_fa)
            try:
                tx_ns = SimpleNamespace(
                    bwa_index=tx_prefix,
                    seed_length=settings.seed_length,
                    max_seed_mismatches=settings.max_seed_mismatches,
                    max_mismatches=settings.max_mismatches,
                    max_hits=settings.max_hits,
                    threads=settings.threads,
                    ignore_regions="",
                )
                tx_finder = BindingSiteFinder(tx_ns, tx_genome)
                # Clone lightweight Candidate proxies so genomic search does not clobber transcriptome counts.
                proxies = [
                    Candidate(
                        rc.cid, rc.anchor_index, rc.side, rc.seq, rc.tx_id, rc.tx_start, rc.tx_end,
                        rc.cand.tm, rc.cand.gc, rc.cand.hairpin_tm, rc.cand.self_dimer_tm,
                        rc.cand.tier, rc.cand.penalty,
                    )
                    for rc in all_rna_cands
                ]
                tx_sites = tx_finder.find(proxies)
                for proxy in proxies:
                    if proxy.too_many_hits:
                        by_cid[proxy.cid].cand.too_many_hits = True
            finally:
                tx_genome.close()
        except ImportError:
            log.warning("pybwa not installed; falling back to exact transcriptome site scan")
            tx_sites = _intended_tx_sites(all_rna_cands, tx_db)
    else:
        tx_sites = _intended_tx_sites(all_rna_cands, tx_db)

    # Resolve isoform hits vs paralogs vs true off-target genes on transcriptome.
    for rc in all_rna_cands:
        own_tx = tx_db.resolve(rc.tx_id)
        fam = paralog_of_gene.get(rc.gene, "")
        off_genes_strength: Dict[str, float] = {}
        for site in tx_sites.get(rc.cid, ()):
            if site.intended:
                continue
            hit_tx = tx_db.by_id.get(site.chrom)
            hit_gene = hit_tx.gene if hit_tx is not None else site.chrom
            # Alternative splice isoforms of the target gene itself are not off-target genes.
            if hit_gene == rc.gene:
                continue
            if (
                settings.paralog_policy == "allow_declared"
                and fam
                and paralog_of_gene.get(hit_gene, "") == fam
                and (hit_gene, rc.side) in panel_anchors_by_gene_side
                and site.forward == (rc.side == "F")
                and hit_tx is not None
            ):
                # Check that post-primer internal exonic sequence diverges enough for Nanopore disambiguation.
                if rc.side == "F":
                    own_tail = own_tx.seq[rc.tx_end:min(own_tx.length, rc.tx_end + 80)]
                    hit_tail = hit_tx.seq[site.end:min(hit_tx.length, site.end + 80)]
                else:
                    own_tail = own_tx.seq[max(0, rc.tx_start - 81):rc.tx_start - 1]
                    hit_tail = hit_tx.seq[max(0, site.start - 81):site.start - 1]
                diff_len = abs(len(own_tail) - len(hit_tail))
                dist = _edit_distance_capped(own_tail, hit_tail, cap=max(12, settings.min_paralog_insert_diff))
                if diff_len >= settings.min_paralog_insert_diff or dist >= 3:
                    if hit_gene not in rc.declared_genes:
                        rc.declared_genes.append(hit_gene)
                    if hit_tx.tx_id not in rc.declared_transcripts:
                        rc.declared_transcripts.append(hit_tx.tx_id)
                    tag = f"paralog_shared:{hit_gene}"
                    if tag not in rc.cand.notes:
                        rc.cand.notes.append(tag)
                    continue

            if site.strength >= STRONG_SITE:
                # Track strongest site per distinct off-target gene so multi-isoform off-target genes count once.
                if site.strength > off_genes_strength.get(hit_gene, 0.0):
                    off_genes_strength[hit_gene] = site.strength

        if rc.cand.too_many_hits:
            rc.tx_offtarget_load = REPEAT_LOAD
            rc.tx_offtarget_sites = settings.max_hits
        else:
            rc.tx_offtarget_load = sum(off_genes_strength.values())
            rc.tx_offtarget_sites = len(off_genes_strength)

    # 2. Genomic DNA (hg38) search (catches intronless processed pseudogenes and genomic off-target products).
    gdna_sites: Dict[int, List[Site]] = {rc.cid: [] for rc in all_rna_cands}
    if settings.bwa_index and all_rna_cands:
        gdna_ns = SimpleNamespace(
            bwa_index=settings.bwa_index,
            seed_length=settings.seed_length,
            max_seed_mismatches=settings.max_seed_mismatches,
            max_mismatches=settings.max_mismatches,
            max_hits=settings.max_hits,
            threads=settings.threads,
            ignore_regions=settings.ignore_regions,
        )
        gdna_finder = BindingSiteFinder(gdna_ns, genome)
        g_proxies: List[Candidate] = []
        for rc in all_rna_cands:
            g_chrom, g_lo, g_hi = rc.genomic_blocks[0]
            # Strand orientation on genomic reference: '-' strand transcript F extends toward lower genomic coords!
            if rc.strand == "+":
                g_side = rc.side
            else:
                g_side = "R" if rc.side == "F" else "F"
            g_proxies.append(
                Candidate(
                    rc.cid, rc.anchor_index, g_side, rc.seq, g_chrom, g_lo, g_hi,
                    rc.cand.tm, rc.cand.gc, rc.cand.hairpin_tm, rc.cand.self_dimer_tm,
                    rc.cand.tier, rc.cand.penalty,
                )
            )
        raw_gdna = gdna_finder.find(g_proxies)
        for proxy in g_proxies:
            rc = by_cid[proxy.cid]
            own_sites = raw_gdna.get(rc.cid, [])
            if rc.spans_splice_junction:
                # A splice-junction-spanning primer does not exist contiguously at its own gene in gDNA;
                # remove the synthetic missing_intended placeholder added by BindingSiteFinder.
                g_chrom, g_lo, g_hi = rc.genomic_blocks[0]
                own_sites = [
                    s for s in own_sites
                    if not (s.intended and s.chrom == g_chrom and s.start == g_lo and s.end == g_hi)
                ]
            strong = [s.strength for s in own_sites if not s.intended and s.strength >= STRONG_SITE]
            if proxy.too_many_hits:
                rc.cand.too_many_hits = True
                rc.gdna_offtarget_load = REPEAT_LOAD
                rc.gdna_offtarget_sites = settings.max_hits
            else:
                rc.gdna_offtarget_load = sum(strong)
                rc.gdna_offtarget_sites = len(strong)
            gdna_sites[rc.cid] = own_sites
    else:
        # Without a genomic BWA index, populate single-block intended genomic coordinates so local gDNA checks work.
        for rc in all_rna_cands:
            if not rc.spans_splice_junction:
                g_chrom, g_lo, g_hi = rc.genomic_blocks[0]
                g_forward = (rc.side == "F") if rc.strand == "+" else (rc.side == "R")
                gdna_sites[rc.cid] = [Site(rc.cid, g_chrom, g_lo, g_hi, g_forward, 0, 1.0, True)]

    for rc in all_rna_cands:
        rc.cand.offtarget_load = max(rc.tx_offtarget_load, rc.gdna_offtarget_load)
        rc.cand.offtarget_sites = rc.tx_offtarget_sites + rc.gdna_offtarget_sites

    # 3. Scan transcriptome and genome for unintended convergent products + Hard Wild-Type Conflicts!
    weights: Dict[Tuple[int, int], float] = defaultdict(float)
    examples: Dict[Tuple[int, int], List[ProductLocus]] = defaultdict(list)
    self_products: Dict[int, float] = defaultdict(float)

    # Track strong wild-type transcript hits per (anchor_u, anchor_v) -> set of (cid_u, cid_v) pairs that amplify WT.
    wt_hits_by_anchor_pair: Dict[Tuple[int, int], Set[Tuple[int, int]]] = defaultdict(set)
    wt_example_by_anchor_pair: Dict[Tuple[int, int], Tuple[str, str, int]] = {}

    def _is_same_control(a1: AnchorZone, a2: AnchorZone, chrom_id: str) -> bool:
        return (
            a1.is_control
            and a2.is_control
            and a1.control_id == a2.control_id
            and a1.side != a2.side
            and chrom_id == a1.tx_id
        )

    # 3a. Spliced transcriptome convergent product scan.
    tx_fwd: Dict[str, List[Site]] = defaultdict(list)
    tx_rev: Dict[str, List[Site]] = defaultdict(list)
    for slist in tx_sites.values():
        for s in slist:
            (tx_fwd if s.forward else tx_rev)[s.chrom].append(s)

    tx_limit = settings.transcript_product_limit
    for tx_id, forwards in tx_fwd.items():
        reverses = sorted(tx_rev.get(tx_id, ()), key=lambda s: s.end)
        if not reverses:
            continue
        ends = [s.end for s in reverses]
        tx_obj = tx_db.by_id.get(tx_id)
        gene_name = tx_obj.gene if tx_obj is not None else tx_id

        for f in forwards:
            lo = bisect.bisect_left(ends, f.start + MINIMUM_PRODUCT - 1)
            hi = bisect.bisect_right(ends, f.start + tx_limit - 1)
            rc_f = by_cid[f.cid]
            anc_f = anchors_by_idx[rc_f.anchor_index]
            for r in reverses[lo:hi]:
                if r.start <= f.start:
                    continue
                rc_r = by_cid[r.cid]
                anc_r = anchors_by_idx[rc_r.anchor_index]
                if _is_same_control(anc_f, anc_r, tx_id):
                    continue
                size = r.end - f.start + 1
                size_w = 1.0 if size <= max(1000, settings.amplicon_max) else max(0.2, 1.0 - (size - 1000) / max(1, tx_limit))
                # Transcriptome off-target / wild-type mRNA products carry 5x weight because normal leukocyte mRNA is abundant.
                w = 5.0 * f.strength * r.strength * size_w
                if w < MINIMUM_PRODUCT_WEIGHT:
                    continue
                if f.cid == r.cid:
                    self_products[f.cid] += w
                    examples[(f.cid, f.cid)].append((f"tx:{tx_id}", f.start, r.end, size, False, w))
                    continue
                if anc_f.index == anc_r.index:
                    continue
                key = (min(f.cid, r.cid), max(f.cid, r.cid))
                weights[key] += w
                examples[key].append((f"tx:{tx_id}({gene_name})", f.start, r.end, size, f.intended and r.intended, w))

                if f.strength >= 0.35 and r.strength >= 0.35:
                    akey = (min(anc_f.index, anc_r.index), max(anc_f.index, anc_r.index))
                    ckey = (f.cid, r.cid) if anc_f.index < anc_r.index else (r.cid, f.cid)
                    wt_hits_by_anchor_pair[akey].add(ckey)
                    if akey not in wt_example_by_anchor_pair or size < wt_example_by_anchor_pair[akey][2]:
                        wt_example_by_anchor_pair[akey] = (tx_id, gene_name, size)

    # 3b. Genomic DNA convergent product scan.
    g_fwd: Dict[str, List[Site]] = defaultdict(list)
    g_rev: Dict[str, List[Site]] = defaultdict(list)
    for slist in gdna_sites.values():
        for s in slist:
            (g_fwd if s.forward else g_rev)[s.chrom].append(s)

    g_limit = settings.gdna_product_limit
    for chrom, forwards in g_fwd.items():
        reverses = sorted(g_rev.get(chrom, ()), key=lambda s: s.end)
        if not reverses:
            continue
        ends = [s.end for s in reverses]
        for f in forwards:
            lo = bisect.bisect_left(ends, f.start + MINIMUM_PRODUCT - 1)
            hi = bisect.bisect_right(ends, f.start + g_limit - 1)
            rc_f = by_cid[f.cid]
            anc_f = anchors_by_idx[rc_f.anchor_index]
            for r in reverses[lo:hi]:
                if r.start <= f.start:
                    continue
                rc_r = by_cid[r.cid]
                anc_r = anchors_by_idx[rc_r.anchor_index]
                size = r.end - f.start + 1
                size_w = 1.0 if size <= max(1000, settings.amplicon_max) else max(0.15, 1.0 - (size - 1000) / max(1, g_limit))
                w = f.strength * r.strength * size_w
                if w < MINIMUM_PRODUCT_WEIGHT:
                    continue
                if f.cid == r.cid:
                    self_products[f.cid] += w
                    examples[(f.cid, f.cid)].append((chrom, f.start, r.end, size, False, w))
                    continue
                if anc_f.index == anc_r.index:
                    continue
                key = (min(f.cid, r.cid), max(f.cid, r.cid))
                weights[key] += w
                examples[key].append((chrom, f.start, r.end, size, f.intended and r.intended, w))

    # 4. Identify Hard Wild-Type Anchor Conflicts: anchor pairs where ALL candidate combinations amplify a WT transcript.
    hard_conflicts: List[AnchorConflict] = []
    for (u, v), bad_pairs in sorted(wt_hits_by_anchor_pair.items()):
        cands_u = candidates_by_anchor.get(u, [])
        cands_v = candidates_by_anchor.get(v, [])
        if not cands_u or not cands_v:
            continue
        total_combos = len(cands_u) * len(cands_v)
        if len(bad_pairs) >= total_combos:
            tx_id, gene_name, approx_size = wt_example_by_anchor_pair[(u, v)]
            au, av = anchors_by_idx[u], anchors_by_idx[v]
            reason = (
                f"{au.anchor_id} and {av.anchor_id} bind convergently on wild-type {gene_name} "
                f"({tx_id}, ~{approx_size} bp)"
            )
            hard_conflicts.append(AnchorConflict(u, v, tx_id, gene_name, approx_size, reason))

    edges: Dict[int, List[Tuple[int, float]]] = defaultdict(list)
    for (ca, cb), w in weights.items():
        edges[ca].append((cb, w))
        edges[cb].append((ca, w))

    return SpecificityResult(
        hard_conflicts=hard_conflicts,
        edges=edges,
        self_products=self_products,
        examples=dict(examples),
    )
