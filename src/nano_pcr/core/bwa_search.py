"""Genome-wide binding sites of candidate primers and the unintended products they could form.

Binding sites are found with the BWA short-read algorithm through the pybwa bindings.
Each primer is searched as its reverse complement so that the seed of the search is the
3' end of the primer, where mismatches matter most.

Two different questions are answered with the sites that are found.

Is the primer itself acceptable? Only near-perfect sites count here: a second perfect site,
or several sites with a single mismatch, mean the primer lies in a duplicated sequence.
Sites with more mismatches are not counted against a primer, because every short
oligonucleotide has dozens of such places in a genome of three thousand million bases
by chance alone (an 18-base primer has about seventy places with two mismatches).

Can two primers in one pool make a product that was not intended? Here all sites are used,
each with a rough strength, and a product needs two sites that face each other at a short distance.
"""
from __future__ import annotations

import bisect
import logging
import math
import os
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Tuple

from .fasta import Genome
from .primer_qc import Candidate
from .seq import reverse_complement

log = logging.getLogger("nano_pcr")

MINIMUM_STRENGTH = 0.01   # weaker sites are not kept
STRONG_SITE = 0.1         # sites at least this strong count against the primer itself
MISMATCH_FRACTION = 0.15  # sites with a larger fraction of mismatched bases are not sought
MISMATCH_SCALE = 0.0415   # 5 percent mismatched bases give strength 0.30, 10 percent 0.09, 15 percent 0.03
THREE_PRIME_FACTOR = 0.17
NEIGHBOUR_FACTOR = 0.5
MINIMUM_PRODUCT = 30
MINIMUM_PRODUCT_WEIGHT = 0.02
SCREEN_BATCH = 2000       # primers per call in the quick first search
FULL_BATCH = 400          # primers per call in the exhaustive search, which needs far more memory per primer
REPEAT_LOAD = 10.0        # off-target load given to a primer that lies in a repeat
GRCH38_EXCLUSIONS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "resources", "GRCh38_GRC_exclusions.bed")


def is_alt_or_fix_contig(name: str) -> bool:
    """True for alternate haplotype or fix-patch contigs (e.g. chr11_KI270832v1_alt) that duplicate primary chromosomes."""
    return name.endswith(("_alt", "_fix"))


@dataclass
class Site:
    __slots__ = ("cid", "chrom", "start", "end", "forward", "mismatches", "strength", "intended")
    cid: int
    chrom: str
    start: int
    end: int
    forward: bool        # True when the primer would be extended towards higher coordinates
    mismatches: int
    strength: float      # rough relative priming efficiency, 1.0 for a perfect match
    intended: bool


def site_strength(mismatch_distances: List[int], length: int) -> float:
    """Rough relative priming efficiency of a primer of the given length at a site with mismatches.

    `mismatch_distances` holds the distance of each mismatch from the 3' end (0 is the last base).
    The strength falls with the fraction of mismatched bases, which is what lowers the melting
    temperature, and falls further when a mismatch lies close to the 3' end. These values are
    working assumptions, not measurements. A proofreading polymerase can remove a mismatched
    3' base, so mismatches near the 3' end are treated as weakening, not abolishing, priming.
    """
    count = len(mismatch_distances)
    if count == 0:
        return 1.0
    strength = math.exp(-(count / length) / MISMATCH_SCALE)
    if min(mismatch_distances) < (3 if count == 1 else 5):
        strength *= THREE_PRIME_FACTOR
    return strength


def allowed_mismatches(length: int, settings: Any) -> int:
    """Largest number of mismatches at which binding sites of a primer of this length are sought."""
    return max(1, min(settings.max_mismatches, int(length * MISMATCH_FRACTION)))


def read_ignore_regions(path: str, genome: Genome) -> Dict[str, List[Tuple[int, int]]]:
    regions: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    if not path:
        return regions
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split()
            try:
                chrom = genome.resolve(parts[0])
            except KeyError:
                continue
            regions[chrom].append((int(parts[1]) + 1, int(parts[2])))
    return regions


class BindingSiteFinder:
    def __init__(self, settings: Any, genome: Genome):
        from pybwa import BwaAln, BwaAlnOptions  # imported here so that the rest of the tool works without pybwa

        self.settings = settings
        self.genome = genome
        prefix = settings.bwa_index
        if not os.path.exists(prefix + ".bwt"):
            raise FileNotFoundError(
                f"No BWA index found at {prefix} (expected {prefix}.bwt). Build one once with "
                f"'bwa index {prefix}' or leave 'bwa_index' empty to skip the specificity check."
            )
        self._ensure_dictionary(prefix)
        self.aligner = BwaAln(prefix=prefix)
        common = dict(max_gap_opens=0, seed_length=settings.seed_length, threads=settings.threads)
        # Quick search: counts the places that match exactly or with one mismatch.
        self.screen_options = BwaAlnOptions(
            max_mismatches=settings.max_mismatches, max_mismatches_in_seed=settings.max_seed_mismatches,
            max_hits=3, find_all_hits=False, **common)
        # Exhaustive searches: every place with at most 1, 2, 3 ... mismatches.
        self.level_options = {
            level: BwaAlnOptions(max_mismatches=level, max_mismatches_in_seed=min(level, settings.max_seed_mismatches),
                                 max_hits=settings.max_hits, find_all_hits=True, **common)
            for level in range(1, settings.max_mismatches + 1)
        }
        self.ignore = read_ignore_regions(settings.ignore_regions, genome)
        alt_contigs = [name for name in genome.lengths if is_alt_or_fix_contig(name)]
        if alt_contigs:
            log.info("  %d alternate/fix contigs in the reference are ignored as off-target copies", len(alt_contigs))

    def _ensure_dictionary(self, prefix: str) -> None:
        """pybwa needs a sequence dictionary next to the index; write it if it is missing."""
        expected = str(Path(prefix).with_suffix(".dict"))
        if os.path.exists(expected):
            return
        import pysam
        log.info("Writing sequence dictionary %s", expected)
        try:
            pysam.dict(self.genome.path, "-o", expected)
        except Exception as error:  # pysam raises its own error type
            raise RuntimeError(
                f"The BWA bindings need a sequence dictionary at {expected}, and it could not be written. "
                f"Create it once with: samtools dict {self.genome.path} -o {expected}"
            ) from error

    def _ignored(self, chrom: str, start: int, end: int) -> bool:
        if is_alt_or_fix_contig(chrom):
            return True
        return any(start <= hi and end >= lo for lo, hi in self.ignore.get(chrom, ()))

    def find(self, candidates: List[Candidate]) -> Dict[int, List[Site]]:
        """Binding sites of each candidate. Sets the off-target fields of the candidates.

        The search has two steps. A quick one counts, for every primer, the places in the genome that
        match exactly or with one mismatch. Primers with more such places than `max_hits` lie in repeats;
        they are marked and not examined further. All other primers are then searched exhaustively.
        The number of mismatches allowed in that search depends on the length of the primer, and it is
        lowered for a primer that has more places than can be listed.
        """
        from pybwa import to_xa_hits

        settings = self.settings
        by_sequence: Dict[str, List[Candidate]] = defaultdict(list)
        for candidate in candidates:
            by_sequence[candidate.seq].append(candidate)
        sequences = list(by_sequence)
        sites: Dict[int, List[Site]] = {c.cid: [] for c in candidates}
        repeats = 0

        def mark_repeat(sequence: str, places: int) -> None:
            for candidate in by_sequence[sequence]:
                candidate.too_many_hits = True
                candidate.offtarget_load = REPEAT_LOAD
                candidate.offtarget_sites = max(0, places - 1)
                sites[candidate.cid] = [Site(candidate.cid, candidate.chrom, candidate.start, candidate.end,
                                             candidate.side == "F", 0, 1.0, True)]

        # Step 1: quick count of exact and one-mismatch places.
        level_of: Dict[str, int] = {}
        for offset in range(0, len(sequences), SCREEN_BATCH):
            chunk = sequences[offset:offset + SCREEN_BATCH]
            records = self.aligner.align(queries=[reverse_complement(s) for s in chunk], opt=self.screen_options)
            for sequence, record in zip(chunk, records):
                places = 0
                if not record.is_unmapped:
                    tags = dict(record.get_tags())
                    places = tags.get("X0", 1) + tags.get("X1", 0)
                if places > settings.max_hits:
                    repeats += 1
                    mark_repeat(sequence, places)
                else:
                    level_of[sequence] = allowed_mismatches(len(sequence), settings)

        # Step 2: every binding site of the remaining primers, most permissive search first.
        missing_intended = 0
        for level in range(settings.max_mismatches, 0, -1):
            group = [sequence for sequence, value in level_of.items() if value == level]
            for offset in range(0, len(group), FULL_BATCH):
                chunk = group[offset:offset + FULL_BATCH]
                records = self.aligner.align(queries=[reverse_complement(s) for s in chunk],
                                             opt=self.level_options[level])
                for sequence, record in zip(chunk, records):
                    hits = []
                    places = 0
                    if not record.is_unmapped:
                        tags = dict(record.get_tags())
                        hits.append((record.reference_name, record.reference_start + 1, record.is_reverse))
                        hits.extend((h.refname, h.start, h.negative) for h in to_xa_hits(record))
                        places = tags.get("X0", 1) + tags.get("X1", 0)
                    if places > len(hits):
                        # More places than can be listed. Look again with one mismatch fewer, or give up.
                        if level > 1:
                            level_of[sequence] = level - 1
                        else:
                            repeats += 1
                            mark_repeat(sequence, places)
                        continue
                    located = self._describe(sequence, hits)
                    for candidate in by_sequence[sequence]:
                        candidate.too_many_hits = False
                        own = []
                        seen_intended = False
                        for chrom, start, end, forward, distances in located:
                            intended = (chrom == candidate.chrom and start == candidate.start
                                        and end == candidate.end and forward == (candidate.side == "F"))
                            strength = site_strength(distances, len(sequence))
                            if intended:
                                seen_intended = True
                            elif strength < MINIMUM_STRENGTH or self._ignored(chrom, start, end):
                                continue
                            own.append(Site(candidate.cid, chrom, start, end, forward, len(distances), strength,
                                            intended))
                        if not seen_intended:
                            missing_intended += 1
                            own.append(Site(candidate.cid, candidate.chrom, candidate.start, candidate.end,
                                            candidate.side == "F", 0, 1.0, True))
                        strong = [s.strength for s in own if not s.intended and s.strength >= STRONG_SITE]
                        candidate.offtarget_load = sum(strong)
                        candidate.offtarget_sites = len(strong)
                        sites[candidate.cid] = own
        log.info("  %d of %d primer sequences lie in repeats (more than %d near-perfect places in the genome)",
                 repeats, len(sequences), settings.max_hits)
        if missing_intended:
            log.warning("%d primers were not found at their designed position by the aligner. If this number is "
                        "large, the BWA index was probably built from a different genome file.", missing_intended)
        return sites

    def _describe(self, sequence: str, hits) -> List[Tuple[str, int, int, bool, List[int]]]:
        """Turn raw hits of the reverse-complemented primer into sites with mismatch positions."""
        length = len(sequence)
        described = []
        for refname, start, negative in hits:
            try:
                chrom = self.genome.resolve(refname)
            except KeyError:
                continue   # sequence present in the index but not in the genome file
            end = start + length - 1
            if end > self.genome.lengths[chrom]:
                continue
            forward = bool(negative)   # the query was the reverse complement of the primer
            reference = self.genome.fetch(chrom, start, end).upper()
            template = reference if forward else reverse_complement(reference)
            distances = [length - 1 - i for i, (a, b) in enumerate(zip(sequence, template)) if a != b]
            described.append((chrom, start, end, forward, distances))
        return described


def intended_sites(candidates: List[Candidate]) -> Dict[int, List[Site]]:
    """Sites when no genome-wide search is done: each primer binds only where it was designed."""
    return {c.cid: [Site(c.cid, c.chrom, c.start, c.end, c.side == "F", 0, 1.0, True)] for c in candidates}


def size_factor(size: int, settings: Any) -> float:
    """Unintended products no longer than the amplicons (or 1,000 bases) count fully; longer ones count less."""
    full = max(1000, settings.amplicon_max)
    if size <= full:
        return 1.0
    span = max(1, settings.product_limit - full)
    return max(0.1, 1.0 - 0.9 * (size - full) / span)


def self_product_weight(site_list: List[Site], settings: Any) -> float:
    """Weight of products that one primer could make on its own (two of its sites facing each other)."""
    total = 0.0
    forwards = [s for s in site_list if s.forward]
    reverses = [s for s in site_list if not s.forward]
    for f in forwards:
        for r in reverses:
            if f.chrom != r.chrom or r.start <= f.start:
                continue
            size = r.end - f.start + 1
            if MINIMUM_PRODUCT <= size <= settings.product_limit:
                weight = f.strength * r.strength * size_factor(size, settings)
                if weight >= MINIMUM_PRODUCT_WEIGHT:
                    total += weight
    return total


ProductLocus = Tuple[str, int, int, int, bool, float]


def find_products(candidates: Dict[int, Candidate], sites: Dict[int, List[Site]], settings: Any):
    """Unintended products between any two candidate primers (including single-primer inverted repeats).

    Returns (edges, self_products, examples). `edges` maps a candidate to a list of
    (other candidate, weight); a weight counts only when both primers end up in the same pool.
    `examples` maps (min_cid, max_cid)—including (cid, cid)—to all predicted product loci.
    """
    forward_sites: Dict[str, List[Site]] = defaultdict(list)
    reverse_sites: Dict[str, List[Site]] = defaultdict(list)
    for site_list in sites.values():
        for site in site_list:
            (forward_sites if site.forward else reverse_sites)[site.chrom].append(site)
    weights: Dict[Tuple[int, int], float] = defaultdict(float)
    examples: Dict[Tuple[int, int], List[ProductLocus]] = defaultdict(list)
    self_products: Dict[int, float] = defaultdict(float)
    for chrom, forwards in forward_sites.items():
        reverses = sorted(reverse_sites.get(chrom, []), key=lambda s: s.end)
        ends = [s.end for s in reverses]
        for f in forwards:
            lo = bisect.bisect_left(ends, f.start + MINIMUM_PRODUCT - 1)
            hi = bisect.bisect_right(ends, f.start + settings.product_limit - 1)
            for r in reverses[lo:hi]:
                if r.start <= f.start:
                    continue
                a, b = candidates[f.cid], candidates[r.cid]
                both_intended = f.intended and r.intended
                if both_intended and a.unit == b.unit:
                    continue   # the amplicon we want
                size = r.end - f.start + 1
                weight = f.strength * r.strength * size_factor(size, settings)
                if both_intended:
                    weight *= NEIGHBOUR_FACTOR
                if weight < MINIMUM_PRODUCT_WEIGHT:
                    continue
                if f.cid == r.cid:
                    self_products[f.cid] += weight
                    examples[(f.cid, f.cid)].append((chrom, f.start, r.end, size, False, weight))
                    continue
                key = (min(f.cid, r.cid), max(f.cid, r.cid))
                weights[key] += weight
                examples[key].append((chrom, f.start, r.end, size, both_intended, weight))
    edges: Dict[int, List[Tuple[int, float]]] = defaultdict(list)
    for (a, b), weight in weights.items():
        edges[a].append((b, weight))
        edges[b].append((a, weight))
    return edges, self_products, dict(examples)
