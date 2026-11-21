"""Population variant frequencies from a bgzip-compressed, tabix-indexed VCF file."""
from __future__ import annotations

from collections import defaultdict
from typing import Any, Dict, List, Set, Tuple

import pysam

# Chromosome names used by RefSeq, for variant files that use accession numbers (for example dbSNP).
_REFSEQ = {
    "chr1": "NC_000001.11", "chr2": "NC_000002.12", "chr3": "NC_000003.12", "chr4": "NC_000004.12",
    "chr5": "NC_000005.10", "chr6": "NC_000006.12", "chr7": "NC_000007.14", "chr8": "NC_000008.11",
    "chr9": "NC_000009.12", "chr10": "NC_000010.11", "chr11": "NC_000011.10", "chr12": "NC_000012.12",
    "chr13": "NC_000013.11", "chr14": "NC_000014.9", "chr15": "NC_000015.10", "chr16": "NC_000016.10",
    "chr17": "NC_000017.11", "chr18": "NC_000018.10", "chr19": "NC_000019.10", "chr20": "NC_000020.11",
    "chr21": "NC_000021.9", "chr22": "NC_000022.11", "chrX": "NC_000023.11", "chrY": "NC_000024.10",
}


def parse_frequency(info: str, keys: List[str]) -> float:
    """Highest alternative-allele frequency found under any of the requested INFO keys.

    Plain numeric fields (for example AF or AF_grpmax) may hold one value per alternative allele.
    Two dbSNP formats are also understood: CAF (reference first, then alternatives) and FREQ
    (source:reference,alternative|source:...).
    """
    best = 0.0
    wanted = set(keys)
    for entry in info.split(";"):
        key, _, value = entry.partition("=")
        if key not in wanted or not value:
            continue
        if key == "FREQ":
            for source in value.split("|"):
                numbers = source.partition(":")[2].split(",")[1:]
                best = max([best] + [_number(n) for n in numbers])
        elif key == "CAF":
            best = max([best] + [_number(n) for n in value.split(",")[1:]])
        else:
            best = max([best] + [_number(n) for n in value.split(",")])
    return best


def _number(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return 0.0


def _norm_chrom(chrom: str) -> str:
    return chrom if chrom.startswith("chr") else "chr" + chrom


def _merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


class VariantLookup:
    """Returns the common variants in an interval."""

    def __init__(self, settings: Any):
        self.keys = [k.strip() for k in settings.variant_frequency_fields.split(",") if k.strip()]
        self.minimum = settings.max_variant_frequency
        self.pass_only = getattr(settings, "pass_variants_only", True)
        try:
            self.tabix = pysam.TabixFile(settings.variants, encoding="utf-8")
        except (OSError, ValueError) as error:
            raise RuntimeError(
                f"Could not open {settings.variants}. The variant file must be compressed with bgzip and "
                f"indexed with tabix (a .tbi file next to it)."
            ) from error
        self.contigs = set(self.tabix.contigs)
        # Files written by 'fetch-variants' record how far around each target they reach.
        self.flank = None
        raw_regions: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        for line in self.tabix.header:
            if line.startswith(("##nano_pcr_flank=", "##panelprimer_flank=")):
                try:
                    self.flank = int(line.split("=", 1)[1])
                except ValueError:
                    pass
            elif line.startswith(("##nano_pcr_region=", "##panelprimer_region=")):
                spec = line.split("=", 1)[1].strip()
                chrom_part, _, coords = spec.rpartition(":")
                start_text, _, end_text = coords.partition("-")
                try:
                    raw_regions[_norm_chrom(chrom_part)].append((int(start_text), int(end_text)))
                except ValueError:
                    pass
        self.regions: Dict[str, List[Tuple[int, int]]] = {
            chrom: _merge_intervals(spans) for chrom, spans in raw_regions.items()
        }

    def _contig(self, chrom: str):
        if chrom in self.contigs:
            return chrom
        bare = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
        if bare in self.contigs:
            return bare
        accession = _REFSEQ.get(chrom)
        if accession in self.contigs:
            return accession
        return None

    def fetch(self, chrom: str, start: int, end: int) -> List[Tuple[int, int, float]]:
        """Variants at or above the frequency threshold as (first base, last base, frequency), sorted."""
        contig = self._contig(chrom)
        if contig is None:
            return []
        totals: Dict[Tuple[int, int], float] = defaultdict(float)
        seen_alleles: Set[Tuple[int, str, str]] = set()
        for line in self.tabix.fetch(contig, max(0, start - 1), end):
            fields = line.split("\t", 8)
            if self.pass_only and fields[6] not in ("PASS", ".", ""):
                continue
            position = int(fields[1])
            allele_id = (position, fields[3], fields[4])
            if allele_id in seen_alleles:
                continue
            seen_alleles.add(allele_id)
            frequency = parse_frequency(fields[7], self.keys)
            if frequency > 0.0:
                span = (position, position + len(fields[3]) - 1)
                totals[span] = min(1.0, totals[span] + frequency)
        found = [(s, e, freq) for (s, e), freq in totals.items() if freq >= self.minimum]
        found.sort()
        return found

    def uncovered_reach(self, targets: List[Any], units: List[Any]) -> int:
        """Largest target-flank distance needed by any primer zone not covered by the variant file (0 if all covered)."""
        if self.flank is None and not self.regions:
            return 0
        if self.regions:
            covered = self.regions
        else:
            by_chrom: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
            for target in targets:
                by_chrom[_norm_chrom(target.chrom)].append((max(1, target.start - self.flank), target.end + self.flank))
            covered = {chrom: _merge_intervals(spans) for chrom, spans in by_chrom.items()}
        targets_by_chrom: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        for target in targets:
            targets_by_chrom[_norm_chrom(target.chrom)].append((target.start, target.end))

        worst = 0
        for unit in units:
            norm = _norm_chrom(unit.chrom)
            spans = covered.get(norm, [])
            chrom_targets = targets_by_chrom.get(norm, [])
            for zone_lo, zone_hi in ((unit.left_lo, unit.left_hi), (unit.right_lo, unit.right_hi)):
                pos = zone_lo
                gaps = []
                for cov_lo, cov_hi in spans:
                    if cov_hi < pos:
                        continue
                    if cov_lo > zone_hi:
                        break
                    if cov_lo > pos:
                        gaps.append((pos, cov_lo - 1))
                    pos = max(pos, cov_hi + 1)
                    if pos > zone_hi:
                        break
                if pos <= zone_hi:
                    gaps.append((pos, zone_hi))
                for gap_lo, gap_hi in gaps:
                    if not chrom_targets:
                        continue
                    for base in range(gap_lo, gap_hi + 1):
                        dist = min(max(0, t_lo - base, base - t_hi) for t_lo, t_hi in chrom_targets)
                        if dist > worst:
                            worst = dist
        return worst

    def close(self) -> None:
        self.tabix.close()
