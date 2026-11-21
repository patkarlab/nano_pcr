"""Download of population variant frequencies for the regions around the targets.

The public gnomAD files are far too large to copy to a server without internet access.
This module reads only the parts around the targets and writes a small variant file that
can be copied to the server and given to the design run.
"""
from __future__ import annotations

import logging
import os
from collections import defaultdict
from typing import Dict, List, Set, Tuple

import pysam

log = logging.getLogger("nano_pcr")

DEFAULT_URL = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/"
               "gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz")
DEFAULT_FIELDS = ("AF", "AF_grpmax", "AF_sas")


def _regions(bed_path: str, flank: int) -> Dict[str, List[Tuple[int, int]]]:
    raw: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with open(bed_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split()
            chrom = parts[0] if parts[0].startswith("chr") else "chr" + parts[0]
            raw[chrom].append((max(1, int(parts[1]) + 1 - flank), int(parts[2]) + flank))
    merged: Dict[str, List[Tuple[int, int]]] = {}
    for chrom, intervals in raw.items():
        intervals.sort()
        out = [list(intervals[0])]
        for start, end in intervals[1:]:
            if start <= out[-1][1] + 1:
                out[-1][1] = max(out[-1][1], end)
            else:
                out.append([start, end])
        merged[chrom] = [(s, e) for s, e in out]
    return merged


def fetch_variants(bed_path: str, out_path: str, flank: int = 1500, minimum_frequency: float = 0.001,
                   url_template: str = DEFAULT_URL, fields: Tuple[str, ...] = DEFAULT_FIELDS) -> int:
    """Write a compressed, indexed variant file with frequencies for the regions around the targets."""
    if not out_path.endswith(".vcf.gz"):
        raise ValueError("The output file name must end with .vcf.gz")
    regions = _regions(bed_path, flank)
    plain = out_path[:-3]
    kept = 0

    def chrom_rank(name: str):
        core = name[3:]
        return (0, int(core)) if core.isdigit() else (1, core)

    ordered_chroms = sorted(regions, key=chrom_rank)
    with open(plain, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##source=nano-pcr fetch-variants from {url_template}\n")
        out.write(f"##nano_pcr_flank={flank}\n")
        for chrom in ordered_chroms:
            for start, end in regions[chrom]:
                out.write(f"##nano_pcr_region={chrom}:{start}-{end}\n")
        for key in fields:
            out.write(f'##INFO=<ID={key},Number=A,Type=Float,Description="Alternative allele frequency ({key})">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom in ordered_chroms:
            url = url_template.format(chrom=chrom)
            log.info("Reading %s (%d regions)", url, len(regions[chrom]))
            # Reading a remote file leaves a copy of its index in the working folder. It is removed
            # afterwards, unless a file of that name was already there.
            local_index = os.path.basename(url) + ".tbi"
            had_index = os.path.exists(local_index)
            tabix = pysam.TabixFile(url, encoding="utf-8")
            last_pos = 0
            seen_at_pos: Set[Tuple[str, str]] = set()
            try:
                for start, end in regions[chrom]:
                    for line in tabix.fetch(chrom, start - 1, end):
                        parts = line.split("\t", 8)
                        pos = int(parts[1])
                        # A multi-base deletion spanning two unmerged intervals can be returned in both;
                        # keep VCF output strictly coordinate-sorted and free of duplicate records.
                        if pos < last_pos:
                            continue
                        if pos > last_pos:
                            last_pos = pos
                            seen_at_pos.clear()
                        allele_key = (parts[3], parts[4])
                        if allele_key in seen_at_pos:
                            continue
                        info = {}
                        for entry in parts[7].split(";"):
                            key, _, value = entry.partition("=")
                            if key in fields and value:
                                info[key] = value
                        highest = 0.0
                        for value in info.values():
                            for number in value.split(","):
                                try:
                                    highest = max(highest, float(number))
                                except ValueError:
                                    pass
                        if highest < minimum_frequency:
                            continue
                        seen_at_pos.add(allele_key)
                        text = ";".join(f"{key}={info[key]}" for key in fields if key in info)
                        out.write("\t".join(parts[:5] + [".", parts[6], text]) + "\n")
                        kept += 1
            finally:
                tabix.close()
                if "://" in url and not had_index and os.path.exists(local_index):
                    os.remove(local_index)
    pysam.tabix_compress(plain, out_path, force=True)
    pysam.tabix_index(out_path, preset="vcf", force=True)
    os.remove(plain)
    return kept
