"""Access to an indexed FASTA reference sequence."""
from __future__ import annotations

import os

import pysam


class Genome:
    """Indexed reference FASTA. Coordinates are 1-based and inclusive throughout the package."""

    def __init__(self, path: str):
        if not os.path.exists(path):
            raise FileNotFoundError(f"Reference genome not found: {path}")
        try:
            self.fasta = pysam.FastaFile(path)
        except (OSError, ValueError) as error:
            raise RuntimeError(
                f"Could not open {path} as an indexed FASTA file. If the index (.fai) is missing and the "
                f"folder is read-only, create it once with 'samtools faidx {path}'."
            ) from error
        self.path = path
        self.lengths = dict(zip(self.fasta.references, self.fasta.lengths))
        self.order = {name: rank for rank, name in enumerate(self.fasta.references)}

    def resolve(self, chrom: str) -> str:
        """Return the name under which a chromosome is stored, tolerating a missing or extra 'chr'."""
        if chrom in self.lengths:
            return chrom
        alternative = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
        if alternative in self.lengths:
            return alternative
        raise KeyError(f"Sequence '{chrom}' is not present in the reference genome {self.path}")

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Sequence of chrom:start-end (1-based, inclusive), with the case of the file preserved."""
        if start < 1 or end > self.lengths[chrom] or start > end:
            raise ValueError(f"Interval {chrom}:{start}-{end} lies outside the sequence")
        return self.fasta.fetch(chrom, start - 1, end)

    def close(self) -> None:
        self.fasta.close()
