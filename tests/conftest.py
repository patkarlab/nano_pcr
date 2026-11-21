"""Shared test data: a small synthetic genome with a repeat and a duplicated segment."""
import random

import pysam
import pytest


def random_dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


@pytest.fixture(scope="session")
def synthetic(tmp_path_factory):
    folder = tmp_path_factory.mktemp("genome")
    rng = random.Random(11)
    chr_a = list(random_dna(rng, 40000))
    chr_b = list(random_dna(rng, 30000))
    # A 400-base segment of chrA copied to chrB: primers inside it bind in two places.
    duplicate = chr_a[20000:20400]
    chr_b[10000:10400] = duplicate
    # A soft-masked (lower case) stretch on chrA.
    for i in range(30000, 30300):
        chr_a[i] = chr_a[i].lower()
    fasta = folder / "genome.fa"
    with open(fasta, "w") as handle:
        for name, seq in (("chrA", "".join(chr_a)), ("chrB", "".join(chr_b))):
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")
    pysam.faidx(str(fasta))
    targets = folder / "targets.bed"
    with open(targets, "w") as handle:
        handle.write("chrA\t5000\t5020\tGENE1|hotspot\n")           # short target, one amplicon
        handle.write("chrA\t9000\t10500\tGENE2|long_exon\n")        # 1,500 bases, tiled
        handle.write("chrA\t15000\t15100\tGENE3|exon1\n")           # two targets 100 bases apart, joined
        handle.write("chrA\t15200\t15300\tGENE3|exon2\n")
        handle.write("chrA\t20150\t20250\tGENE4|in_duplicate\n")    # inside the duplicated segment
        handle.write("chrA\t30350\t30400\tGENE5|next_to_repeat\n")  # next to the lower-case stretch
        handle.write("chrB\t20000\t20060\tGENE6|hotspot\n")
    return {"folder": folder, "fasta": str(fasta), "targets": str(targets),
            "chr_a": "".join(chr_a), "chr_b": "".join(chr_b)}
