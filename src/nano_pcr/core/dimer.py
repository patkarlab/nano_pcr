"""Fast estimates of the primer-dimer burden of a pool of oligonucleotides.

Both estimates come from SADDLE (Xie and colleagues, Nature Communications 2022). They count short
stretches in one oligonucleotide that are reverse-complementary to a stretch in another (or in itself),
weight them by their length and their number of G and C bases, and discount them by their distance
from the 3' ends, because a dimer is extended by the polymerase only if a 3' end is paired.

"formula" is Equation 2 of the SADDLE paper taken literally: every complementary stretch of 4 to 8
bases contributes 2 ** (length + number of G or C bases), divided by the distance of the stretch from
the 3' end of each oligonucleotide (plus one).

"olivar" is the form used in the published Olivar software (Wang and colleagues, Nature Communications
2024; function PrimerSetBadnessFast, version 1.3.3), written by one of the authors of SADDLE. It is
stricter about what counts. A stretch of 4, 5 or 6 bases counts only if it lies exactly at the 3' end
of one of the two oligonucleotides. Stretches of 7 and 8 bases count anywhere. Length carries fixed
weights of 1, 4, 20, 100 and 500 for 4 to 8 bases instead of powers of two. The tests check that this
module reproduces the values of the Olivar function.

The burden of a pool is kept in tables so that adding or removing one oligonucleotide costs a few
hundred look-ups, which is what makes simulated annealing practical.
"""
from __future__ import annotations

from typing import Dict, Sequence, Tuple

from .seq import reverse_complement

DIMER_SCORES = ("olivar", "formula")
OLIVAR_END_LENGTHS = (4, 5, 6)     # stretches of these lengths count only at the 3' end of one oligonucleotide
OLIVAR_INNER_LENGTHS = (7, 8)      # stretches of these lengths count anywhere
OLIVAR_WEIGHTS = {4: 1.0, 5: 4.0, 6: 20.0, 7: 100.0, 8: 500.0}
_PLAIN = frozenset("ACGT")


class KmerProfile:
    """The stretches of one oligonucleotide with their weights."""

    __slots__ = ("keys", "weights", "partner_keys", "self_score")

    def __init__(self, seq: str, kmer_min: int, kmer_max: int):
        seq = seq.upper()
        length = len(seq)
        mixed = not _PLAIN.issuperset(seq)     # letters that stand for several bases are present
        table: Dict[str, float] = {}
        for k in range(kmer_min, kmer_max + 1):
            base = 2.0 ** (k / 2.0)
            for start in range(length - k + 1):
                stretch = seq[start:start + k]
                if mixed and not _PLAIN.issuperset(stretch):
                    continue
                distance = length - (start + k)
                gc = stretch.count("G") + stretch.count("C")
                weight = base * 2.0 ** (gc / 2.0) / (distance + 1)
                table[stretch] = table.get(stretch, 0.0) + weight
        self.keys: Tuple[str, ...] = tuple(table)
        self.weights: Tuple[float, ...] = tuple(table.values())
        self.partner_keys: Tuple[str, ...] = tuple(reverse_complement(key) for key in self.keys)
        self.self_score: float = sum(w * table.get(p, 0.0) for w, p in zip(self.weights, self.partner_keys))


class PoolBurden:
    """Running dimer burden of one pool."""

    def __init__(self):
        self.table: Dict[str, float] = {}
        self.loss = 0.0
        self.size = 0

    def _cross(self, profile: KmerProfile) -> float:
        get = self.table.get
        return sum(w * get(p, 0.0) for w, p in zip(profile.weights, profile.partner_keys))

    def add(self, profile: KmerProfile) -> None:
        self.loss += 2.0 * self._cross(profile) + profile.self_score
        table = self.table
        for key, weight in zip(profile.keys, profile.weights):
            table[key] = table.get(key, 0.0) + weight
        self.size += 1

    def remove(self, profile: KmerProfile) -> None:
        table = self.table
        for key, weight in zip(profile.keys, profile.weights):
            table[key] -= weight
        self.loss -= 2.0 * self._cross(profile) + profile.self_score
        self.size -= 1


def pair_score(seq_a: str, seq_b: str, kmer_min: int, kmer_max: int) -> float:
    """Direct calculation of the contribution of the ordered pair (a, b). Slow; used for checking and reporting."""
    seq_a, seq_b = seq_a.upper(), seq_b.upper()
    total = 0.0
    for k in range(kmer_min, kmer_max + 1):
        positions: Dict[str, list] = {}
        for start in range(len(seq_b) - k + 1):
            stretch_b = seq_b[start:start + k]
            if _PLAIN.issuperset(stretch_b):
                positions.setdefault(stretch_b, []).append(len(seq_b) - (start + k))
        for start in range(len(seq_a) - k + 1):
            stretch = seq_a[start:start + k]
            if not _PLAIN.issuperset(stretch):
                continue
            partner = reverse_complement(stretch)
            if partner in positions:
                gc = stretch.count("G") + stretch.count("C")
                distance_a = len(seq_a) - (start + k)
                for distance_b in positions[partner]:
                    total += 2.0 ** (k + gc) / ((distance_a + 1) * (distance_b + 1))
    return total


def pool_loss_direct(sequences, kmer_min: int, kmer_max: int) -> float:
    """Burden of a pool computed pair by pair. Slow; used to check the running value."""
    return sum(pair_score(a, b, kmer_min, kmer_max) for a in sequences for b in sequences)


class OlivarProfile:
    """What one oligonucleotide contributes to the Olivar form of the dimer score.

    The score of an ordered pair (a, b) is the sum, over every stretch, of the "scan" weight of the stretch
    in a times its "target" weight in b. The target weights describe where a stretch lies in b itself:
    1 for the last 4, 5 and 6 bases, and 1 / (distance from the 3' end + 1) for every stretch of 7 or 8
    bases. The scan weights describe the reverse complement of a: length weight times 2 ** (G and C bases),
    divided by the distance from the 3' end of a (plus one).
    """

    __slots__ = ("target_keys", "target_weights", "scan_keys", "scan_weights", "self_score")

    def __init__(self, seq: str):
        seq = seq.upper()
        length = len(seq)
        mixed = not _PLAIN.issuperset(seq)     # letters that stand for several bases are present
        target: Dict[str, float] = {}
        for k in OLIVAR_END_LENGTHS:
            if length >= k and _PLAIN.issuperset(seq[length - k:]):
                key = seq[length - k:]
                target[key] = target.get(key, 0.0) + 1.0
        for k in OLIVAR_INNER_LENGTHS:
            for start in range(length - k + 1):
                key = seq[start:start + k]
                if mixed and not _PLAIN.issuperset(key):
                    continue
                distance = length - (start + k)
                target[key] = target.get(key, 0.0) + 1.0 / (distance + 1)
        scan: Dict[str, float] = {}
        complement = reverse_complement(seq)
        for k, length_weight in OLIVAR_WEIGHTS.items():
            for offset in range(length - k + 1):     # the offset equals the distance from the 3' end of seq
                key = complement[offset:offset + k]
                if mixed and not _PLAIN.issuperset(key):
                    continue
                gc = key.count("G") + key.count("C")
                scan[key] = scan.get(key, 0.0) + length_weight * 2.0 ** gc / (offset + 1)
        self.target_keys: Tuple[str, ...] = tuple(target)
        self.target_weights: Tuple[float, ...] = tuple(target.values())
        self.scan_keys: Tuple[str, ...] = tuple(scan)
        self.scan_weights: Tuple[float, ...] = tuple(scan.values())
        self.self_score: float = sum(weight * target.get(key, 0.0) for key, weight in scan.items())


class OlivarBurden:
    """Running dimer burden of one pool in the Olivar form."""

    def __init__(self):
        self.target: Dict[str, float] = {}
        self.scan: Dict[str, float] = {}
        self.loss = 0.0
        self.size = 0

    def _cross(self, profile: OlivarProfile) -> float:
        """Score of the profile against everything in the pool, in both directions."""
        target_get, scan_get = self.target.get, self.scan.get
        return (sum(w * target_get(k, 0.0) for k, w in zip(profile.scan_keys, profile.scan_weights))
                + sum(w * scan_get(k, 0.0) for k, w in zip(profile.target_keys, profile.target_weights)))

    def add(self, profile: OlivarProfile) -> None:
        self.loss += self._cross(profile) + profile.self_score
        target, scan = self.target, self.scan
        for key, weight in zip(profile.target_keys, profile.target_weights):
            target[key] = target.get(key, 0.0) + weight
        for key, weight in zip(profile.scan_keys, profile.scan_weights):
            scan[key] = scan.get(key, 0.0) + weight
        self.size += 1

    def remove(self, profile: OlivarProfile) -> None:
        target, scan = self.target, self.scan
        for key, weight in zip(profile.target_keys, profile.target_weights):
            target[key] -= weight
        for key, weight in zip(profile.scan_keys, profile.scan_weights):
            scan[key] -= weight
        self.loss -= self._cross(profile) + profile.self_score
        self.size -= 1


def olivar_pair_score(seq_a: str, seq_b: str) -> float:
    """Direct calculation of the Olivar score of the ordered pair (a, b). Slow; used for checking."""
    seq_a, seq_b = seq_a.upper(), seq_b.upper()
    complement = reverse_complement(seq_a)
    total = 0.0
    for k, length_weight in OLIVAR_WEIGHTS.items():
        if k in OLIVAR_END_LENGTHS:
            places = [(len(seq_b) - k, 1.0)] if len(seq_b) >= k else []
        else:
            places = [(start, 1.0 / (len(seq_b) - (start + k) + 1)) for start in range(len(seq_b) - k + 1)]
        for start, place_weight in places:
            stretch = seq_b[start:start + k]
            if not _PLAIN.issuperset(stretch):
                continue
            gc = stretch.count("G") + stretch.count("C")
            offset = complement.find(stretch)
            while offset >= 0:
                total += length_weight * 2.0 ** gc * place_weight / (offset + 1)
                offset = complement.find(stretch, offset + 1)
    return total


def olivar_loss_direct(sequences: Sequence[str]) -> float:
    """Olivar burden of a pool computed pair by pair. Slow; used to check the running value."""
    return sum(olivar_pair_score(a, b) for a in sequences for b in sequences)


def make_profile(seq: str, dimer_score: str, kmer_min: int = 4, kmer_max: int = 8):
    """Profile of one oligonucleotide for the chosen form of the dimer score."""
    if dimer_score == "olivar":
        return OlivarProfile(seq)
    return KmerProfile(seq, kmer_min, kmer_max)


def make_burden(dimer_score: str):
    """Empty running burden of one pool for the chosen form of the dimer score."""
    return OlivarBurden() if dimer_score == "olivar" else PoolBurden()
