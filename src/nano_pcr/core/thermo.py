"""Thermodynamic calculations, delegated to the primer3 library."""
from __future__ import annotations

import logging
import math
import os
import pickle
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from typing import Any, Dict, Iterable, List, Tuple

import primer3

log = logging.getLogger("nano_pcr")

TM_CACHE_LIMIT = 200_000       # remembered melting temperatures
CACHE_LIMIT = 3_000_000        # remembered 3' interactions; beyond this they are recalculated when needed
PARALLEL_MINIMUM = 20_000      # shorter lists are not worth starting extra processes for
WORKER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "helpers", "end_stability_worker.py")


def _end_stability_batch(conditions: dict, pairs) -> List[Tuple[float, float]]:
    """3' interactions of a list of ordered sequence pairs, calculated in this process."""
    values = []
    for seq1, seq2 in pairs:
        result = primer3.calc_end_stability(seq1, seq2, **conditions)
        values.append((result.dg / 1000.0, result.tm) if result.structure_found else (0.0, 0.0))
    return values


def _end_stability_in_helpers(conditions: dict, pairs, processes: int) -> List[Tuple[float, float]]:
    """The same calculation shared between helper processes. The values come back in the order given.

    Each helper is a separate copy of the Python interpreter running a small stand-alone program, so
    this works however the main program was started.
    """
    size = math.ceil(len(pairs) / processes)
    slices = [pairs[start:start + size] for start in range(0, len(pairs), size)]

    def run(part):
        done = subprocess.run([sys.executable, WORKER], input=pickle.dumps((conditions, part)),
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if done.returncode != 0:
            raise RuntimeError(done.stderr.decode(errors="replace").strip()[-300:] or "helper process failed")
        return pickle.loads(done.stdout)

    with ThreadPoolExecutor(max_workers=len(slices)) as executor:
        parts = list(executor.map(run, slices))
    return [value for part in parts for value in part]


class Thermo:
    """Melting temperatures and secondary structures under the configured reaction conditions."""

    def __init__(self, settings: Any):
        self.conditions = dict(
            mv_conc=settings.monovalent_mm,
            dv_conc=settings.divalent_mm,
            dntp_conc=settings.dntp_mm,
            dna_conc=settings.primer_nm,
        )
        self._tm_cache: Dict[str, float] = {}
        self._end_cache: Dict[Tuple[str, str], Tuple[float, float]] = {}

    def tm(self, seq: str) -> float:
        value = self._tm_cache.get(seq)
        if value is None:
            value = primer3.calc_tm(seq, **self.conditions)
            if len(self._tm_cache) >= TM_CACHE_LIMIT:
                self._tm_cache.clear()   # neighbouring amplicons share sequences; older ones are not needed again
            self._tm_cache[seq] = value
        return value

    def hairpin_tm(self, seq: str) -> float:
        result = primer3.calc_hairpin(seq, **self.conditions)
        return result.tm if result.structure_found else 0.0

    def self_dimer_tm(self, seq: str) -> float:
        result = primer3.calc_homodimer(seq, **self.conditions)
        return result.tm if result.structure_found else 0.0

    def end_stability(self, seq1: str, seq2: str) -> Tuple[float, float]:
        """Free energy (kcal/mol) and melting temperature of the best duplex pairing the 3' end of seq1 with seq2."""
        key = (seq1, seq2)
        value = self._end_cache.get(key)
        if value is None:
            result = primer3.calc_end_stability(seq1, seq2, **self.conditions)
            value = (result.dg / 1000.0, result.tm) if result.structure_found else (0.0, 0.0)
            if len(self._end_cache) < CACHE_LIMIT:
                self._end_cache[key] = value
        return value

    def end_stability_once(self, seq1: str, seq2: str) -> float:
        """Free energy of the same duplex, without remembering it. For checks made once per candidate."""
        result = primer3.calc_end_stability(seq1, seq2, **self.conditions)
        return result.dg / 1000.0 if result.structure_found else 0.0

    def end_stability_many(self, pairs: Iterable[Tuple[str, str]], processes: int = 1) -> List[Tuple[float, float]]:
        """3' interactions of many ordered pairs, in the order given.

        Values already calculated are reused. A long list is shared between several processes,
        because one calculation takes about a third of a millisecond and a pool of 400 primers
        has 160,000 ordered pairs.
        """
        pairs = list(pairs)
        cache = self._end_cache
        todo = [pair for pair in dict.fromkeys(pairs) if pair not in cache]
        values = None
        if processes > 1 and len(todo) >= PARALLEL_MINIMUM:
            try:
                values = _end_stability_in_helpers(self.conditions, todo, processes)
            except Exception as error:   # no helper processes available: carry on in this one
                log.warning("Could not use %d processes (%s); continuing with one", processes, error)
        if values is None:
            values = _end_stability_batch(self.conditions, todo)
        fresh = dict(zip(todo, values))
        if CACHE_LIMIT - len(cache) >= len(fresh):
            cache.update(fresh)
            return [cache[pair] for pair in pairs]
        return [cache[pair] if pair in cache else fresh[pair] for pair in pairs]

    def duplex(self, seq1: str, seq2: str) -> Tuple[float, float]:
        """Free energy (kcal/mol) and melting temperature of the most stable duplex between two oligonucleotides."""
        result = primer3.calc_heterodimer(seq1, seq2, **self.conditions)
        if not result.structure_found:
            return 0.0, 0.0
        return result.dg / 1000.0, result.tm
