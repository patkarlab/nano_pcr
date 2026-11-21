"""Shared logging, formatting, and table-writing helpers."""
from __future__ import annotations

import logging
import os
import sys
from typing import List, Tuple

from .seq import is_plain_dna

log = logging.getLogger("nano_pcr")


def pool_order(label: str):
    """Sort key that puts pool 2 before pool 10, and the pools of a named group together."""
    group, _, number = label.rpartition("_")
    return (group, int(number)) if number.isdigit() else (label, 0)


def cut_two_decimals(value: float) -> str:
    """Two decimals without rounding up, so that -7.996 is not shown as the threshold value -8.00."""
    return f"{int(value * 100) / 100:.2f}"


def write_table(path: str, header: List[str], rows: List[list]) -> None:
    with open(path, "w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join("" if value is None else str(value) for value in row) + "\n")


def peak_memory_gb() -> float:
    """Largest amount of memory this process has used so far, in gigabytes (0 where it cannot be read)."""
    try:
        import resource
    except ImportError:   # not available on Windows
        return 0.0
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 1e9 if sys.platform == "darwin" else peak / 1e6


def setup_logging(directory: str, prefix: str) -> None:
    log.setLevel(logging.INFO)
    log.handlers.clear()
    formatter = logging.Formatter("%(asctime)s  %(message)s", datefmt="%H:%M:%S")
    console = logging.StreamHandler(sys.stderr)
    console.setFormatter(formatter)
    log.addHandler(console)
    logfile = logging.FileHandler(os.path.join(directory, f"{prefix}.log"), mode="w")
    logfile.setFormatter(formatter)
    log.addHandler(logfile)


def read_fixed_primers(path: str) -> List[Tuple[str, str, str]]:
    """Existing primers to keep: tab-separated name, sequence and, optionally, pool."""
    fixed = []
    if not path:
        return fixed
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                raise ValueError(f"{path} line {line_number}: expected name and sequence separated by a tab")
            name, sequence = parts[0].strip(), parts[1].strip().upper()
            if line_number == 1 and not is_plain_dna(sequence):
                continue   # header line
            if not is_plain_dna(sequence):
                raise ValueError(f"{path} line {line_number}: '{sequence}' is not a plain DNA sequence")
            fixed.append((name, sequence, parts[2].strip() if len(parts) > 2 else ""))
    return fixed
