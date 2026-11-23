"""Bundled 51-gene clinical DNA panel catalog and `--select-dna` filtering helpers."""
from __future__ import annotations

import csv
import fnmatch
import os
import re
from typing import Dict, List, Optional


def default_dna_data_path(filename: str) -> str:
    """Absolute path to a bundled file inside `src/nano_pcr/dna/data/`."""
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", filename)


def load_dna_panel_catalog(path: Optional[str] = None) -> List[Dict[str, str]]:
    """Read `focussed_dna_panel.tsv` (51 haematological malignancy DNA genes on GRCh38)."""
    target = path or default_dna_data_path("focussed_dna_panel.tsv")
    rows: List[Dict[str, str]] = []
    with open(target, encoding="utf-8") as handle:
        filtered = (line for line in handle if line.strip() and not line.lstrip().startswith("#"))
        for row in csv.DictReader(filtered, delimiter="\t"):
            rows.append({k: (v or "").strip() for k, v in row.items()})
    return rows


def parse_dna_select_tokens(spec: str) -> List[str]:
    """Parse comma/whitespace-separated gene symbols, wildcards, or `@file` lists."""
    tokens: List[str] = []
    for raw in re.split(r"[,\s]+", (spec or "").strip()):
        if not raw:
            continue
        if raw.startswith("@"):
            list_path = raw[1:]
            with open(list_path, encoding="utf-8") as handle:
                for line in handle:
                    clean = line.split("#", 1)[0].strip()
                    if clean:
                        tokens.extend(t for t in re.split(r"[,\s]+", clean) if t)
        else:
            tokens.append(raw)
    return tokens


def match_dna_token(token: str, gene: str, target_name: str) -> bool:
    """Case-insensitive wildcard match against gene symbol or full BED target name."""
    pat = token.upper()
    return fnmatch.fnmatchcase(gene.upper(), pat) or fnmatch.fnmatchcase(target_name.upper(), pat)
