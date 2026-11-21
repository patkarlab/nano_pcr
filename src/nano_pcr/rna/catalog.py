"""Curated fusion-transcript catalog loader, selector, and biological validator."""
from __future__ import annotations

import csv
import fnmatch
import os
from dataclasses import dataclass
from typing import Dict, Iterable, List, Sequence, Tuple

from .config import RnaSettings
from .transcripts import TranscriptDB, check_junction_reading_frame

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
JUNCTION_CLASSES = ("canonical_exon_exon", "exonic_breakpoint_zone", "itd_ptd")
READING_FRAMES = ("in_frame", "out_of_frame", "utr_5prime", "variable_cryptic", "noncoding")


def default_data_path(filename: str) -> str:
    return os.path.join(DATA_DIR, filename)


@dataclass(frozen=True)
class TranscriptEntry:
    gene: str
    tx_id: str
    chrom: str
    strand: str
    paralog_family: str = ""
    notes: str = ""


@dataclass(frozen=True)
class JunctionSpec:
    junction_id: str               # unique per expanded (exon5, exon3) junction
    fusion_id: str                 # catalog row identifier
    gene5: str
    tx5: str
    exon5: int
    gene3: str
    tx3: str
    exon3: int
    junction_class: str            # canonical_exon_exon | exonic_breakpoint_zone | itd_ptd
    exonic_zone3_lo: int = 0       # 1-based offset inside exon3 (for exonic_breakpoint_zone)
    exonic_zone3_hi: int = 0       # 1-based offset inside exon3 (for exonic_breakpoint_zone)
    cryptic_insertion_max: int = 0 # max intronic pseudoexon bases tolerated at junction
    reading_frame: str = "in_frame"
    panel_group: str = "both"      # myeloid | lymphoid | both
    clinical_tier: int = 1
    poc: bool = False
    is_reciprocal: bool = False
    disease: str = ""
    references: str = ""
    verification_status: str = "verified"
    background_note: str = ""

    @property
    def pair_label(self) -> str:
        if self.junction_class == "itd_ptd":
            return f"{self.gene5}-PTD"
        return f"{self.gene5}::{self.gene3}"


@dataclass(frozen=True)
class ControlSpec:
    control_id: str
    gene: str
    tx_id: str
    exon_f: int
    exon_r: int
    expression_level: str          # moderate | low
    min_intron_bp: int = 3000
    notes: str = ""


def _expand_exons(spec: str) -> List[int]:
    """Expand '9', '8,9,10', or '9..12' into a sorted list of unique 1-based exon integers."""
    result: List[int] = []
    for token in spec.replace(";", ",").split(","):
        token = token.strip()
        if not token:
            continue
        if token.lower().startswith("e") and token[1:2].isdigit():
            token = token[1:]
        if ".." in token:
            lo_s, _, hi_s = token.partition("..")
            lo, hi = int(lo_s.strip()), int(hi_s.strip())
            if lo > hi:
                raise ValueError(f"Invalid exon range '{token}': start > end")
            result.extend(range(lo, hi + 1))
        elif "-" in token:
            lo_s, _, hi_s = token.partition("-")
            lo, hi = int(lo_s.strip()), int(hi_s.strip())
            if lo > hi:
                raise ValueError(f"Invalid exon range '{token}': start > end")
            result.extend(range(lo, hi + 1))
        else:
            result.append(int(token))
    if not result:
        raise ValueError(f"Empty exon specification '{spec}'")
    return sorted(dict.fromkeys(result))


def _parse_zone(spec: str) -> Tuple[int, int]:
    spec = (spec or "").strip()
    if not spec or spec in ("-", "0", "none"):
        return 0, 0
    sep = ".." if ".." in spec else "-"
    if sep in spec:
        lo_s, _, hi_s = spec.partition(sep)
        lo, hi = int(lo_s.strip()), int(hi_s.strip())
        if lo < 1 or lo > hi:
            raise ValueError(f"Invalid exonic breakpoint zone '{spec}'")
        return lo, hi
    pos = int(spec)
    return pos, pos


def _parse_bool(text: str, default: bool = False) -> bool:
    val = (text or "").strip().lower()
    if not val:
        return default
    return val in ("1", "y", "yes", "true", "on")


def _read_tsv(path: str) -> List[Dict[str, str]]:
    if not os.path.exists(path):
        raise FileNotFoundError(f"Catalog file not found: {path}")
    rows: List[Dict[str, str]] = []
    with open(path, encoding="utf-8") as handle:
        filtered = (line for line in handle if line.strip() and not line.lstrip().startswith("#"))
        reader = csv.DictReader(filtered, delimiter="\t")
        for row in reader:
            rows.append({k.strip(): (v.strip() if v is not None else "") for k, v in row.items() if k is not None})
    return rows


def load_transcript_catalog(path: str = "") -> Dict[str, TranscriptEntry]:
    target = path or default_data_path("transcripts.tsv")
    if not os.path.exists(target):
        return {}
    entries: Dict[str, TranscriptEntry] = {}
    for row in _read_tsv(target):
        gene = row["gene"]
        tx_id = row["tx_id"]
        entries[tx_id] = TranscriptEntry(
            gene=gene,
            tx_id=tx_id,
            chrom=row.get("chrom", ""),
            strand=row.get("strand", "+"),
            paralog_family=row.get("paralog_family", ""),
            notes=row.get("notes", ""),
        )
    return entries


def load_fusions_catalog(path: str = "") -> List[JunctionSpec]:
    target = path or default_data_path("fusions.tsv")
    rows = _read_tsv(target)
    junctions: List[JunctionSpec] = []
    seen_ids: set = set()
    for row in rows:
        fusion_id = row["fusion_id"]
        jclass = row.get("junction_class", "canonical_exon_exon") or "canonical_exon_exon"
        if jclass not in JUNCTION_CLASSES:
            raise ValueError(f"{fusion_id}: unknown junction_class '{jclass}' (expected {', '.join(JUNCTION_CLASSES)})")
        rframe = row.get("reading_frame", "in_frame") or "in_frame"
        if rframe not in READING_FRAMES:
            raise ValueError(f"{fusion_id}: unknown reading_frame '{rframe}'")
        exons5 = _expand_exons(row["exon5"])
        exons3 = _expand_exons(row["exon3"])
        zone_lo, zone_hi = _parse_zone(row.get("exonic_zone3", ""))
        cryptic_max = int(row.get("cryptic_insertion_max", "0") or "0")
        tier = int(row.get("clinical_tier", "1") or "1")
        poc = _parse_bool(row.get("poc", ""), default=False)
        is_recip = _parse_bool(row.get("is_reciprocal", ""), default=False)
        multi = len(exons5) > 1 or len(exons3) > 1
        for e5 in exons5:
            for e3 in exons3:
                jid = f"{fusion_id}_e{e5}_e{e3}" if multi else fusion_id
                if jid in seen_ids:
                    raise ValueError(f"Duplicate junction_id '{jid}' in {target}")
                seen_ids.add(jid)
                junctions.append(
                    JunctionSpec(
                        junction_id=jid,
                        fusion_id=fusion_id,
                        gene5=row["gene5"],
                        tx5=row["tx5"],
                        exon5=e5,
                        gene3=row["gene3"],
                        tx3=row["tx3"],
                        exon3=e3,
                        junction_class=jclass,
                        exonic_zone3_lo=zone_lo,
                        exonic_zone3_hi=zone_hi,
                        cryptic_insertion_max=cryptic_max,
                        reading_frame=rframe,
                        panel_group=(row.get("panel_group", "both") or "both").lower(),
                        clinical_tier=tier,
                        poc=poc,
                        is_reciprocal=is_recip,
                        disease=row.get("disease", ""),
                        references=row.get("references", ""),
                        verification_status=row.get("verification_status", "verified") or "verified",
                        background_note=row.get("background_note", ""),
                    )
                )
    return junctions


def load_controls_catalog(path: str = "") -> List[ControlSpec]:
    target = path or default_data_path("controls.tsv")
    if not os.path.exists(target):
        return []
    controls: List[ControlSpec] = []
    for row in _read_tsv(target):
        controls.append(
            ControlSpec(
                control_id=row["control_id"],
                gene=row["gene"],
                tx_id=row["tx_id"],
                exon_f=int(row["exon_f"]),
                exon_r=int(row["exon_r"]),
                expression_level=row.get("expression_level", "moderate") or "moderate",
                min_intron_bp=int(row.get("min_intron_bp", "3000") or "3000"),
                notes=row.get("notes", ""),
            )
        )
    return controls


def _parse_select_tokens(select_spec: str) -> List[str]:
    spec = (select_spec or "").strip()
    if not spec:
        return []
    if spec.startswith("@"):
        list_path = spec[1:].strip()
        if not os.path.exists(list_path):
            raise FileNotFoundError(f"Fusion selection file not found: {list_path}")
        with open(list_path, encoding="utf-8") as handle:
            raw = "\n".join(line for line in handle if line.strip() and not line.lstrip().startswith("#"))
    else:
        raw = spec
    tokens: List[str] = []
    for part in raw.replace(";", ",").replace("\n", ",").split(","):
        tok = part.strip()
        if tok:
            tokens.append(tok)
    return tokens


def _matches_token(junc: JunctionSpec, token: str) -> bool:
    u_tok = token.upper().strip()
    aliases = {
        junc.junction_id.upper(),
        junc.fusion_id.upper(),
        f"{junc.gene5}::{junc.gene3}".upper(),
        f"{junc.gene5}-{junc.gene3}".upper(),
        f"{junc.gene5}_{junc.gene3}".upper(),
        junc.pair_label.upper(),
    }
    if junc.junction_class == "itd_ptd":
        g = junc.gene5.upper()
        aliases.update({f"{g}-PTD", f"{g}_PTD", f"{g}-ITD", f"{g}_ITD", f"{g}AMP", f"{g}-AMP", f"{g}-TD", f"{g}_TD"})
    if any(ch in u_tok for ch in "*?[]"):
        return any(fnmatch.fnmatchcase(alias, u_tok) for alias in aliases)
    return u_tok in aliases


def select_junctions(all_junctions: Sequence[JunctionSpec], settings: RnaSettings) -> List[JunctionSpec]:
    """Filter catalog junctions by panel preset, options, and optional explicit `--select` list."""
    tokens = _parse_select_tokens(settings.select_fusions)
    if tokens:
        matched_ids: set = set()
        unmatched: List[str] = []
        for token in tokens:
            hits = [j.junction_id for j in all_junctions if _matches_token(j, token)]
            if not hits:
                unmatched.append(token)
            else:
                matched_ids.update(hits)
        if unmatched:
            available = sorted({j.pair_label for j in all_junctions})
            preview = ", ".join(available[:20]) + (" ..." if len(available) > 20 else "")
            raise ValueError(
                f"Requested fusion selector(s) matched no catalog entries: {', '.join(unmatched)}. "
                f"Available pairs include: {preview}"
            )
        selected = [j for j in all_junctions if j.junction_id in matched_ids]
    else:
        selected = []
        for j in all_junctions:
            if j.clinical_tier > settings.max_clinical_tier:
                continue
            if not settings.include_ptd and j.junction_class == "itd_ptd":
                continue
            if not settings.include_out_of_frame and j.reading_frame == "out_of_frame":
                continue
            if not settings.include_reciprocal and j.is_reciprocal:
                continue
            if settings.panel == "poc":
                if not j.poc:
                    continue
            elif settings.panel == "myeloid":
                if j.panel_group not in ("myeloid", "both"):
                    continue
            elif settings.panel == "lymphoid":
                if j.panel_group not in ("lymphoid", "both"):
                    continue
            selected.append(j)

    if not selected:
        raise ValueError("No fusion junctions remain after applying selection filters")
    return selected


@dataclass
class ValidationIssue:
    severity: str       # "ERROR" or "WARNING"
    item_id: str
    message: str


def validate_catalog(
    tx_entries: Dict[str, TranscriptEntry],
    junctions: Iterable[JunctionSpec],
    controls: Iterable[ControlSpec],
    tx_db: TranscriptDB,
) -> List[ValidationIssue]:
    """Verify catalog transcripts, exon numbers, PTD/exonic geometry, control introns, and CDS codon phases."""
    issues: List[ValidationIssue] = []

    for acc, entry in tx_entries.items():
        try:
            tx = tx_db.resolve(acc)
        except KeyError:
            issues.append(ValidationIssue("ERROR", acc, f"Transcript {acc} ({entry.gene}) missing from annotation"))
            continue
        if entry.strand and tx.strand != entry.strand:
            issues.append(ValidationIssue("ERROR", acc, f"Strand mismatch: catalog has {entry.strand}, GFF has {tx.strand}"))

    for junc in junctions:
        try:
            tx5 = tx_db.resolve(junc.tx5)
        except KeyError:
            issues.append(ValidationIssue("ERROR", junc.junction_id, f"5' transcript {junc.tx5} ({junc.gene5}) not found"))
            continue
        try:
            tx3 = tx_db.resolve(junc.tx3)
        except KeyError:
            issues.append(ValidationIssue("ERROR", junc.junction_id, f"3' transcript {junc.tx3} ({junc.gene3}) not found"))
            continue

        if not 1 <= junc.exon5 <= tx5.exon_count:
            issues.append(ValidationIssue(
                "ERROR", junc.junction_id,
                f"5' exon {junc.exon5} out of range for {tx5.tx_id} (1..{tx5.exon_count})"
            ))
            continue
        if not 1 <= junc.exon3 <= tx3.exon_count:
            issues.append(ValidationIssue(
                "ERROR", junc.junction_id,
                f"3' exon {junc.exon3} out of range for {tx3.tx_id} (1..{tx3.exon_count})"
            ))
            continue

        ex3 = tx3.get_exon(junc.exon3)
        if junc.junction_class == "itd_ptd":
            if tx5.tx_id != tx3.tx_id:
                issues.append(ValidationIssue(
                    "ERROR", junc.junction_id,
                    f"itd_ptd requires identical 5' and 3' transcript, got {tx5.tx_id} vs {tx3.tx_id}"
                ))
            if junc.exon5 <= junc.exon3:
                issues.append(ValidationIssue(
                    "ERROR", junc.junction_id,
                    f"itd_ptd requires downstream donor exon5 ({junc.exon5}) > upstream acceptor exon3 ({junc.exon3})"
                ))

        if junc.junction_class == "exonic_breakpoint_zone":
            if junc.exonic_zone3_hi <= 0 or junc.exonic_zone3_hi >= ex3.length:
                issues.append(ValidationIssue(
                    "ERROR", junc.junction_id,
                    f"exonic_zone3 {junc.exonic_zone3_lo}..{junc.exonic_zone3_hi} invalid "
                    f"for exon {junc.exon3} (len {ex3.length})"
                ))
        elif tx5.has_cds and tx3.has_cds and junc.reading_frame in ("in_frame", "out_of_frame", "utr_5prime"):
            computed = check_junction_reading_frame(tx5, junc.exon5, tx3, junc.exon3)
            if computed != junc.reading_frame:
                issues.append(ValidationIssue(
                    "WARNING", junc.junction_id,
                    f"CDS phase check computed '{computed}', catalog declares '{junc.reading_frame}'"
                ))

    for ctrl in controls:
        try:
            tx = tx_db.resolve(ctrl.tx_id)
        except KeyError:
            issues.append(ValidationIssue("ERROR", ctrl.control_id, f"Control transcript {ctrl.tx_id} not found"))
            continue
        if not (1 <= ctrl.exon_f < ctrl.exon_r <= tx.exon_count):
            issues.append(ValidationIssue(
                "ERROR", ctrl.control_id,
                f"Control exons {ctrl.exon_f}->{ctrl.exon_r} invalid for {tx.tx_id} (1..{tx.exon_count})"
            ))
            continue
        intron_bp = tx.genomic_intron_span(tx.get_exon(ctrl.exon_f).tx_end, tx.get_exon(ctrl.exon_r).tx_start)
        if intron_bp < ctrl.min_intron_bp:
            issues.append(ValidationIssue(
                "ERROR", ctrl.control_id,
                f"Control {ctrl.gene} intron span {intron_bp} bp < required {ctrl.min_intron_bp} bp"
            ))

    return issues
