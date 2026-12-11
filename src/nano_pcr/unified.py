"""Unified single-command pipeline (`nano-pcr design --mode dna|rna|both ...`)."""
from __future__ import annotations

import configparser
import os
from typing import Dict, List, Optional

from .core.io_utils import pool_order, write_table
from .dna import cli as dna_cli
from .dna.config import PATH_KEYS as DNA_PATH_KEYS
from .dna.config import SECTIONS as DNA_SECTIONS
from .dna.config import Settings as DnaSettings
from .dna.config import _convert as _dna_convert
from .dna.outputs import write_outputs as write_dna_outputs
from .dna.pipeline import run_design as run_dna_design
from .rna import cli as rna_cli
from .rna.config import RnaSettings
from .rna.outputs import write_rna_outputs
from .rna.pipeline import run_rna_design

EXAMPLE_UNIFIED_SETTINGS = """\
# Unified nano_pcr pipeline settings (DNA, RNA fusion, or Combined DNA + RNA in one run).

[pipeline]
# Mode: dna | rna | both
mode = both

[input]
# Shared reference files
genome = /path/to/hg38.fa
variants =
variant_frequency_fields = AF_grpmax, AF_sas, AF
ignore_regions =
# DNA panel input (leave targets empty in mode = dna/both to use the bundled 51-gene Focused DNA Panel)
targets =
# RNA fusion panel inputs (gff3 required when mode = rna or both; leave fusions/transcripts/controls
# empty to use the bundled curated haematology catalog)
gff3 = /path/to/GRCh38_latest_genomic.gff.gz
fusions =
transcripts =
controls =

[selection]
# Optional DNA Proof-of-Concept gene subset (leave empty for all 51 genes, or e.g. NPM1, FLT3, CEBPA, TP53, UBTF)
select_dna =
# RNA fusion preset: pan | myeloid | lymphoid | poc
panel = poc
# Optional RNA Proof-of-Concept subset: e.g. BCR::ABL1, KMT2A::AFF1, PAX5-PTD, KMT2A-PTD, FIP1L1::PDGFRA
select_fusions =
include_controls = yes
include_ptd = yes
include_out_of_frame = yes
include_reciprocal = no

[amplicon]
# DNA amplicon settings (3,000 bp long-range Nanopore amplicons; 500-5,000 bp supported)
amplicon_size = 3000
size_tolerance = 0.10

[product]
# RNA fusion product window
amplicon_size = 500
amplicon_min = 300
amplicon_max = 700
junction_margin = 25

[rt]
rt_priming = random_hexamer

[umi]
# Shared UMI option across the pipeline (default is no)
umi = no
umi_forward = TTTVVVVTTVVVVTTVVVVTTVVVVTTT
umi_reverse = TTTVVVVTTVVVVTTVVVVTTVVVVTTT

[primer]
length_min = 18
length_max = 30
tm_min = 60.0
tm_opt = 61.5
tm_max = 63.0
gc_min = 0.30
gc_max = 0.65
tail_forward =
tail_reverse =

[specificity]
bwa_index =
check_transcriptome = yes
paralog_policy = allow_declared
threads = 4

[pools]
# Default: 1 DNA tube + 1 RNA tube (automatically raised to 2+ only if overlapping tiles or WT conflicts require it)
dna_pools = 1
rna_pools = 1

[optimisation]
seed = 1
restarts = 3
dimer_score = formula

[output]
output_directory = unified_panel_output
prefix = heme_panel
"""


def _detect_mode(args, parser_cfg: Optional[configparser.ConfigParser]) -> str:
    if getattr(args, "mode", None):
        return args.mode
    if parser_cfg is not None and parser_cfg.has_section("pipeline") and parser_cfg.has_option("pipeline", "mode"):
        val = parser_cfg.get("pipeline", "mode").strip().lower()
        if val in ("dna", "rna", "both"):
            return val

    has_dna = bool(getattr(args, "targets", None)) or bool(getattr(args, "select_dna", None))
    has_rna = any(
        bool(getattr(args, k, None))
        for k in ("gff3", "fusions", "select_fusions", "panel", "transcripts")
    )
    if parser_cfg is not None:
        if (
            (parser_cfg.has_option("input", "targets") and parser_cfg.get("input", "targets").strip())
            or (parser_cfg.has_option("selection", "select_dna") and parser_cfg.get("selection", "select_dna").strip())
        ):
            has_dna = True
        if (
            (parser_cfg.has_option("input", "gff3") and parser_cfg.get("input", "gff3").strip())
            or (parser_cfg.has_option("selection", "select_fusions") and parser_cfg.get("selection", "select_fusions").strip())
            or (parser_cfg.has_option("selection", "panel") and parser_cfg.get("selection", "panel").strip())
            or parser_cfg.has_section("product")
        ):
            has_rna = True

    if has_dna and has_rna:
        return "both"
    if has_rna:
        return "rna"
    return "dna"


def _load_dna_from_unified_ini(path: str) -> DnaSettings:
    parser = configparser.ConfigParser(interpolation=None)
    parser.optionxform = str
    with open(path) as handle:
        parser.read_file(handle)
    settings = DnaSettings(pools=1)
    from dataclasses import fields

    kinds = {f.name: type(getattr(settings, f.name)) for f in fields(DnaSettings)}
    base = os.path.dirname(os.path.abspath(path))
    for section in parser.sections():
        if section == "groups":
            for group, patterns in parser.items(section):
                settings.groups[group] = [p.strip() for p in patterns.split(",") if p.strip()]
            continue
        if section == "tiling":
            for pattern, text in parser.items(section):
                fold = int(text.strip().lower().rstrip("x"))
                if pattern == "default":
                    settings.tiling = fold
                else:
                    settings.tiling_rules[pattern] = fold
            continue
        if section == "pools":
            if parser.has_option("pools", "dna_pools"):
                settings.pools = int(parser.get("pools", "dna_pools").strip())
            elif parser.has_option("pools", "pools"):
                settings.pools = int(parser.get("pools", "pools").strip())
            continue
        if section not in DNA_SECTIONS:
            continue
        for key, text in parser.items(section):
            if key not in DNA_SECTIONS[section]:
                continue
            value = _dna_convert(key, text, kinds[key])
            if key in DNA_PATH_KEYS and value and not os.path.isabs(value):
                value = os.path.normpath(os.path.join(base, value))
            elif key == "select_dna" and isinstance(value, str) and value.startswith("@"):
                rel = value[1:]
                if not os.path.isabs(rel):
                    value = "@" + os.path.normpath(os.path.join(base, rel))
            setattr(settings, key, value)
    return settings


def _load_rna_from_unified_ini(path: str) -> RnaSettings:
    settings = rna_cli_load(path)
    parser = configparser.ConfigParser(interpolation=None)
    parser.optionxform = str
    with open(path) as handle:
        parser.read_file(handle)
    if parser.has_section("pools") and parser.has_option("pools", "rna_pools"):
        settings.pools = int(parser.get("pools", "rna_pools").strip())
    return settings


def rna_cli_load(path: str) -> RnaSettings:
    from .rna.config import load_rna_settings

    return load_rna_settings(path, ignore_unknown_sections=True)


def run_combined_design(dna_settings: DnaSettings, rna_settings: RnaSettings, out_dir: str, prefix: str) -> Dict[str, str]:
    """Run both DNA and RNA designs in one unified workflow and emit combined order, FASTA, and report files."""
    os.makedirs(out_dir, exist_ok=True)
    dna_settings.output_directory = out_dir
    dna_settings.prefix = f"{prefix}_dna"
    rna_settings.output_directory = out_dir
    rna_settings.prefix = f"{prefix}_rna"

    dna_res = run_dna_design(dna_settings)
    dna_paths = write_dna_outputs(dna_res)

    rna_res = run_rna_design(rna_settings)
    rna_paths = write_rna_outputs(rna_res)

    combined_order_path = os.path.join(out_dir, f"{prefix}.combined_order.tsv")
    combined_report_path = os.path.join(out_dir, f"{prefix}.combined_report.txt")
    combined_fasta_path = os.path.join(out_dir, f"{prefix}.combined_expected_products.fa")

    import csv

    order_rows: List[list] = []
    with open(dna_paths["order"], encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            raw_pool = row["pool"]
            plabel = raw_pool if raw_pool.startswith("DNA_") else f"DNA_{raw_pool}"
            seq = row["sequence"]
            order_rows.append([plabel, "DNA", row["name"], len(seq), seq])
    with open(rna_paths["order"], encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            seq = row["sequence"]
            order_rows.append([row["pool"], "RNA", row["primer"], len(seq), seq])

    order_rows.sort(key=lambda r: (0 if r[1] == "DNA" else 1, pool_order(r[0]), r[2]))
    write_table(combined_order_path, ["pool", "modality", "primer", "length", "sequence"], order_rows)

    # Build combined reference FASTA (DNA amplicons + RNA expected fusion/PTD/control/QC constructs).
    with open(combined_fasta_path, "w", encoding="utf-8") as out_fa:
        if "amplicons" in dna_paths and os.path.exists(dna_paths["amplicons"]):
            from .core.fasta import Genome

            g = Genome(dna_settings.genome)
            try:
                with open(dna_paths["amplicons"], encoding="utf-8") as amp_h:
                    for row in csv.DictReader(amp_h, delimiter="\t"):
                        chrom = g.resolve(row["chrom"])
                        s_pos = int(row.get("start") or row["amplicon_start"])
                        e_pos = int(row.get("end") or row["amplicon_end"])
                        seq = g.fetch(chrom, s_pos, e_pos).upper()
                        out_fa.write(f">DNA_{row['amplicon']} pool=DNA_{row['pool']} locus={chrom}:{s_pos}-{e_pos}\n")
                        for i in range(0, len(seq), 80):
                            out_fa.write(seq[i:i + 80] + "\n")
            finally:
                g.close()
        with open(rna_paths["expected_fasta"], encoding="utf-8") as rna_fa:
            out_fa.write(rna_fa.read())

    with open(dna_paths["report"]) as dh, open(rna_paths["report"]) as rh:
        dna_rep = dh.read()
        rna_rep = rh.read()

    dna_tubes = len({r[0] for r in order_rows if r[1] == "DNA"})
    rna_tubes = len({r[0] for r in order_rows if r[1] == "RNA"})
    summary = "\n".join([
        "========================================================================",
        "nano_pcr Unified Diagnostic Panel Summary (DNA + RNA)",
        "========================================================================",
        f"Total PCR reactions per patient: {dna_tubes + rna_tubes} ({dna_tubes} DNA pool(s) + {rna_tubes} RNA pool(s))",
        f"Total oligonucleotides to order: {len(order_rows)} (see {os.path.basename(combined_order_path)})",
        f"Unique molecular identifiers:    {'yes' if (dna_settings.umi or rna_settings.umi) else 'no'}",
        f"Combined reference FASTA:        {os.path.basename(combined_fasta_path)}",
        "",
        "--- PART A: GENOMIC DNA MODULE ---",
        dna_rep.strip(),
        "",
        "--- PART B: RNA FUSION & PTD MODULE ---",
        rna_rep.strip(),
        "",
    ])
    with open(combined_report_path, "w") as out_rep:
        out_rep.write(summary)

    return {
        "combined_order": combined_order_path,
        "combined_report": combined_report_path,
        "combined_fasta": combined_fasta_path,
        "dna_report": dna_paths["report"],
        "rna_report": rna_paths["report"],
    }


def _unified_design(args) -> int:
    cfg = None
    if args.settings:
        cfg = configparser.ConfigParser(interpolation=None)
        cfg.optionxform = str
        with open(args.settings) as handle:
            cfg.read_file(handle)

    mode = _detect_mode(args, cfg)
    if mode == "dna":
        from .dna.catalog import default_dna_data_path

        dna_settings = _load_dna_from_unified_ini(args.settings) if args.settings else DnaSettings(pools=1)
        for key in ("targets", "genome", "variants", "bwa_index", "ignore_regions", "output_directory", "prefix"):
            val = getattr(args, key, None)
            if val:
                setattr(dna_settings, key, os.path.abspath(val) if key != "prefix" else val)
        if getattr(args, "select_dna", None):
            dna_settings.select_dna = args.select_dna
        if not dna_settings.targets:
            dna_settings.targets = default_dna_data_path("focussed_dna_panel.hg38.bed")
        if getattr(args, "dna_amplicon_size", None) is not None:
            dna_settings.amplicon_size = args.dna_amplicon_size
        elif getattr(args, "amplicon_size", None) is not None:
            dna_settings.amplicon_size = args.amplicon_size
        if getattr(args, "dna_pools", None) is not None:
            dna_settings.pools = args.dna_pools
        elif getattr(args, "pools", None) is not None:
            dna_settings.pools = args.pools
        for key in ("size_tolerance", "threads", "umi", "dimer_score"):
            val = getattr(args, key, None)
            if val is not None:
                setattr(dna_settings, key, val)
        for rule in getattr(args, "tiling", None) or []:
            pattern, _, fold = rule.rpartition("=")
            number = int(fold.lower().rstrip("x"))
            if pattern:
                dna_settings.tiling_rules[pattern] = number
            else:
                dna_settings.tiling = number
        res = run_dna_design(dna_settings)
        paths = write_dna_outputs(res)
        with open(paths["report"]) as handle:
            print(handle.read())
        return 0

    if mode == "rna":
        rna_settings = _load_rna_from_unified_ini(args.settings) if args.settings else RnaSettings()
        rna_cli.apply_rna_cli_overrides(rna_settings, args)
        if getattr(args, "rna_amplicon_size", None) is not None:
            rna_settings.amplicon_size = args.rna_amplicon_size
        if getattr(args, "rna_pools", None) is not None:
            rna_settings.pools = args.rna_pools
        res = run_rna_design(rna_settings)
        paths = write_rna_outputs(res)
        with open(paths["report"]) as handle:
            print(handle.read())
        return 0

    # mode == "both"
    from .dna.catalog import default_dna_data_path

    dna_settings = _load_dna_from_unified_ini(args.settings) if args.settings else DnaSettings(pools=1)
    rna_settings = _load_rna_from_unified_ini(args.settings) if args.settings else RnaSettings(pools=1)

    out_dir = os.path.abspath(args.output_directory) if args.output_directory else (
        dna_settings.output_directory if args.settings else "unified_panel_output"
    )
    prefix = args.prefix or (dna_settings.prefix if args.settings else "heme_panel")

    for key in ("targets", "genome", "variants", "bwa_index", "ignore_regions"):
        val = getattr(args, key, None)
        if val:
            setattr(dna_settings, key, os.path.abspath(val))
    if getattr(args, "select_dna", None):
        dna_settings.select_dna = args.select_dna
    if not dna_settings.targets:
        dna_settings.targets = default_dna_data_path("focussed_dna_panel.hg38.bed")
    for key in ("size_tolerance", "threads", "umi", "dimer_score"):
        val = getattr(args, key, None)
        if val is not None:
            setattr(dna_settings, key, val)
    if getattr(args, "dna_amplicon_size", None) is not None:
        dna_settings.amplicon_size = args.dna_amplicon_size
    if getattr(args, "dna_pools", None) is not None:
        dna_settings.pools = args.dna_pools
    elif getattr(args, "pools", None) is not None:
        dna_settings.pools = args.pools
    for rule in getattr(args, "tiling", None) or []:
        pattern, _, fold = rule.rpartition("=")
        number = int(fold.lower().rstrip("x"))
        if pattern:
            dna_settings.tiling_rules[pattern] = number
        else:
            dna_settings.tiling = number

    rna_cli.apply_rna_cli_overrides(rna_settings, args)
    if getattr(args, "rna_amplicon_size", None) is not None:
        rna_settings.amplicon_size = args.rna_amplicon_size
    if getattr(args, "rna_pools", None) is not None:
        rna_settings.pools = args.rna_pools

    paths = run_combined_design(dna_settings, rna_settings, out_dir, prefix)
    with open(paths["combined_report"]) as handle:
        print(handle.read())
    return 0


def _unified_example(args) -> int:
    mode = getattr(args, "mode", "both") or "both"
    if mode == "dna":
        print(dna_cli.EXAMPLE_SETTINGS)
    elif mode == "rna":
        print(rna_cli.EXAMPLE_RNA_SETTINGS)
    else:
        print(EXAMPLE_UNIFIED_SETTINGS)
    return 0


def register_unified_commands(subparsers) -> None:
    """Register top-level unified commands (`design`, `example-settings`, `list-dna-genes`, `list-fusions`, etc.)."""
    design = subparsers.add_parser(
        "design",
        help="unified pipeline: design DNA, RNA fusion, or combined DNA+RNA panels in one command",
        description="Unified primer design pipeline with built-in DNA, RNA fusion/PTD, and combined modes.",
    )
    design.add_argument("--mode", choices=["dna", "rna", "both"],
                        help="pipeline mode: dna, rna, or both (auto-detected from inputs/settings if omitted)")
    design.add_argument("--targets",
                        help="genomic DNA targets in BED format (omit in mode=dna/both to use bundled 51-gene panel)")
    design.add_argument("--select-dna", dest="select_dna",
                        help="comma-separated DNA gene symbols, wildcards, or @file subset from the 51-gene panel")
    design.add_argument("--size-tolerance", dest="size_tolerance", type=float, help="DNA amplicon size tolerance")
    design.add_argument("--tiling", action="append", metavar="FOLD or PATTERN=FOLD", help="DNA N-fold tiling rule")
    design.add_argument("--dna-amplicon-size", dest="dna_amplicon_size", type=int, help="DNA target amplicon size")
    design.add_argument("--rna-amplicon-size", dest="rna_amplicon_size", type=int, help="RNA target product size")
    design.add_argument("--dna-pools", dest="dna_pools", type=int, help="minimum DNA pools (default 1 in unified mode)")
    design.add_argument("--rna-pools", dest="rna_pools", type=int, help="minimum RNA pools (default 1)")
    rna_cli.add_rna_design_arguments(design, include_shared=True)
    design.set_defaults(run=_unified_design)

    ex = subparsers.add_parser("example-settings", help="print example settings for dna, rna, or unified both mode")
    ex.add_argument("--mode", choices=["dna", "rna", "both"], default="both")
    ex.set_defaults(run=_unified_example)

    ls_dna = subparsers.add_parser("list-dna-genes", help="list the bundled 51-gene Focused DNA Panel or a --select filter")
    ls_dna.add_argument("--select", dest="select_dna", help="comma-separated DNA gene symbols, wildcards, or @file")
    ls_dna.set_defaults(run=dna_cli._list_dna_genes)

    ls = subparsers.add_parser("list-fusions", help="list curated RNA fusions/PTDs by preset or --select filter")
    ls.add_argument("--fusions", help="custom fusions.tsv (omit for bundled catalog)")
    ls.add_argument("--panel", choices=["pan", "myeloid", "lymphoid", "poc"], default="pan")
    ls.add_argument("--select", dest="select_fusions", help="comma-separated fusion pairs, IDs, or wildcards")
    ls.set_defaults(run=rna_cli._list_fusions)

    val = subparsers.add_parser("validate-fusions", help="validate fusion catalog exons and CDS reading frames")
    val.add_argument("--fusions", help="custom fusions.tsv (omit for bundled catalog)")
    val.add_argument("--transcripts", help="custom transcripts.tsv")
    val.add_argument("--controls", help="custom controls.tsv")
    val.add_argument("--gff3", required=True, help="RefSeq/GENCODE GFF3 or GTF")
    val.add_argument("--genome", required=True, help="indexed reference genome FASTA")
    val.set_defaults(run=rna_cli._validate_fusions)

    pl = subparsers.add_parser(
        "plate-order",
        help="split an order.tsv (or combined_order.tsv) into pool-isolated 96-well plate CSV and Excel .xlsx files",
    )
    pl.add_argument("order_tsv", help="path to <prefix>.order.tsv or <prefix>.combined_order.tsv")
    pl.add_argument("--out-dir", default="", help="output folder (default: <order_dir>/plate_orders)")
    pl.add_argument("--prefix", default="", help="filename prefix (default: derived from order_tsv)")
    pl.add_argument("--scale", default="25nm", help="synthesis scale code for vendor upload (default: 25nm)")
    pl.add_argument("--purification", default="STD", help="purification code for vendor upload (default: STD)")
    pl.add_argument("--fill", choices=["row", "column"], default="row",
                    help="96-well fill direction: row (A01..A12, default) or column (A01..H01)")
    pl.add_argument("--no-zero-pad", action="store_true", help="write wells as A1..H12 instead of A01..H12")
    pl.add_argument("--stock-um", type=float, default=100.0, help="stock concentration per well in uM (default: 100)")
    pl.add_argument("--target-nm", type=float, default=30.0,
                    help="target final per-primer concentration in PCR in nM (default: 30)")
    pl.set_defaults(run=_plate_order)


def _plate_order(args) -> int:
    from .core.plates import build_plate_orders

    res = build_plate_orders(
        order_tsv=args.order_tsv,
        out_dir=args.out_dir,
        prefix=args.prefix,
        scale=args.scale,
        purification=args.purification,
        fill=args.fill,
        zero_pad_wells=not args.no_zero_pad,
        stock_um=args.stock_um,
        target_primer_nm=args.target_nm,
    )
    print(f"Split {res['primers']} primers across {res['plates']} pool-isolated 96-well plate(s):")
    print(f"  Excel workbook : {res['xlsx']}")
    for csv_path in res["csvs"]:
        print(f"  Vendor CSV     : {csv_path}")
    return 0
