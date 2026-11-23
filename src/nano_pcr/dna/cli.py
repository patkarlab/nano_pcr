"""Command-line subcommands for genomic DNA panels (`nano-pcr dna ...`)."""
from __future__ import annotations

import argparse
import logging
import os
import subprocess
import sys

EXAMPLE_SETTINGS = """\
# Settings for nano_pcr genomic DNA panels. Lines starting with # are comments.
# Paths may be absolute or relative to the folder that holds this file.

[input]
# Targets in BED format on the same genome build as the reference (required).
targets = targets.bed
# Reference genome in FASTA format with its .fai index (required).
genome = /path/to/hg38.fa
# Optional: variant frequencies, bgzip-compressed and tabix-indexed (see 'fetch-variants').
variants =
# INFO fields of the variant file to read; the highest value is used.
variant_frequency_fields = AF_grpmax, AF_sas, AF
# Optional: existing primers to keep (tab-separated: name, sequence, pool).
fixed_primers =
# Optional: BED file of regions in which extra binding sites are ignored (for example known false duplications).
ignore_regions =

[amplicon]
# Wanted amplicon size in bases, anywhere from 500 to 5000.
amplicon_size = 600
# Allowed deviation from the amplicon size, as a fraction (0.10 means 540 to 660).
size_tolerance = 0.10
# Bases added to both sides of every target.
target_padding = 0
# Smallest distance between a primer and the outer edge of a target (or merged region); internal tile
# primers of a multi-amplicon target lie inside the target, covered by adjacent overlapping tiles.
primer_margin = 15
# Targets closer together than this are covered together.
join_distance = 200
# Leave out an amplicon that turns out not to be needed, because every target base between its primers
# lies in enough other amplicons.
remove_redundant = yes

[tiling]
# How many different amplicons must cover every base. 1 is ordinary tiling.
default = 1
# Increased tiling for chosen targets, by name pattern (* stands for anything). A target can also carry
# the tag tiling=3 in its name in the BED file. Overlapping amplicons cannot share a pool, so increased
# tiling needs more pools; the report says how many.
# FLT3* = 3
# TP53|exon5* = 2

[umi]
# yes adds a unique molecular identifier, and a universal tail, to every primer.
umi = no
# The identifier of forward and reverse primers, written 5' to 3'. V stands for A, C or G.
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
max_homopolymer = 4
candidates_per_side = 20
# Tails added to the 5' end of every forward and reverse primer (leave empty for none). With umi = yes
# and no tails given here, the universal tails of the Oxford Nanopore identifier protocol are used.
tail_forward =
tail_reverse =

[conditions]
# Used for melting temperature calculation (primer3, nearest-neighbour model).
monovalent_mm = 50
divalent_mm = 1.5
dntp_mm = 0.6
primer_nm = 50

[variants]
# Primers may not overlap a variant at or above this allele frequency.
max_variant_frequency = 0.01
# Ignore VCF records that failed upstream quality filters (FILTER other than PASS or .).
pass_variants_only = yes

[specificity]
# Prefix of a BWA index of the same genome (the files prefix.bwt, prefix.sa and so on).
# Leave empty to skip the genome-wide specificity check.
bwa_index =
threads = 4

[pools]
# Smallest number of pools. More are used if overlapping amplicons would otherwise share a pool.
pools = 2

[optimisation]
seed = 1
restarts = 3
iterations_per_amplicon = 600
# Form of the dimer score: olivar (as in the Olivar software) or formula (Equation 2 of the SADDLE paper).
dimer_score = formula

[output]
output_directory = panel_output
prefix = panel

[groups]
# Optional: targets whose name matches a pattern are designed as a separate set of pools.
# gc_rich = CEBPA*
"""


def _yes_no(text: str) -> bool:
    if text.lower() in ("y", "yes", "true", "1", "on"):
        return True
    if text.lower() in ("n", "no", "false", "0", "off"):
        return False
    raise argparse.ArgumentTypeError("answer yes or no")


def _design(args) -> int:
    from .catalog import default_dna_data_path
    from .config import Settings, load_settings
    from .outputs import write_outputs
    from .pipeline import log, run_design

    settings = load_settings(args.settings) if args.settings else Settings()
    for key in ("targets", "genome", "variants", "bwa_index", "ignore_regions", "output_directory", "prefix"):
        value = getattr(args, key)
        if value:
            setattr(settings, key, os.path.abspath(value) if key != "prefix" else value)
    if getattr(args, "select_dna", None):
        settings.select_dna = args.select_dna
    if not settings.targets and settings.select_dna:
        settings.targets = default_dna_data_path("focussed_dna_panel.hg38.bed")
    for key in ("amplicon_size", "size_tolerance", "pools", "threads", "umi", "dimer_score"):
        value = getattr(args, key)
        if value is not None:
            setattr(settings, key, value)
    for rule in args.tiling or []:
        pattern, _, fold = rule.rpartition("=")
        try:
            number = int(fold.lower().rstrip("x"))
        except ValueError:
            raise ValueError(
                f"--tiling {rule}: give a fold such as 2, or a name pattern and a fold such as 'FLT3*=3'"
            ) from None
        if pattern:
            settings.tiling_rules[pattern] = number
        else:
            settings.tiling = number
    result = run_design(settings)
    paths = write_outputs(result)
    log.info("Finished in %.0f seconds. Report: %s", result.seconds, paths["report"])
    with open(paths["report"]) as handle:
        print(handle.read())
    return 0


def _list_dna_genes(args) -> int:
    from .catalog import load_dna_panel_catalog, match_dna_token, parse_dna_select_tokens

    rows = load_dna_panel_catalog()
    if getattr(args, "select_dna", None):
        tokens = parse_dna_select_tokens(args.select_dna)
        rows = [r for r in rows if any(match_dna_token(t, r["gene"], r["gene"]) for t in tokens)]
    print("gene\ttranscript\tchrom\tsheet_regions\tresolved_exons\tamplicons_3000bp\tdisease_group")
    for r in rows:
        print(
            f"{r['gene']}\t{r['transcript']}\t{r['chrom']}\t{r['sheet_regions']}\t"
            f"{r['resolved_exons']}\t{r['amplicons_3000bp']}\t{r['disease_group']}"
        )
    return 0


def _fetch_variants(args) -> int:
    from ..core.gnomad import DEFAULT_FIELDS, DEFAULT_URL, fetch_variants

    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
    flank = args.flank
    if args.amplicon_size:
        flank = max(flank, int(1.15 * args.amplicon_size) + 100)   # as far as a primer of such an amplicon can lie
    kept = fetch_variants(args.targets, args.out, flank=flank, minimum_frequency=args.minimum_frequency,
                          url_template=args.url or DEFAULT_URL, fields=DEFAULT_FIELDS)
    print(f"Wrote {kept} variants to {args.out}")
    return 0


def _verify(args) -> int:
    repo_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    script = os.path.join(repo_root, "tools", "verify_dna_design.py")
    if not os.path.exists(script):
        raise FileNotFoundError(f"Verifier script not found at {script}")
    done = subprocess.run([sys.executable, script, args.prefix, args.targets, args.genome])
    return done.returncode


def register_parser(subparsers) -> None:
    dna = subparsers.add_parser(
        "dna",
        help="design and verify genomic DNA multiplex amplicon panels",
        description="Design multiplex primer panels of uniform amplicon size for genomic DNA.",
    )
    commands = dna.add_subparsers(dest="dna_command", required=True)

    design = commands.add_parser(
        "design", help="design a panel",
        description="Design a panel. Everything can be given in a settings file, on the command line, or both; "
                    "the command line wins. Example: nano-pcr dna design --targets panel.bed "
                    "--genome hg38.fa --bwa-index hg38.fa --amplicon-size 3000 --umi no --out my_panel")
    design.add_argument("settings", nargs="?", help="settings file (see 'example-settings'); optional")
    design.add_argument("--targets", help="targets in BED format (omit with --select-dna to use bundled 51-gene panel)")
    design.add_argument("--select-dna", dest="select_dna",
                        help="comma-separated DNA gene symbols, wildcards, or @file subset")
    design.add_argument("--genome", help="reference genome in FASTA format, with its .fai index")
    design.add_argument("--bwa-index", dest="bwa_index", help="prefix of the BWA index of the same genome")
    design.add_argument("--variants", help="variant frequencies (see 'fetch-variants')")
    design.add_argument("--ignore-regions", dest="ignore_regions",
                        help="BED file of regions in which extra binding sites are ignored")
    design.add_argument("--amplicon-size", dest="amplicon_size", type=int, help="wanted amplicon size, 500 to 5000 bases")
    design.add_argument("--size-tolerance", dest="size_tolerance", type=float,
                        help="allowed deviation from the amplicon size as a fraction (default 0.10)")
    design.add_argument("--umi", type=_yes_no, metavar="yes|no",
                        help="add a unique molecular identifier and a universal tail to every primer")
    design.add_argument("--tiling", action="append", metavar="FOLD or PATTERN=FOLD",
                        help="how many different amplicons must cover every base: a number for all targets, or a "
                             "name pattern and a number, for example 'FLT3*=3'; may be given several times")
    design.add_argument("--pools", type=int, help="smallest number of pools (default 2)")
    design.add_argument("--dimer-score", dest="dimer_score", choices=["olivar", "formula"],
                        help="form of the dimer score")
    design.add_argument("--out", dest="output_directory", help="output folder")
    design.add_argument("--prefix", help="prefix of the output files")
    design.add_argument("--threads", type=int, help="number of processor threads to use")
    design.set_defaults(run=_design)

    ls_genes = commands.add_parser("list-genes", help="list the bundled 51-gene Focused DNA Panel or a --select-dna subset")
    ls_genes.add_argument("--select", dest="select_dna", help="comma-separated gene symbols, wildcards, or @file")
    ls_genes.set_defaults(run=_list_dna_genes)

    fetch = commands.add_parser("fetch-variants", help="download variant frequencies around the targets from gnomAD")
    fetch.add_argument("--targets", required=True, help="targets in BED format (hg38)")
    fetch.add_argument("--out", required=True, help="output file, ending in .vcf.gz")
    fetch.add_argument("--flank", type=int, default=1500, help="bases to include on each side of every target")
    fetch.add_argument("--amplicon-size", dest="amplicon_size", type=int,
                       help="amplicon size of the design; widens the flank so that it reaches every possible primer")
    fetch.add_argument("--minimum-frequency", type=float, default=0.001, help="smallest frequency to keep")
    fetch.add_argument("--url", help="address of the variant files, with {chrom} in place of the chromosome")
    fetch.set_defaults(run=_fetch_variants)

    example = commands.add_parser("example-settings", help="print a settings file with all common options")
    example.set_defaults(run=lambda _args: print(EXAMPLE_SETTINGS) or 0)

    verify = commands.add_parser("verify", help="independently verify a DNA panel design against targets and genome")
    verify.add_argument("prefix", help="output folder plus prefix (for example panel_output/panel)")
    verify.add_argument("targets", help="targets in BED format")
    verify.add_argument("genome", help="reference genome in FASTA format")
    verify.set_defaults(run=_verify)
