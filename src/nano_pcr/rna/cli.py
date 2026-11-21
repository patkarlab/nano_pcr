"""Command-line subcommands for RNA fusion-transcript panels (`nano-pcr rna ...`)."""
from __future__ import annotations

import argparse
import logging
import os
import subprocess
import sys
import tempfile

EXAMPLE_RNA_SETTINGS = """\
# Settings for nano_pcr RNA fusion-transcript panels.
# Paths may be absolute or relative to the folder holding this file.

[input]
# Leave fusions, transcripts, and controls empty to use the bundled curated haematology catalog.
fusions =
transcripts =
controls =
# Transcript exon/CDS annotation in RefSeq or GENCODE GFF3/GTF format (plain or .gz; required).
gff3 = /path/to/GRCh38_latest_genomic.gff.gz
# Reference genome in FASTA format with its .fai index (required).
genome = /path/to/hg38.fa
# Optional pre-built spliced transcriptome FASTA (built automatically from gff3 + genome if empty).
transcriptome_fasta =
# Optional: gnomAD variant frequencies, bgzip-compressed and tabix-indexed.
variants =
variant_frequency_fields = AF_grpmax, AF_sas, AF
fixed_primers =
ignore_regions =

[selection]
# Preset scope: pan | myeloid | lymphoid | poc
panel = poc
# Optional Proof-of-Concept subset selector: comma-separated fusion IDs, GENE5::GENE3, PAX5-PTD,
# KMT2A-PTD, wildcards like KMT2A::*, or @path/to/list.txt. Leave empty to include the full preset.
select_fusions =
max_clinical_tier = 3
include_controls = yes
include_ptd = yes
include_out_of_frame = yes
include_reciprocal = no

[product]
amplicon_size = 500
amplicon_min = 300
amplicon_max = 700
secondary_min = 150
secondary_max = 1200
junction_margin = 25
anchor_zone_width = 90

[rt]
# random_hexamer (default), pooled_3p_reverse, or outer_gsp
rt_priming = random_hexamer
rt_downstream_margin = 45

[controls]
min_control_intron = 3000

[umi]
# Default is no; set to yes to add Oxford Nanopore universal tails + UMIs.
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
max_homopolymer = 4
candidates_per_side = 25
tail_forward =
tail_reverse =

[conditions]
monovalent_mm = 50
divalent_mm = 1.5
dntp_mm = 0.6
primer_nm = 50

[variants]
max_variant_frequency = 0.01
pass_variants_only = yes

[specificity]
bwa_index =
transcriptome_bwa_index =
check_transcriptome = yes
paralog_policy = allow_declared
min_paralog_insert_diff = 10
transcript_product_limit = 4000
gdna_product_limit = 3000
threads = 4

[pools]
# Default 1 RNA pool; automatically raised to 2 only if a hard wild-type transcript conflict requires it.
pools = 1

[optimisation]
seed = 1
restarts = 3
iterations_per_anchor = 600
dimer_score = formula

[qc]
emit_qc_constructs = yes
emit_validation_mates = yes
max_primers_per_construct = 12

[output]
output_directory = rna_panel_output
prefix = rna_panel
"""


def _yes_no(text: str) -> bool:
    if text.lower() in ("y", "yes", "true", "1", "on"):
        return True
    if text.lower() in ("n", "no", "false", "0", "off"):
        return False
    raise argparse.ArgumentTypeError("answer yes or no")


def apply_rna_cli_overrides(settings, args) -> None:
    path_keys = (
        "fusions", "transcripts", "controls", "gff3", "genome", "transcriptome_fasta",
        "variants", "bwa_index", "transcriptome_bwa_index", "ignore_regions", "output_directory",
    )
    for key in path_keys:
        val = getattr(args, key, None)
        if val:
            setattr(settings, key, os.path.abspath(val))
    if getattr(args, "prefix", None):
        settings.prefix = args.prefix
    if getattr(args, "select_fusions", None):
        sel = args.select_fusions
        if sel.startswith("@") and not os.path.isabs(sel[1:]):
            sel = "@" + os.path.abspath(sel[1:])
        settings.select_fusions = sel
    scalar_keys = (
        "panel", "amplicon_size", "amplicon_min", "amplicon_max", "rt_priming",
        "umi", "pools", "dimer_score", "threads", "include_controls", "include_ptd",
        "paralog_policy", "check_transcriptome",
    )
    for key in scalar_keys:
        val = getattr(args, key, None)
        if val is not None:
            setattr(settings, key, val)


def _design(args) -> int:
    from .config import RnaSettings, load_rna_settings
    from .outputs import write_rna_outputs
    from .pipeline import log, run_rna_design

    settings = load_rna_settings(args.settings) if args.settings else RnaSettings()
    apply_rna_cli_overrides(settings, args)
    result = run_rna_design(settings)
    paths = write_rna_outputs(result)
    log.info("Finished RNA design in %.1f seconds. Report: %s", result.seconds, paths["report"])
    with open(paths["report"]) as handle:
        print(handle.read())
    return 0


def _list_fusions(args) -> int:
    from .catalog import load_fusions_catalog, select_junctions
    from .config import RnaSettings

    settings = RnaSettings(panel=args.panel or "pan", select_fusions=args.select_fusions or "")
    all_j = load_fusions_catalog(args.fusions or "")
    chosen = select_junctions(all_j, settings)
    print("junction_id\tpair_label\texon5\texon3\tjunction_class\tpanel_group\ttier\tpoc\treading_frame")
    for j in chosen:
        print(
            f"{j.junction_id}\t{j.pair_label}\t{j.exon5}\t{j.exon3}\t{j.junction_class}\t"
            f"{j.panel_group}\t{j.clinical_tier}\t{'yes' if j.poc else 'no'}\t{j.reading_frame}"
        )
    return 0


def _validate_fusions(args) -> int:
    from ..core.fasta import Genome
    from .catalog import (
        load_controls_catalog,
        load_fusions_catalog,
        load_transcript_catalog,
        validate_catalog,
    )
    from .transcripts import load_transcript_db

    tx_entries = load_transcript_catalog(args.transcripts or "")
    junctions = load_fusions_catalog(args.fusions or "")
    controls = load_controls_catalog(args.controls or "")
    wanted = (
        set(tx_entries)
        | {j.tx5 for j in junctions}
        | {j.tx3 for j in junctions}
        | {c.tx_id for c in controls}
    )
    genome = Genome(args.genome)
    try:
        tx_db = load_transcript_db(args.gff3, genome, wanted_accessions=wanted, include_all_for_transcriptome=False)
    finally:
        genome.close()

    issues = validate_catalog(tx_entries, junctions, controls, tx_db)
    errors = [i for i in issues if i.severity == "ERROR"]
    warnings = [i for i in issues if i.severity == "WARNING"]
    for issue in issues:
        print(f"[{issue.severity}] {issue.item_id}: {issue.message}")
    print(
        f"Validated {len(junctions)} junctions and {len(controls)} controls: "
        f"{len(errors)} error(s), {len(warnings)} warning(s)."
    )
    return 1 if errors else 0


def _fetch_variants(args) -> int:
    from ..core.fasta import Genome
    from ..core.gnomad import DEFAULT_FIELDS, DEFAULT_URL, fetch_variants
    from .catalog import load_controls_catalog, load_fusions_catalog, load_transcript_catalog
    from .transcripts import load_transcript_db

    logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
    tx_entries = load_transcript_catalog(args.transcripts or "")
    junctions = load_fusions_catalog(args.fusions or "")
    controls = load_controls_catalog(args.controls or "")
    wanted = (
        set(tx_entries)
        | {j.tx5 for j in junctions}
        | {j.tx3 for j in junctions}
        | {c.tx_id for c in controls}
    )
    genome = Genome(args.genome)
    try:
        tx_db = load_transcript_db(args.gff3, genome, wanted_accessions=wanted, include_all_for_transcriptome=False)
    finally:
        genome.close()

    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tmp:
        bed_path = tmp.name
        for tx_id in sorted(tx_db.by_id):
            tx = tx_db.by_id[tx_id]
            for ex in tx.exons:
                tmp.write(f"{tx.chrom}\t{ex.g_start - 1}\t{ex.g_end}\t{tx.gene}_exon_{ex.number}\n")
    try:
        kept = fetch_variants(
            bed_path, args.out, flank=args.flank, minimum_frequency=args.minimum_frequency,
            url_template=args.url or DEFAULT_URL, fields=DEFAULT_FIELDS,
        )
    finally:
        if os.path.exists(bed_path):
            os.remove(bed_path)
    print(f"Wrote {kept} variants to {args.out}")
    return 0


def _verify(args) -> int:
    repo_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    script = os.path.join(repo_root, "tools", "verify_rna_design.py")
    if not os.path.exists(script):
        raise FileNotFoundError(f"RNA verifier script not found at {script}")
    cmd = [sys.executable, script, args.prefix, args.gff3, args.genome]
    if args.fusions:
        cmd.extend(["--fusions", args.fusions])
    done = subprocess.run(cmd)
    return done.returncode


def add_rna_design_arguments(parser: argparse.ArgumentParser, include_shared: bool = True) -> None:
    parser.add_argument("--fusions", help="fusion junction TSV (omit to use bundled haematology catalog)")
    parser.add_argument("--transcripts", help="transcript catalog TSV (omit to use bundled catalog)")
    parser.add_argument("--controls", help="endogenous control TSV (omit to use bundled GUSB/TBP controls)")
    parser.add_argument("--gff3", help="RefSeq or GENCODE GFF3/GTF transcript annotation (plain or .gz)")
    parser.add_argument("--transcriptome-fasta", dest="transcriptome_fasta",
                        help="optional pre-built spliced transcriptome FASTA")
    parser.add_argument("--transcriptome-bwa-index", dest="transcriptome_bwa_index",
                        help="optional BWA index prefix of the spliced transcriptome")
    parser.add_argument("--panel", choices=["pan", "myeloid", "lymphoid", "poc"],
                        help="panel preset: pan, myeloid, lymphoid, or poc")
    parser.add_argument("--select", dest="select_fusions",
                        help="comma-separated fusions to design (e.g. 'BCR::ABL1,KMT2A::AFF1,PAX5-PTD,KMT2A-PTD' or @file)")
    parser.add_argument("--amplicon-min", dest="amplicon_min", type=int, help="minimum primary product size (default 300)")
    parser.add_argument("--amplicon-max", dest="amplicon_max", type=int, help="maximum primary product size (default 700)")
    parser.add_argument("--rt-priming", dest="rt_priming", choices=["random_hexamer", "pooled_3p_reverse", "outer_gsp"],
                        help="reverse-transcription priming mode (default random_hexamer)")
    parser.add_argument("--include-controls", dest="include_controls", type=_yes_no, metavar="yes|no",
                        help="include intron-spanning housekeeping controls (default yes)")
    parser.add_argument("--include-ptd", dest="include_ptd", type=_yes_no, metavar="yes|no",
                        help="include partial tandem duplications such as KMT2A-PTD and PAX5-PTD (default yes)")
    parser.add_argument("--paralog-policy", dest="paralog_policy", choices=["allow_declared", "strict_unique"],
                        help="paralog handling policy (default allow_declared)")
    parser.add_argument("--check-transcriptome", dest="check_transcriptome", type=_yes_no, metavar="yes|no",
                        help="search primers against full spliced transcriptome with BWA (default yes)")
    if include_shared:
        parser.add_argument("settings", nargs="?", help="settings file (see 'example-settings'); optional")
        parser.add_argument("--genome", help="reference genome in FASTA format, with its .fai index")
        parser.add_argument("--bwa-index", dest="bwa_index", help="prefix of the BWA index of the reference genome")
        parser.add_argument("--variants", help="bgzip+tabix gnomAD VCF")
        parser.add_argument("--ignore-regions", dest="ignore_regions", help="BED file of ignored genomic regions")
        parser.add_argument("--amplicon-size", dest="amplicon_size", type=int, help="target product size (default 500)")
        parser.add_argument("--umi", type=_yes_no, metavar="yes|no", help="add universal tails + UMIs (default no)")
        parser.add_argument("--pools", type=int, help="minimum number of RNA pools (default 1)")
        parser.add_argument("--dimer-score", dest="dimer_score", choices=["olivar", "formula"], help="dimer score model")
        parser.add_argument("--out", dest="output_directory", help="output folder")
        parser.add_argument("--prefix", help="prefix of output files")
        parser.add_argument("--threads", type=int, help="processor threads")


def register_parser(subparsers) -> None:
    rna = subparsers.add_parser(
        "rna",
        help="design and verify RNA fusion-transcript multiplex cDNA panels",
        description="Design multiplex cDNA PCR primer panels for known fusion transcripts and PTDs on Oxford Nanopore.",
    )
    commands = rna.add_subparsers(dest="rna_command", required=True)

    design = commands.add_parser(
        "design",
        help="design an RNA fusion panel",
        description="Design a multiplex RNA fusion panel (full catalog, lineage module, or Proof-of-Concept subset).",
    )
    add_rna_design_arguments(design, include_shared=True)
    design.set_defaults(run=_design)

    ls = commands.add_parser("list-fusions", help="list curated fusion junctions matching a preset or --select filter")
    ls.add_argument("--fusions", help="custom fusions.tsv (omit for bundled catalog)")
    ls.add_argument("--panel", choices=["pan", "myeloid", "lymphoid", "poc"], default="pan")
    ls.add_argument("--select", dest="select_fusions", help="filter by comma-separated pairs/IDs/wildcards")
    ls.set_defaults(run=_list_fusions)

    val = commands.add_parser("validate-fusions", help="verify catalog accessions, exons, PTD bounds, and CDS codon phase")
    val.add_argument("--fusions", help="fusions.tsv (omit for bundled catalog)")
    val.add_argument("--transcripts", help="transcripts.tsv (omit for bundled catalog)")
    val.add_argument("--controls", help="controls.tsv (omit for bundled catalog)")
    val.add_argument("--gff3", required=True, help="RefSeq/GENCODE GFF3 or GTF annotation")
    val.add_argument("--genome", required=True, help="indexed reference genome FASTA")
    val.set_defaults(run=_validate_fusions)

    fetch = commands.add_parser("fetch-variants", help="download gnomAD variants across all panel transcript exons")
    fetch.add_argument("--fusions", help="fusions.tsv (omit for bundled catalog)")
    fetch.add_argument("--transcripts", help="transcripts.tsv (omit for bundled catalog)")
    fetch.add_argument("--controls", help="controls.tsv (omit for bundled catalog)")
    fetch.add_argument("--gff3", required=True, help="RefSeq/GENCODE GFF3 or GTF annotation")
    fetch.add_argument("--genome", required=True, help="indexed reference genome FASTA")
    fetch.add_argument("--out", required=True, help="output .vcf.gz file")
    fetch.add_argument("--flank", type=int, default=120, help="intronic bases flanking each exon (default 120)")
    fetch.add_argument("--minimum-frequency", type=float, default=0.001)
    fetch.add_argument("--url", help="gnomAD URL template with {chrom}")
    fetch.set_defaults(run=_fetch_variants)

    example = commands.add_parser("example-settings", help="print an RNA settings file with all common options")
    example.set_defaults(run=lambda _args: print(EXAMPLE_RNA_SETTINGS) or 0)

    verify = commands.add_parser("verify", help="independently verify an RNA fusion panel design")
    verify.add_argument("prefix", help="output folder plus prefix (for example rna_panel_output/rna_panel)")
    verify.add_argument("gff3", help="RefSeq/GENCODE GFF3 or GTF annotation")
    verify.add_argument("genome", help="indexed reference genome FASTA")
    verify.add_argument("--fusions", help="custom fusions.tsv if used during design")
    verify.set_defaults(run=_verify)
