"""Command line entry point: unified `nano-pcr design ...` as well as `nano-pcr <dna|rna> ...`."""
from __future__ import annotations

import argparse
import sys

from . import __version__
from .dna import cli as dna_cli
from .rna import cli as rna_cli
from .unified import register_unified_commands


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="nano-pcr",
        description="Unified multiplex PCR primer panel design pipeline for DNA, RNA fusions/PTDs, or both on Oxford Nanopore.",
    )
    parser.add_argument("--version", action="version", version=f"nano-pcr {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)
    register_unified_commands(subparsers)
    dna_cli.register_parser(subparsers)
    rna_cli.register_parser(subparsers)

    args = parser.parse_args(argv)
    try:
        return args.run(args)
    except (ValueError, FileNotFoundError, OSError, RuntimeError, KeyError) as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
