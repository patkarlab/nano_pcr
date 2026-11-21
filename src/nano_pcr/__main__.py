"""Command line entry point: nano-pcr <dna|rna> <command> ..."""
from __future__ import annotations

import argparse
import sys

from . import __version__
from .dna import cli as dna_cli
from .rna import cli as rna_cli


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="nano-pcr",
        description="Design multiplex PCR primer panels for DNA and RNA fusion amplicon sequencing on Oxford Nanopore.",
    )
    parser.add_argument("--version", action="version", version=f"nano-pcr {__version__}")
    modules = parser.add_subparsers(dest="module", required=True)
    dna_cli.register_parser(modules)
    rna_cli.register_parser(modules)

    args = parser.parse_args(argv)
    try:
        return args.run(args)
    except (ValueError, FileNotFoundError, OSError, RuntimeError, KeyError) as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
