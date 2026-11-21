"""Placeholder command-line subcommands for cDNA fusion-transcript panels (`nano-pcr rna ...`)."""
from __future__ import annotations


def _not_implemented(_args) -> int:
    raise RuntimeError(
        "The cDNA fusion-transcript module (`nano-pcr rna`) is currently in architecture sign-off "
        "and is not yet implemented in this release."
    )


def register_parser(subparsers) -> None:
    rna = subparsers.add_parser(
        "rna",
        help="design and verify cDNA fusion-transcript multiplex panels (planned)",
        description="cDNA fusion-transcript multiplex primer design (scheduled for upcoming 0.2.x release).",
    )
    rna.set_defaults(run=_not_implemented)
