#!/usr/bin/env python3
"""Split a nano_pcr `<prefix>.order.tsv` into pool-isolated 96-well plate CSVs and an Excel `.xlsx` workbook."""
from __future__ import annotations

import argparse
import os
import sys

REPO_SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src")
if REPO_SRC not in sys.path:
    sys.path.insert(0, REPO_SRC)

from nano_pcr.core.plates import build_plate_orders  # noqa: E402


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Split a nano_pcr order.tsv into pool-isolated 96-well plate vendor CSVs and an .xlsx workbook."
    )
    parser.add_argument("order_tsv", help="path to <prefix>.order.tsv or <prefix>.combined_order.tsv")
    parser.add_argument("--out-dir", default="", help="output folder (default: <order_dir>/plate_orders)")
    parser.add_argument("--prefix", default="", help="filename prefix (default: derived from order_tsv)")
    parser.add_argument("--scale", default="25nm", help="synthesis scale code for vendor upload (default: 25nm)")
    parser.add_argument("--purification", default="STD", help="purification code for vendor upload (default: STD)")
    parser.add_argument("--fill", choices=["row", "column"], default="row",
                        help="96-well fill direction: row (A01..A12, default) or column (A01..H01)")
    parser.add_argument("--no-zero-pad", action="store_true", help="write wells as A1..H12 instead of A01..H12")
    parser.add_argument("--stock-um", type=float, default=100.0, help="stock concentration per well in uM (default: 100)")
    parser.add_argument("--target-nm", type=float, default=30.0,
                        help="target final per-primer concentration in PCR in nM (default: 30)")
    args = parser.parse_args(argv)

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


if __name__ == "__main__":
    sys.exit(main())
