"""Split `<prefix>.order.tsv` (or `.combined_order.tsv`) into pool-isolated 96-well plate CSV and `.xlsx` files."""
from __future__ import annotations

import csv
import os
import re
import zipfile
from collections import defaultdict
from typing import Dict, List, Tuple
from xml.sax.saxutils import escape as xml_escape

from .io_utils import pool_order

ROWS_96 = "ABCDEFGH"
COLS_96 = list(range(1, 13))


def _natural_primer_key(name: str) -> Tuple[str, int, int, str]:
    """Keep `<GENE>_<NUM>_F` immediately followed by `<GENE>_<NUM>_R` so pairs never split across plates."""
    m = re.match(r"^(.+?)(?:_(\d+))?_(F|R|FWD|REV)$", name, re.IGNORECASE)
    if m:
        stem = m.group(1)
        num = int(m.group(2)) if m.group(2) is not None else 0
        side_rank = 0 if m.group(3).upper().startswith("F") else 1
        return (stem, num, side_rank, name)
    return (name, 0, 2, name)


def _well_positions(fill: str = "row", zero_pad: bool = True) -> List[str]:
    fmt = "{r}{c:02d}" if zero_pad else "{r}{c}"
    if fill == "column":
        return [fmt.format(r=r, c=c) for c in COLS_96 for r in ROWS_96]
    return [fmt.format(r=r, c=c) for r in ROWS_96 for c in COLS_96]


def read_order_tsv(path: str) -> List[Dict[str, str]]:
    """Read DNA `order.tsv`, RNA `order.tsv`, or unified `combined_order.tsv`."""
    primers: List[Dict[str, str]] = []
    with open(path, encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            name = (row.get("name") or row.get("primer") or "").strip()
            seq = (row.get("sequence") or "").strip().upper()
            pool = (row.get("pool") or "1").strip()
            if not name or not seq:
                continue
            primers.append({"name": name, "sequence": seq, "pool": pool, "length": str(len(seq))})
    if not primers:
        raise ValueError(f"No primer rows found in {path}")
    return primers


def _safe_pool_tag(pool: str) -> str:
    clean = re.sub(r"[^A-Za-z0-9]+", "_", pool).strip("_")
    return f"Pool{clean}" if clean.isdigit() else clean


def _col_letter(col_idx_1based: int) -> str:
    out = ""
    n = col_idx_1based
    while n > 0:
        n, rem = divmod(n - 1, 26)
        out = chr(65 + rem) + out
    return out


def _sheet_xml(rows: List[List[object]]) -> str:
    lines = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
        "  <sheetData>",
    ]
    for r_idx, row in enumerate(rows, 1):
        style_attr = ' s="1"' if r_idx == 1 else ""
        cells = []
        for c_idx, val in enumerate(row, 1):
            if val is None or val == "":
                continue
            ref = f"{_col_letter(c_idx)}{r_idx}"
            if isinstance(val, (int, float)) and not isinstance(val, bool):
                cells.append(f'<c r="{ref}"{style_attr}><v>{val}</v></c>')
            else:
                text = xml_escape(str(val))
                cells.append(
                    f'<c r="{ref}" t="inlineStr"{style_attr}><is><t xml:space="preserve">{text}</t></is></c>'
                )
        lines.append(f'    <row r="{r_idx}">' + "".join(cells) + "</row>")
    lines.extend(["  </sheetData>", "</worksheet>"])
    return "\n".join(lines)


def write_xlsx_workbook(path: str, sheets: List[Tuple[str, List[List[object]]]]) -> None:
    """Write a native zero-dependency Office Open XML `.xlsx` workbook."""
    content_types = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">',
        '  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
        '  <Default Extension="xml" ContentType="application/xml"/>',
        '  <Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
        '  <Override PartName="/xl/styles.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
    ]
    wb_sheets = []
    wb_rels = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
        '  <Relationship Id="rIdStyles" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>',
    ]
    for idx, (raw_title, _rows) in enumerate(sheets, 1):
        title = xml_escape(re.sub(r"[:\\/?*\[\]]", "_", raw_title)[:31])
        content_types.append(
            f'  <Override PartName="/xl/worksheets/sheet{idx}.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        )
        wb_sheets.append(f'    <sheet name="{title}" sheetId="{idx}" r:id="rId{idx}"/>')
        wb_rels.append(
            f'  <Relationship Id="rId{idx}" '
            f'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
            f'Target="worksheets/sheet{idx}.xml"/>'
        )
    content_types.append("</Types>")
    wb_rels.append("</Relationships>")

    root_rels = "\n".join([
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
        '  <Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="xl/workbook.xml"/>',
        "</Relationships>",
    ])
    workbook_xml = "\n".join([
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">',
        "  <sheets>",
        *wb_sheets,
        "  </sheets>",
        "</workbook>",
    ])
    styles_xml = "\n".join([
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
        '  <fonts count="2"><font><sz val="11"/><name val="Calibri"/></font>'
        '<font><b/><sz val="11"/><name val="Calibri"/></font></fonts>',
        '  <fills count="2"><fill><patternFill patternType="none"/></fill>'
        '<fill><patternFill patternType="gray125"/></fill></fills>',
        '  <borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>',
        '  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>',
        '  <cellXfs count="2">'
        '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
        '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>'
        "</cellXfs>",
        "</styleSheet>",
    ])

    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", "\n".join(content_types))
        zf.writestr("_rels/.rels", root_rels)
        zf.writestr("xl/workbook.xml", workbook_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", "\n".join(wb_rels))
        zf.writestr("xl/styles.xml", styles_xml)
        for idx, (_title, rows) in enumerate(sheets, 1):
            zf.writestr(f"xl/worksheets/sheet{idx}.xml", _sheet_xml(rows))


def build_plate_orders(
    order_tsv: str,
    out_dir: str = "",
    prefix: str = "",
    scale: str = "25nm",
    purification: str = "STD",
    fill: str = "row",
    zero_pad_wells: bool = True,
    stock_um: float = 100.0,
    target_primer_nm: float = 30.0,
) -> Dict[str, object]:
    """Split an order TSV into pool-isolated 96-well plate CSVs and a multi-tab `.xlsx` workbook."""
    primers = read_order_tsv(order_tsv)
    base_dir = out_dir or os.path.join(os.path.dirname(os.path.abspath(order_tsv)), "plate_orders")
    os.makedirs(base_dir, exist_ok=True)
    if not prefix:
        stem = os.path.basename(order_tsv)
        for suffix in (".combined_order.tsv", ".order.tsv", ".tsv"):
            if stem.endswith(suffix):
                stem = stem[: -len(suffix)]
                break
        prefix = stem or "panel"

    by_pool: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for p in primers:
        by_pool[p["pool"]].append(p)

    wells = _well_positions(fill=fill, zero_pad=zero_pad_wells)
    csv_paths: List[str] = []
    plate_sheets: List[Tuple[str, List[List[object]]]] = []
    map_rows: List[List[object]] = [["96-Well Visual Plate Maps (Primer Names by Well)"]]
    summary_rows: List[List[object]] = [
        [
            "Plate_ID", "Pool", "Plate_Number", "Wells_Used", "First_Well", "Last_Well",
            "Stock_Conc_uM", "Equal_Vol_Per_Well_uL", "Pool_Mix_Total_uL",
            "Per_Primer_in_Mix_nM", f"uL_Mix_per_25uL_PCR_for_{target_primer_nm:.0f}nM",
            f"uL_Mix_per_50uL_PCR_for_{target_primer_nm:.0f}nM", "Vendor_CSV_File",
        ]
    ]

    for pool in sorted(by_pool, key=pool_order):
        pool_primers = sorted(by_pool[pool], key=lambda r: _natural_primer_key(r["name"]))
        pool_tag = _safe_pool_tag(pool)
        n_pool = len(pool_primers)
        per_primer_nm = (stock_um * 1000.0) / n_pool
        ul_25 = round((target_primer_nm * 25.0) / per_primer_nm, 2)
        ul_50 = round((target_primer_nm * 50.0) / per_primer_nm, 2)

        total_plates = (n_pool + 95) // 96
        for p_idx in range(total_plates):
            chunk = pool_primers[p_idx * 96 : (p_idx + 1) * 96]
            plate_id = f"{pool_tag}_Plate{p_idx + 1}"
            csv_name = f"{prefix}_{plate_id}.csv"
            csv_path = os.path.join(base_dir, csv_name)
            csv_paths.append(csv_path)

            sheet_table: List[List[object]] = [
                ["Well Position", "Name", "Sequence", "Scale", "Purification", "Length", "Pool"]
            ]
            well_to_name: Dict[Tuple[str, int], str] = {}

            with open(csv_path, "w", newline="", encoding="utf-8") as cf:
                writer = csv.writer(cf, lineterminator="\n")
                writer.writerow(["Well Position", "Name", "Sequence", "Scale", "Purification"])
                for w_pos, item in zip(wells, chunk):
                    writer.writerow([w_pos, item["name"], item["sequence"], scale, purification])
                    sheet_table.append([
                        w_pos, item["name"], item["sequence"], scale, purification, int(item["length"]), pool
                    ])
                    well_to_name[(w_pos[0], int(w_pos[1:]))] = item["name"]

            plate_sheets.append((plate_id, sheet_table))
            summary_rows.append([
                plate_id,
                pool,
                f"{p_idx + 1} of {total_plates}",
                len(chunk),
                wells[0],
                wells[len(chunk) - 1],
                stock_um,
                10,
                n_pool * 10,
                round(per_primer_nm, 1),
                ul_25,
                ul_50,
                csv_name,
            ])

            map_rows.append([])
            map_rows.append([f"{plate_id} (Pool {pool}, {len(chunk)} wells)"])
            map_rows.append(["Row/Col", *COLS_96])
            for r_char in ROWS_96:
                map_rows.append([r_char, *[well_to_name.get((r_char, c_num), "") for c_num in COLS_96]])

    summary_rows.append([])
    summary_rows.append(["Bench Pooling Instructions:"])
    summary_rows.append([
        f"1. Order plates resuspended at {stock_um:.0f} uM in IDTE / 1x TE pH 8.0 "
        f"(or resuspend lyophilised wells to {stock_um:.0f} uM)."
    ])
    summary_rows.append([
        "2. Pool 1 and Pool 2 are strictly isolated on separate 96-well plates "
        "so multichannel pipettes never cross-contaminate pools."
    ])
    summary_rows.append([
        "3. Transfer 10 uL from every occupied well of a pool's plate(s) into "
        "that pool's master reservoir tube and vortex thoroughly."
    ])
    summary_rows.append([
        f"4. Add the exact volume shown in 'uL_Mix_per_25uL_PCR_for_{target_primer_nm:.0f}nM' "
        "(or 50uL) into each pool's PCR reaction."
    ])

    xlsx_path = os.path.join(base_dir, f"{prefix}_96well_plates.xlsx")
    write_xlsx_workbook(xlsx_path, [("Summary_&_Pooling", summary_rows), *plate_sheets, ("Plate_Maps", map_rows)])
    return {"xlsx": xlsx_path, "csvs": csv_paths, "plates": len(plate_sheets), "primers": len(primers)}
