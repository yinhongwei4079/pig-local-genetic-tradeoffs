#!/usr/bin/env python3
"""Combine generated supplementary TSV tables into a styled XLSX workbook."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table-dir", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    files = sorted(args.table_dir.glob("ST*.tsv"))
    if not files:
        raise RuntimeError(f"No supplementary TSV files under {args.table_dir}")
    wb = Workbook()
    wb.remove(wb.active)
    for path in files:
        title = path.stem[:31]
        ws = wb.create_sheet(title)
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.reader(handle, delimiter="\t"):
                ws.append(row)
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions
        for cell in ws[1]:
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="1F4E78")
        for column in ws.columns:
            values = [str(c.value or "") for c in column[:2000]]
            width = min(45, max(10, max(map(len, values), default=10) + 2))
            ws.column_dimensions[column[0].column_letter].width = width
    args.out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.out)
    print(f"Workbook written: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
