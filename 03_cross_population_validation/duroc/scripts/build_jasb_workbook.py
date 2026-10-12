#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter


def add(ws, df):
    ws.append(list(df.columns))
    for row in df.itertuples(index=False, name=None): ws.append(list(row))
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="355C7D")
    ws.freeze_panes = "A2"; ws.auto_filter.ref = ws.dimensions
    for i, col in enumerate(df.columns, 1):
        width = min(45, max(11, len(str(col))+2,
                            max([len(str(x)) for x in df[col].head(300).fillna("")] + [0]) + 2))
        ws.column_dimensions[get_column_letter(i)].width = width
    for row in ws.iter_rows():
        for c in row: c.alignment = Alignment(vertical="top", wrap_text=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table-dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    td = Path(args.table_dir)
    files = sorted(td.glob("*.tsv"))
    wb = Workbook(); wb.remove(wb.active)
    for p in files:
        name = p.stem[:31]
        df = pd.read_csv(p, sep="\t")
        add(wb.create_sheet(name), df)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.out)
    print(f"JASB_WORKBOOK={args.out} sheets={len(files)}")


if __name__ == "__main__": main()

