#!/usr/bin/env python3
"""Build a naturally ordered, styled hotfix workbook from TSV deliverables."""
from __future__ import annotations
import argparse,csv,re
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font,PatternFill,Alignment,Border,Side
from openpyxl.utils import get_column_letter

def natural(p:Path):return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)",p.stem)]
def title(p:Path)->str:
    if p.stem.startswith("Table1"):return "Table1_Core_candidates"
    return p.stem[:31]
def main()->int:
    ap=argparse.ArgumentParser();ap.add_argument("--table-dir",required=True,type=Path);ap.add_argument("--out",required=True,type=Path);a=ap.parse_args()
    files=sorted(a.table_dir.glob("*.tsv"),key=lambda p:(0 if p.stem.startswith("Table1") else 1,natural(p)))
    if not files:raise RuntimeError(f"No TSV files under {a.table_dir}")
    wb=Workbook();readme=wb.active;readme.title="README"
    readme.append(["Project 1 Part 1 hotfix workbook"]);readme.append(["Scope","Five prespecified candidates; component-resolved coloc; corrected regulatory and replication summaries"])
    readme.append(["Important","QTL PP.H4 values are screening posteriors, not P values; no BH q value is computed from 1-PP.H4."])
    readme.append(["Direction","F2 direction is not interpreted unless its released effect-allele convention is explicitly verified."])
    readme.append(["Generated tables",len(files)]);readme.column_dimensions["A"].width=24;readme.column_dimensions["B"].width=105;readme["A1"].font=Font(bold=True,size=14,color="FFFFFF");readme["A1"].fill=PatternFill("solid",fgColor="1F4E78")
    thin=Side(style="thin",color="D9E2F3")
    for p in files:
        ws=wb.create_sheet(title(p));
        with p.open(encoding="utf-8",newline="") as h:
            for row in csv.reader(h,delimiter="\t"):ws.append(row)
        ws.freeze_panes="A2";ws.sheet_view.showGridLines=False
        if ws.max_row and ws.max_column:ws.auto_filter.ref=ws.dimensions
        for c in ws[1]:c.font=Font(bold=True,color="FFFFFF");c.fill=PatternFill("solid",fgColor="1F4E78");c.alignment=Alignment(wrap_text=True,vertical="center");c.border=Border(bottom=thin)
        ws.row_dimensions[1].height=30
        for j in range(1,ws.max_column+1):
            vals=[str(ws.cell(i,j).value or "") for i in range(1,min(ws.max_row,2000)+1)];ws.column_dimensions[get_column_letter(j)].width=min(45,max(10,max(map(len,vals),default=8)+2))
        for row in ws.iter_rows(min_row=2):
            for c in row:
                if isinstance(c.value,float):c.number_format="0.000E+00" if c.value and abs(c.value)<.001 else "0.0000"
    a.out.parent.mkdir(parents=True,exist_ok=True);wb.save(a.out);print(f"Hotfix workbook written: {a.out} ({len(files)} tables)");return 0
if __name__=="__main__":raise SystemExit(main())
