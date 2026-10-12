#!/usr/bin/env python3
"""Build a typed, styled and ordered v11 review workbook from TSV outputs."""
from __future__ import annotations
import argparse,re
from pathlib import Path
import numpy as np,pandas as pd
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill,Alignment,Border,Side
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.worksheet.table import Table,TableStyleInfo

def natural(s):return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)",s)]
def clean(v):
    if pd.isna(v):return None
    if isinstance(v,np.generic):return v.item()
    return v
def main():
    p=argparse.ArgumentParser();p.add_argument("--table-dir",required=True,type=Path);p.add_argument("--out",required=True,type=Path);a=p.parse_args()
    files=sorted(a.table_dir.glob("*.tsv"),key=lambda x:natural(x.name));mainf=a.table_dir/"Table1_v11_core_evidence.tsv"
    files=[mainf]+[x for x in files if x!=mainf]
    wb=Workbook();wb.remove(wb.active)
    readme=wb.create_sheet("README")
    readme.append(["Project 1 Part 1 — v11 evidence workbook"]);readme.append(["Purpose","Component-aligned cross-LD analysis, three-window LAVA sensitivity, and the audited 22-screen QTL mechanism ledger."])
    readme.append(["Interpretation rule","Region-max H4 and component-aligned H4 are separate quantities. Only component-aligned evidence supports cross-reference replication."])
    readme.append(["Missing data","Blank cells mean not estimable/not available; they are not zero. F2 support remains zero because no valid support was observed."])
    readme.append(["Generated from",str(a.table_dir)]);readme.column_dimensions["A"].width=24;readme.column_dimensions["B"].width=115
    readme["A1"].font=Font(bold=True,size=16,color="FFFFFF");readme["A1"].fill=PatternFill("solid",fgColor="17365D");readme.merge_cells("A1:B1");readme.freeze_panes="A2"
    used={"README"};blue="17365D";light="D9EAF7";thin=Side(style="thin",color="D9E1F2")
    for n,path in enumerate(files,1):
        raw="Table1_Core" if path==mainf else path.stem.replace("ST_V11_", "S")
        name=re.sub(r"[\\/*?:\[\]]","_",raw)[:31];base=name;i=1
        while name in used:i+=1;name=(base[:27]+f"_{i}")[:31]
        used.add(name);df=pd.read_csv(path,sep="\t")
        ws=wb.create_sheet(name);ws.append(list(df.columns))
        for row in df.itertuples(index=False,name=None):ws.append([clean(v) for v in row])
        for c in ws[1]:c.font=Font(bold=True,color="FFFFFF");c.fill=PatternFill("solid",fgColor=blue);c.alignment=Alignment(wrap_text=True,vertical="center")
        ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions;ws.sheet_view.showGridLines=False
        for col in ws.columns:
            letter=col[0].column_letter;vals=[str(x.value) if x.value is not None else "" for x in col[:300]];ws.column_dimensions[letter].width=min(max(10,max(map(len,vals),default=8)+2),42)
            for cell in col[1:]:cell.border=Border(bottom=thin);cell.alignment=Alignment(vertical="top",wrap_text=False)
        if ws.max_row>1 and ws.max_column>0:
            tab=Table(displayName=f"V11Table{n}",ref=ws.dimensions);tab.tableStyleInfo=TableStyleInfo(name="TableStyleMedium2",showRowStripes=True,showFirstColumn=False,showLastColumn=False);ws.add_table(tab)
            for idx,h in enumerate(df.columns,1):
                if any(k in h.lower() for k in ["h4","rho","jaccard","_q","_p"]):ws.conditional_formatting.add(f"{ws.cell(2,idx).coordinate}:{ws.cell(ws.max_row,idx).coordinate}",ColorScaleRule(start_type="min",start_color="F8696B",mid_type="percentile",mid_value=50,mid_color="FFEB84",end_type="max",end_color="63BE7B"))
        ws["A1"].fill=PatternFill("solid",fgColor=blue)
    a.out.parent.mkdir(parents=True,exist_ok=True);wb.save(a.out)
    test=load_workbook(a.out,read_only=True,data_only=False);assert "README" in test.sheetnames and "Table1_Core" in test.sheetnames
    print(f"V11 workbook written: {a.out} ({len(test.sheetnames)} sheets)");return 0
if __name__=="__main__":raise SystemExit(main())
