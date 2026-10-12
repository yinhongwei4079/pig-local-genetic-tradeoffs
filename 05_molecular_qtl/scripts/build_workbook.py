#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--result-dir",type=Path,required=True);a=ap.parse_args();tab=a.result_dir/"tables";qc=a.result_dir/"qc"
    files=sorted(list(tab.glob("ST_V23_*.tsv"))+list(qc.glob("ST_V23_*.tsv")))
    wb=Workbook();wb.remove(wb.active)
    for p in files:
        try:df=pd.read_csv(p,sep="\t")
        except pd.errors.EmptyDataError:df=pd.DataFrame({"status":["EMPTY"]})
        name=p.stem.replace("ST_V23_","")[:31];ws=wb.create_sheet(name)
        ws.append(list(df.columns))
        for row in df.itertuples(index=False,name=None):ws.append(list(row))
        for c in ws[1]:c.font=Font(bold=True,color="FFFFFF");c.fill=PatternFill("solid",fgColor="1F4E78");c.alignment=Alignment(horizontal="center")
        ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
        for i,col in enumerate(ws.columns,1):
            width=min(45,max(10,max((len(str(x.value)) if x.value is not None else 0) for x in list(col)[:500])+2));ws.column_dimensions[get_column_letter(i)].width=width
    out=a.result_dir/"Project1_v23_full_molqtl_tables.xlsx";wb.save(out);print(f"V23_WORKBOOK={out} sheets={len(wb.sheetnames)}")


if __name__=="__main__":main()

