#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--result-dir",type=Path,required=True);a=ap.parse_args();r=a.result_dir
    required=[r/"qc/ST_V23_01_input_audit.tsv",r/"tables/ST_V23_02_extraction_qc.tsv",r/"tables/ST_V23_03_full_eQTL_coloc.tsv",r/"tables/ST_V23_07_mechanism_ledger.tsv",r/"tables/ST_V23_08_final_gates.tsv",r/"Project1_v23_full_molqtl_tables.xlsx",r/"report/Project1_v23_methods_results.md",r/"figures/main/Figure_V23_1_full_molQTL_heatmap.pdf",r/"figures/main/Figure_V23_2_H3_H4_components.pdf"]
    missing=[str(x) for x in required if not x.is_file() or x.stat().st_size==0]
    if missing:raise RuntimeError("Missing required outputs: "+";".join(missing))
    audit=pd.read_csv(required[0],sep="\t");assert ((audit.resource.str.startswith("eQTL_"))&(audit.status=="PASS")).sum()==3
    eq=pd.read_csv(required[2],sep="\t");assert len(eq)>0 and {1e-6,1e-5,1e-4}.issubset(set(pd.to_numeric(eq.p12)))
    gates=pd.read_csv(required[4],sep="\t");bad=gates[(gates.status=="FAIL")]
    if len(bad):raise RuntimeError("Failed gates:\n"+bad.to_string(index=False))
    wb=load_workbook(required[5],read_only=True);assert len(wb.sheetnames)>=6
    print(f"V23_VALIDATION=PASS eQTL_rows={len(eq)} workbook_sheets={len(wb.sheetnames)}")


if __name__=="__main__":main()

