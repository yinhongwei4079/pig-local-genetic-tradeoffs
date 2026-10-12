#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook
def truth(x):return str(x).strip().lower() in {"true","1","t","yes"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--v11-root",required=True,type=Path);p.add_argument("--core",required=True,type=Path);a=p.parse_args();r=a.v11_root/"results";g=[]
    core=pd.read_csv(a.core,sep="\t");t=pd.read_csv(r/"tables/Table1_v11_core_evidence.tsv",sep="\t");q=pd.read_csv(r/"qtl/QTL22_mechanism_ledger.tsv",sep="\t");al=pd.read_csv(r/"component_alignment/component_alignment_summary.tsv",sep="\t");l=pd.read_csv(r/"lava/core_lava_window_sensitivity.tsv",sep="\t");la=pd.read_csv(r/"lava/core_lava_window_audit.tsv",sep="\t")
    g.append(("five_core_candidates","PASS" if len(t)==5 and set(t.locus)==set(core.locus) else "FAIL",len(t)))
    g.append(("component_alignment_five","PASS" if len(al)==5 and al.locus.nunique()==5 else "FAIL",len(al)))
    g.append(("qtl_mechanism_exactly_22","PASS" if len(q)==22 and q.mechanism_id.nunique()==22 else "FAIL",len(q)))
    g.append(("lava_15_candidate_windows","PASS" if len(l)==15 else "FAIL",len(l)))
    g.append(("lava_all_three_estimable","PASS" if len(la)==5 and la.all_three_estimated.map(truth).all() else "REVIEW",int(la.all_three_estimated.map(truth).sum())))
    g.append(("lava_direction_concordant","PASS" if len(la)==5 and la.direction_concordant.map(truth).all() else "REVIEW",int(la.direction_concordant.map(truth).sum())))
    g.append(("f2_not_fabricated","PASS" if (pd.to_numeric(t.f2_support_n,errors="coerce")==0).all() else "FAIL",int(pd.to_numeric(t.f2_support_n,errors="coerce").sum())))
    figs=list((r/"figures/main").glob("*.pdf"));g.append(("five_main_figures","PASS" if len(figs)>=5 else "FAIL",len(figs)))
    book=r/"Project1_Part1_v11_evidence.xlsx";wb=load_workbook(book,read_only=True) if book.exists() else None;g.append(("workbook_has_qtl22","PASS" if wb and any("QTL22" in x for x in wb.sheetnames) else "FAIL",0 if wb is None else len(wb.sheetnames)))
    z=pd.DataFrame(g,columns=["gate","status","detail"]);(r/"qc").mkdir(parents=True,exist_ok=True);z.to_csv(r/"qc/v11_validation.tsv",sep="\t",index=False);print(z.to_string(index=False))
    if (z.status=="FAIL").any():raise RuntimeError("v11 validation failed")
    return 0
if __name__=="__main__":raise SystemExit(main())
