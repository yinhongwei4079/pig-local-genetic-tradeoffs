#!/usr/bin/env python3
from pathlib import Path
import argparse, pandas as pd
def main():
    p=argparse.ArgumentParser(); p.add_argument("--root",type=Path,required=True); a=p.parse_args(); gates=[]
    required=["results/tables/ST_V15_01_Yorkshire_screen.tsv","results/qc/yorkshire_full_download_gate.tsv",
              "results/qc/candidate_sv_reference_match.tsv","results/tables/ST_V15_03_SV_imputation_CV.tsv"]
    for x in required: gates.append((x,"PASS" if (a.root/x).is_file() and (a.root/x).stat().st_size else "FAIL"))
    s=pd.read_csv(a.root/required[0],sep="\t"); gates.append(("four_yorkshire_testable_loci","PASS" if (s.status=="TESTED").sum()==4 else "FAIL"))
    match=pd.read_csv(a.root/required[2],sep="\t")
    matched=match.matched.astype(str).str.lower().eq("true")
    gates.append(("eight_candidate_svs_matched","PASS" if len(match)==8 and matched.all() else "FAIL"))
    cv=pd.read_csv(a.root/required[3],sep="\t")
    gates.append(("eight_candidate_svs_cv_reported","PASS" if cv[["locus","sv_id"]].drop_duplicates().shape[0]==8 and (cv.folds_total==5).all() else "FAIL"))
    out=pd.DataFrame(gates,columns=["gate","status"]); path=a.root/"results/qc/v15_validation.tsv"; out.to_csv(path,sep="\t",index=False); print(out.to_string(index=False))
    if (out.status!="PASS").any(): raise SystemExit(2)
if __name__=="__main__": main()
