#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def read(path): return pd.read_csv(path,sep="\t") if path.exists() and path.stat().st_size else pd.DataFrame()


def main():
    p=argparse.ArgumentParser(); p.add_argument("--root",type=Path,required=True); p.add_argument("--out",type=Path,required=True); a=p.parse_args()
    tab=a.root/"results/tables"; qc=a.root/"results/qc"; a.out.mkdir(parents=True,exist_ok=True)
    screen=read(tab/"ST_V15_01_Yorkshire_screen.tsv"); cv=read(tab/"ST_V15_03_SV_imputation_CV.tsv"); mech=read(tab/"ST_V15_04_SV_mechanism_validation.tsv")
    sheets={"V15_01_Yorkshire_screen":screen,"V15_03_SV_CV":cv,"V15_04_SV_mechanism":mech,
            "V15_QC_archive":read(qc/"yorkshire_archive_inventory.tsv"),"V15_QC_SV_match":read(qc/"candidate_sv_reference_match.tsv")}
    workbook=a.out/"Project1_v15_Yorkshire_SV_tables.xlsx"
    with pd.ExcelWriter(workbook,engine="openpyxl") as w:
        for name,x in sheets.items():
            if len(x): x.to_excel(w,sheet_name=name[:31],index=False)
    strong=int(screen.get("direction_concordant_regional_bonf",pd.Series(dtype=bool)).fillna(False).sum()) if len(screen) else 0
    tiera=int(mech.get("evidence_tier",pd.Series(dtype=str)).astype(str).str.startswith("A").sum()) if len(mech) else 0
    text=f"""# Project 1 v15 automated evidence summary\n\nYorkshire summary screening produced {strong} locus/loci with two-trait regional-Bonferroni support. Structural-variant analysis produced {tiera} Tier-A reciprocal conditional mechanism(s). These counts are descriptive pipeline outputs and must not be interpreted as proof without reviewing allele alignment, sample overlap, imputation calibration, raw-versus-INT sensitivity, and tissue relevance.\n\n## Prespecified claims\n\n- Yorkshire BF100 and LMA100 are proxies for BFT and LMD/LP, not identical phenotypes.\n- P1L0229 (FCR–RFI) is not testable in the Yorkshire resource.\n- A nearby SV is not causal unless LargeWhite cross-validation, association, reciprocal conditioning, and regulatory evidence pass.\n- Failed or low-frequency SV imputation is reported as not testable, never as negative biological evidence.\n"""
    (a.out/"Project1_v15_methods_results_guardrails.md").write_text(text,encoding="utf-8")
    print(f"V15_REPORT_COMPLETE workbook={workbook} strong={strong} tierA={tiera}")
if __name__=="__main__": main()
