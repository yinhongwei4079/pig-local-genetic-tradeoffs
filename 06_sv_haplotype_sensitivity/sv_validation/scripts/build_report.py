#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--v15", type=Path, required=True)
    a = p.parse_args()
    t = a.root / "results/tables"; q = a.root / "results/qc"; f = a.root / "results/figures"
    ld = pd.read_csv(t / "ST_V16_01_APBB3_SV_regional_LD.tsv", sep="\t")
    lds = pd.read_csv(t / "ST_V16_03_APBB3_SV_LD_summary.tsv", sep="\t")
    assoc = pd.read_csv(t / "ST_V16_04_Duroc_APBB3_SV_association.tsv", sep="\t")
    conditional = pd.read_csv(t / "ST_V16_05_Duroc_APBB3_SV_conditional.tsv", sep="\t")
    summary = pd.read_csv(t / "ST_V16_06_Duroc_APBB3_SV_summary.tsv", sep="\t")
    cv = pd.read_csv(a.v15 / "results/tables/ST_V15_03_SV_imputation_CV.tsv", sep="\t")
    eq = pd.read_csv(a.v15 / "results/tables/ST_V15_02_SV_eQTL_all_locus_hits.tsv", sep="\t")
    cv["sv_key"] = cv.sv_id.astype(str).str.replace(r"^pp_", "", regex=True)
    eq["sv_key"] = eq.sv_id.astype(str).str.replace(r"^pp_", "", regex=True)
    high = eq.loc[eq.high_confidence.astype(str).str.lower().isin(["true", "1", "yes"])].copy()
    evidence = high.merge(cv, on=["locus", "sv_key"], suffixes=("_eqtl", "_cv"), how="left")
    evidence.to_csv(t / "ST_V16_00_high_confidence_SV_eQTL_CV.tsv", sep="\t", index=False)

    with pd.ExcelWriter(a.root / "results/Project1_v16_JASB_mechanism_tables.xlsx", engine="openpyxl") as w:
        evidence.to_excel(w, sheet_name="SV_eQTL_CV", index=False)
        ld.to_excel(w, sheet_name="Regional_LD", index=False)
        lds.to_excel(w, sheet_name="LD_summary", index=False)
        assoc.to_excel(w, sheet_name="Duroc_association", index=False)
        conditional.to_excel(w, sheet_name="Conditional", index=False)
        summary.to_excel(w, sheet_name="Mechanism_summary", index=False)

    tested = len(summary) and summary.status.iloc[0] == "TESTED"
    direct = tested and bool(summary.both_trait_bonferroni_0_025.iloc[0])
    direction = tested and bool(summary.direction_concordant.iloc[0])
    retained = tested and bool(summary.sv_retained_after_both_leads_all_traits.iloc[0])
    max_primary = lds.max_primary_cs_r2.max()
    level = "functional candidate"
    if tested and direction: level = "functional candidate with directionally concordant individual-level support"
    if direct and retained and max_primary >= .8: level = "strong integrated mechanism candidate"
    report = f"""# Project 1 v16 JASB mechanism decision report

## Identity and technical validation

The liver APBB3 SV-eQTL and the cross-validated candidate are the same event after removing the technical `pp_` prefix: chr2:141,940,037 DEL. Public SV-eQTL P={evidence.p.iloc[0]:.4g}, PP.H4={evidence.pph4.iloc[0]:.4g}; Large White five-fold minimum imputation R2={evidence.imputation_r2_min.iloc[0]:.4f}, median R2={evidence.imputation_r2_median.iloc[0]:.4f}.

## LD and direct-trait decision

Maximum LD with the primary credible set across evaluated panels: {max_primary:.4f}.
Duroc direct association status: {summary.status.iloc[0]}.
Current evidence label: **{level}**.

## Claim boundary

The SV may be described as a highly imputable regulatory candidate associated with hepatic APBB3 expression. It should be called a trait-mechanism candidate only if direct association, direction, LD and conditional analyses support that claim. Lack of association or low LD must be reported and is not to be hidden.
"""
    (a.root / "results/V16_JASB_mechanism_decision.md").write_text(report, encoding="utf-8")
    gates = pd.DataFrame([
        {"gate": "exact_SV_identity", "status": "PASS" if len(evidence)==1 else "FAIL", "detail": len(evidence)},
        {"gate": "five_fold_CV", "status": "PASS" if len(evidence)==1 and bool(evidence.imputation_pass.iloc[0]) else "FAIL", "detail": "APBB3 SV"},
        {"gate": "LD_two_panels", "status": "PASS" if set(lds.panel)=={"GVM_all_pigs","GVM_LargeWhite"} else "FAIL", "detail": len(lds)},
        {"gate": "Duroc_imputation_and_LMM", "status": "PASS" if tested else "NOT_TESTABLE", "detail": summary.status.iloc[0]},
    ])
    gates.to_csv(q / "v16_final_gates.tsv", sep="\t", index=False)
    print(gates.to_string(index=False))
    print(f"V16_REPORT_COMPLETE={a.root / 'results'}")


if __name__ == "__main__":
    main()
