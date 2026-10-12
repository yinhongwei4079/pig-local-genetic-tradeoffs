#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--result-dir", type=Path, required=True)
    a = ap.parse_args()
    t = a.result_dir / "tables"
    qc = pd.read_csv(t / "ST_V22_06_input_qc.tsv", sep="\t")
    target = pd.read_csv(t / "ST_V22_02_frozen_marker_results.tsv", sep="\t")
    cond = pd.read_csv(t / "ST_V22_04_bidirectional_conditional_approx.tsv", sep="\t")
    feas = pd.read_csv(t / "ST_V22_07_analysis_feasibility.tsv", sep="\t")
    gates = []
    def gate(name, ok, detail):
        gates.append({"gate": name, "status": "PASS" if ok else "FAIL", "detail": detail})
    gate("439_unique_samples", int(qc.vcf_samples.iloc[0]) == 439 and int(qc.vcf_unique_samples.iloc[0]) == 439, int(qc.vcf_samples.iloc[0]))
    gate("88_variants_both_traits", int(qc.vcf_variants.iloc[0]) == 88 and int(qc.rib_rows.iloc[0]) == 88 and int(qc.vertebra_rows.iloc[0]) == 88, f"VCF={qc.vcf_variants.iloc[0]}")
    gate("all_allele_sets_match", int(qc.allele_set_matches.iloc[0]) == int(qc.allele_rows_total.iloc[0]) == 176, int(qc.allele_set_matches.iloc[0]))
    gate("A1_is_VCF_ALT", int(qc.A1_equals_VCF_ALT_rows.iloc[0]) == 176, int(qc.A1_equals_VCF_ALT_rows.iloc[0]))
    gate("frequency_agreement", float(qc.max_freq_abs_error.iloc[0]) < 1e-5, float(qc.max_freq_abs_error.iloc[0]))
    exact = target[target.bp == 97595573]
    gate("frozen_97595573_both_traits", len(exact) == 2 and bool((exact.p < 0.05/88).all()), len(exact))
    gate("conditional_sensitivity_both_traits", len(cond) == 2 and bool((cond.marker1_conditional_p_approx < 0.05/2).all()), len(cond))
    loco = feas[feas.analysis.str.contains("LOCO", regex=False)]
    gate("LOCO_not_misrepresented", len(loco) == 1 and loco.status.iloc[0] == "NOT_RUN_MISSING_INPUTS", loco.status.iloc[0] if len(loco) else "missing")
    for name in ["Figure_V22_1_regional_association.pdf", "Figure_V22_2_cross_trait_effects.pdf", "Figure_V22_3_frozen_marker_forest.pdf", "Figure_V22_S1_regional_LD.pdf"]:
        p = a.result_dir / "figures" / name
        gate(name, p.is_file() and p.stat().st_size > 1000, p.stat().st_size if p.exists() else 0)
    xlsx = a.result_dir / "Project1_v22_SunHao439_supplementary_tables.xlsx"
    wb = load_workbook(xlsx, read_only=True)
    gate("workbook_11_sheets", len(wb.sheetnames) == 11, len(wb.sheetnames))
    out = pd.DataFrame(gates)
    out.to_csv(a.result_dir / "qc" / "v22_final_gates.tsv", sep="\t", index=False)
    print(out.to_string(index=False))
    if (out.status != "PASS").any():
        raise SystemExit("V22 validation failed")
    print("V22_VALIDATION=PASS")


if __name__ == "__main__":
    main()

