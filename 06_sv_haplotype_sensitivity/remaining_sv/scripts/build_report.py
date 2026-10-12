#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


BONF = 0.05 / 8


def bh_planned_family(p, planned_m=8):
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    finite = np.isfinite(p)
    values = p[finite]
    if not len(values):
        return out
    order = np.argsort(values)
    ranked = values[order]
    q = ranked * planned_m / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    restored = np.empty_like(q)
    restored[order] = np.minimum(q, 1)
    out[np.where(finite)[0]] = restored
    return out


def truthy(x):
    return str(x).strip().lower() in {"true", "1", "yes", "pass"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--candidates", type=Path, required=True)
    a = p.parse_args()
    t = a.root / "results/tables"
    q = a.root / "results/qc"
    candidates = pd.read_csv(a.candidates, sep="\t")
    candidates.to_csv(t / "ST_V17_01_candidate_registry.tsv", sep="\t", index=False)
    lds = pd.read_csv(t / "ST_V17_02b_LD_summary.tsv", sep="\t")
    selected = pd.read_csv(t / "ST_V17_03_credible_set_LD.tsv", sep="\t")
    imp = pd.read_csv(t / "ST_V17_04_Duroc_SV_imputation_QC.tsv", sep="\t")
    assoc = pd.read_csv(t / "ST_V17_05_Duroc_SV_association.tsv", sep="\t")
    conditional = pd.read_csv(t / "ST_V17_06_Duroc_SV_conditional.tsv", sep="\t")
    summary = pd.read_csv(t / "ST_V17_07_Duroc_SV_summary.tsv", sep="\t")

    observed_primary = assoc.loc[(assoc.scale == "raw") & (assoc.model == "SV_marginal") & (assoc.term == assoc.candidate_sv)].copy()
    observed_primary = observed_primary[["locus", "candidate_sv", "trait", "beta", "se", "p", "n", "term_maf"]]
    planned = candidates[["locus", "sv_id"]].rename(columns={"sv_id": "candidate_sv"}).merge(
        pd.DataFrame({"trait": ["BF", "LMP"]}), how="cross"
    )
    primary = planned.merge(observed_primary, on=["locus", "candidate_sv", "trait"], how="left", validate="one_to_one")
    primary["test_status"] = np.where(primary.p.notna(), "TESTED", "NOT_TESTABLE")
    primary["global_bonf_threshold"] = BONF
    primary["p_bonf_8"] = np.minimum(primary.p * 8, 1)
    primary["q_BH_8"] = bh_planned_family(primary.p, planned_m=8)
    primary["global_bonf_significant"] = primary.p < BONF
    primary["BH_FDR_0_05"] = primary.q_BH_8 < .05
    primary.to_csv(t / "ST_V17_08_multiple_testing.tsv", sep="\t", index=False)

    ldmax = lds.groupby(["locus", "sv_id"], as_index=False).agg(
        max_primary_cs_r2=("max_primary_cs_r2", "max"),
        max_duroc_cs_r2=("max_duroc_cs_r2", "max"),
    )
    decision = summary.merge(ldmax, on=["locus", "sv_id"], how="left")
    decision = decision.merge(
        primary.groupby(["locus", "candidate_sv"], as_index=False).agg(
            min_primary_p=("p", "min"), max_primary_p=("p", "max"),
            significant_traits=("global_bonf_significant", "sum")
        ), left_on=["locus", "sv_id"], right_on=["locus", "candidate_sv"], how="left"
    ).drop(columns="candidate_sv")

    def label(r):
        if r.status != "TESTED":
            return "Not testable"
        direction = truthy(r.direction_concordant)
        both = truthy(r.both_trait_global_bonf_0_00625)
        retained = truthy(r.retained_after_trait_specific_primary_both_p_lt_0_05)
        ld_values = np.asarray([
            pd.to_numeric(r.max_primary_cs_r2, errors="coerce"),
            pd.to_numeric(r.max_duroc_cs_r2, errors="coerce")
        ], float)
        linked = bool(np.isfinite(ld_values).any() and np.nanmax(ld_values) >= .8)
        if direction and both and retained and linked:
            return "Strong integrated SV mechanism candidate"
        if direction and both:
            return "Two-trait individual-level support; mechanism unresolved"
        if direction and int(r.significant_traits) >= 1:
            return "Single-trait support only"
        if direction and truthy(r.both_trait_nominal_0_05):
            return "Nominal directionally concordant signal"
        return "No direct two-trait support"

    decision["evidence_decision"] = decision.apply(label, axis=1)
    decision["claim_allowed"] = decision.evidence_decision.eq("Strong integrated SV mechanism candidate")
    decision.to_csv(t / "ST_V17_09_integrated_decision.tsv", sep="\t", index=False)

    workbook = a.root / "results/Project1_v17_remaining4_SV_tables.xlsx"
    sheets = [
        ("Candidate_registry", candidates), ("LD_summary", lds),
        ("Credible_set_LD", selected), ("Imputation_QC", imp),
        ("Duroc_association", assoc), ("Conditional", conditional),
        ("SV_summary", summary), ("Multiple_testing", primary),
        ("Integrated_decision", decision),
    ]
    with pd.ExcelWriter(workbook, engine="openpyxl") as w:
        for name, frame in sheets:
            frame.to_excel(w, sheet_name=name, index=False)

    strong = int(decision.claim_allowed.sum())
    report = f"""# Project 1 v17 — remaining four cross-validated SVs

## Prespecified analysis

Four SVs that passed the existing five-fold imputation gate were evaluated once in the independent Duroc cohort. APBB3 chr2:141,940,037 DEL was excluded because it was already evaluated in v16. The primary family contains eight raw-scale marginal tests (four SVs × BF and LMP); the family-wise Bonferroni threshold is {BONF:.5g}. INT models, individual-lead conditioning and all-lead conditioning are sensitivity analyses.

## Automatic decision

- Testable SVs: {(summary.status == 'TESTED').sum()}/4
- Globally corrected primary trait associations: {int(primary.global_bonf_significant.sum())}/8
- SVs significant for both traits: {int(summary.both_trait_global_bonf_0_00625.map(truthy).sum())}/4
- Strong integrated mechanism candidates: {strong}/4

Only rows labelled `Strong integrated SV mechanism candidate` in ST_V17_09 may be described as an integrated two-trait SV mechanism. Nominal, single-trait, wrong-direction, low-LD or non-retained results must remain secondary/negative evidence.
"""
    (a.root / "results/V17_DECISION_REPORT.md").write_text(report, encoding="utf-8")

    gates = pd.DataFrame([
        {"gate": "exact_four_remaining_SVs", "status": "PASS" if len(summary) == 4 else "FAIL", "detail": len(summary)},
        {"gate": "testable_SVs", "status": "RESULT", "detail": f"{int((summary.status == 'TESTED').sum())}/4"},
        {"gate": "eight_prespecified_primary_tests", "status": "PASS" if len(primary) == 8 else "FAIL", "detail": len(primary)},
        {"gate": "two_LD_panels_per_SV", "status": "PASS" if len(lds) == 8 else "FAIL", "detail": len(lds)},
        {"gate": "no_APBB3_retest", "status": "PASS" if not summary.sv_id.astype(str).str.contains("141940037").any() else "FAIL", "detail": "excluded"},
        {"gate": "strong_biological_candidates", "status": "RESULT", "detail": strong},
    ])
    gates.to_csv(q / "v17_final_gates.tsv", sep="\t", index=False)
    hard = gates.loc[gates.status.isin(["PASS", "FAIL"])]
    if (hard.status == "FAIL").any():
        raise RuntimeError("One or more v17 technical gates failed")
    print(gates.to_string(index=False))
    print(f"V17_REPORT_COMPLETE={a.root / 'results'}")
    print(f"V17_WORKBOOK={workbook}")


if __name__ == "__main__":
    main()
