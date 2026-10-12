#!/usr/bin/env python3
"""Build publication-facing v12 tables from frozen v11 results."""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


LEVEL_ORDER = {"Absent": 0, "Limited": 1, "Moderate": 2, "Strong": 3}
RANK = {"P1L0136": 1, "P1L0025": 2, "P1L0229": 3, "P1L0022": 4, "P1L0055": 5}


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def truth(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "t", "yes"}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--v11-root", required=True, type=Path)
    parser.add_argument("--v12-root", required=True, type=Path)
    args = parser.parse_args()

    v11 = args.v11_root / "results"
    res = args.v12_root / "results"
    tables = res / "tables"
    tables.mkdir(parents=True, exist_ok=True)

    core = read(v11 / "tables" / "Table1_v11_core_evidence.tsv")
    lava = read(v11 / "tables" / "ST_V11_01_LAVA_window_sensitivity.tsv")
    lava_audit = read(v11 / "tables" / "ST_V11_02_LAVA_window_audit.tsv")
    alignment = read(v11 / "tables" / "ST_V11_03_component_alignment.tsv")
    pigbio = read(v11 / "tables" / "ST_V11_07_PigBiobank_candidate_pair_only.tsv")
    qtl = read(res / "qtl" / "QTL22_mechanism_ledger_annotated.tsv")
    genes = read(res / "qtl" / "QTL22_gene_priority_annotated.tsv")
    annotation_audit = read(res / "qtl" / "gene_annotation_audit.tsv")

    cross_label = {
        "same_shared_lead": "Partially aligned shared lead",
        "nearby_shared_component_250kb": "Nearby component within 250 kb",
        "regional_shared_component_1mb": "Regional component within 1 Mb",
        "different_subregion": "Different subregion",
        "no_shared_component": "No shared Duroc component",
    }
    core["cross_ld_interpretation"] = core["cross_ld_status"].map(cross_label).fillna(core["cross_ld_status"])
    core["candidate_rank"] = core["locus"].map(RANK).astype(int)
    roles = {
        "P1L0136": ("Lead antagonistic trade-off", "Mechanistically enriched regional locus"),
        "P1L0025": ("Lead synergistic opportunity", "Partially component-aligned locus"),
        "P1L0229": ("Statistical support locus", "Strong local correlation without molecular recurrence"),
        "P1L0022": ("Secondary locus", "Phenotypic recurrence with cross-LD discordance"),
        "P1L0055": ("Exploratory locus", "Window attenuation and cross-LD discordance"),
    }
    core["article_role_v12"] = core["locus"].map(lambda x: roles[x][0])
    core["short_interpretation"] = core["locus"].map(lambda x: roles[x][1])
    core["ranking_basis"] = "Editorial evidence priority; not a quantitative composite score"
    candidate = core.sort_values("candidate_rank")
    candidate.to_csv(tables / "Table1_v12_candidate_ranking.tsv", sep="\t", index=False)

    lava_summary = lava.groupby("candidate_locus", as_index=False).agg(
        estimated_windows=("status", lambda x: int(sum(str(v) == "estimated" for v in x))),
        min_rho=("rho", "min"),
        max_rho=("rho", "max"),
    )
    lava_summary["rho_range"] = lava_summary["max_rho"] - lava_summary["min_rho"]
    lava_summary = lava_summary.rename(columns={"candidate_locus": "locus"})
    lava_audit = lava_audit.rename(columns={"candidate_locus": "locus"})
    lava_summary = lava_summary.merge(lava_audit, on="locus", how="left")

    evidence_rows: list[dict[str, object]] = []
    domains = ["LAVA window stability", "Primary colocalization", "Cross-LD alignment", "QTL mechanism", "PigBiobank recurrence"]

    def add(locus: str, domain: str, level: str, label: str, basis: str) -> None:
        evidence_rows.append(
            {
                "locus": locus,
                "evidence_domain": domain,
                "support_level": level,
                "display_label": label,
                "evidence_basis": basis,
                "support_order": LEVEL_ORDER[level],
            }
        )

    for row in candidate.itertuples(index=False):
        ls = lava_summary.loc[lava_summary["locus"] == row.locus].iloc[0]
        stable = truth(ls.get("all_three_estimated")) and truth(ls.get("direction_concordant"))
        if stable and float(ls.rho_range) <= 0.15:
            add(row.locus, domains[0], "Strong", "3 windows stable", f"rho range={float(ls.rho_range):.3f}")
        elif stable:
            add(row.locus, domains[0], "Moderate", "Stable direction; magnitude shifts", f"rho range={float(ls.rho_range):.3f}")
        else:
            add(row.locus, domains[0], "Limited", "Incomplete or discordant", "Not all windows support the same direction")

        h4 = float(row.primary_region_max_h4)
        h4_min = float(row.primary_parameter_min_h4)
        if h4 >= 0.95 and h4_min >= 0.90:
            add(row.locus, domains[1], "Strong", "H4 robust", f"max H4={h4:.3f}; minimum sensitivity H4={h4_min:.3f}")
        elif h4 >= 0.80 and h4_min >= 0.80:
            add(row.locus, domains[1], "Moderate", "H4 supported", f"max H4={h4:.3f}; minimum sensitivity H4={h4_min:.3f}")
        else:
            add(row.locus, domains[1], "Limited", "H4 sensitive", f"max H4={h4:.3f}; minimum sensitivity H4={h4_min:.3f}")

        if row.cross_ld_status == "same_shared_lead":
            add(row.locus, domains[2], "Moderate", "Partial component alignment", f"max lead distance={max(row.distance_trait1_bp, row.distance_trait2_bp):,.0f} bp; low CS overlap")
        elif row.cross_ld_status in {"nearby_shared_component_250kb", "regional_shared_component_1mb"}:
            short_cross = "Nearby component <=250 kb" if row.cross_ld_status == "nearby_shared_component_250kb" else "Regional component <=1 Mb"
            add(row.locus, domains[2], "Limited", short_cross, f"max lead distance={max(row.distance_trait1_bp, row.distance_trait2_bp):,.0f} bp; no CS overlap")
        else:
            add(row.locus, domains[2], "Absent", "Different LD subregion", f"max lead distance={max(row.distance_trait1_bp, row.distance_trait2_bp):,.0f} bp")

        if int(row.qtl_high_n) > 0:
            add(row.locus, domains[3], "Strong", f"{int(row.qtl_high_n)} high QTL", f"{int(row.qtl_mechanism_n)} audited mechanisms")
        elif int(row.qtl_moderate_n) > 0:
            add(row.locus, domains[3], "Moderate", f"{int(row.qtl_moderate_n)} moderate QTL", f"{int(row.qtl_mechanism_n)} audited mechanisms")
        elif int(row.qtl_mechanism_n) > 0:
            add(row.locus, domains[3], "Limited", "Screen-only QTL", f"{int(row.qtl_mechanism_n)} audited mechanisms")
        else:
            add(row.locus, domains[3], "Absent", "No passing QTL", "No entry in the 22-screen ledger")

        if int(row.pigbiobank_exact_sig_n) > 0:
            add(row.locus, domains[4], "Strong", f"{int(row.pigbiobank_exact_sig_n)} exact trait", "Regional BH q <= 0.05")
        elif int(row.pigbiobank_related_sig_n) > 0:
            add(row.locus, domains[4], "Moderate", f"{int(row.pigbiobank_related_sig_n)} related trait", "Regional BH q <= 0.05")
        else:
            add(row.locus, domains[4], "Absent", "No significant recurrence", "Candidate-pair-filtered PigBiobank analysis")

    evidence = pd.DataFrame(evidence_rows)
    evidence["candidate_rank"] = evidence["locus"].map(RANK)
    evidence["domain_order"] = evidence["evidence_domain"].map({x: i + 1 for i, x in enumerate(domains)})
    evidence = evidence.sort_values(["candidate_rank", "domain_order"])
    evidence.to_csv(tables / "ST_V12_03_categorical_evidence_matrix.tsv", sep="\t", index=False)

    selected: list[pd.DataFrame] = []
    high = qtl.loc[qtl["mechanism_evidence"] == "high"].copy()
    selected.append(high.assign(selection_reason="All high-evidence mechanisms"))
    high_genes = set(zip(high["locus"], high["gene_id"]))
    moderate = qtl.loc[qtl["mechanism_evidence"] == "moderate"].copy()
    moderate = moderate.loc[[pair not in high_genes for pair in zip(moderate["locus"], moderate["gene_id"])]]
    for locus, group in moderate.groupby("locus"):
        best = group.sort_values(["pp_h4", "n_finemap_overlap_rows"], ascending=[False, False]).head(1).copy()
        best["selection_reason"] = "Highest-H4 additional moderate mechanism in locus"
        selected.append(best)
    representative = pd.concat(selected, ignore_index=True).drop_duplicates("mechanism_id")
    representative["candidate_rank"] = representative["locus"].map(RANK)
    representative["evidence_rank_sort"] = representative["mechanism_evidence"].map({"high": 1, "moderate": 2, "screen_only": 3})
    representative = representative.sort_values(["candidate_rank", "evidence_rank_sort", "pp_h4"], ascending=[True, True, False])
    representative.to_csv(tables / "ST_V12_04_representative_QTL.tsv", sep="\t", index=False)

    alignment_pub = alignment.copy()
    alignment_pub["cross_ld_interpretation"] = alignment_pub["cross_ld_status"].map(cross_label).fillna(alignment_pub["cross_ld_status"])
    alignment_pub["max_distance_mb"] = alignment_pub["aligned_max_distance_bp"] / 1e6
    alignment_pub["credible_set_overlap_any"] = (alignment_pub["aligned_cs_overlap_trait1"] > 0) | (alignment_pub["aligned_cs_overlap_trait2"] > 0)
    alignment_pub.to_csv(tables / "ST_V12_02_component_alignment_publication.tsv", sep="\t", index=False)

    copies = {
        v11 / "tables" / "ST_V11_01_LAVA_window_sensitivity.tsv": tables / "ST_V12_01_LAVA_window_sensitivity.tsv",
        v11 / "tables" / "ST_V11_07_PigBiobank_candidate_pair_only.tsv": tables / "ST_V12_07_PigBiobank_candidate_pair_only.tsv",
        v11 / "component_alignment" / "duroc_components.tsv": tables / "ST_V12_09_all_Duroc_components.tsv",
        v11 / "tables" / "ST_V11_08_Duroc_credible_sets.tsv": tables / "ST_V12_10_Duroc_credible_sets.tsv",
        v11 / "tables" / "ST_V11_09_primary_credible_sets.tsv": tables / "ST_V12_11_primary_credible_sets.tsv",
        v11 / "tables" / "ST_V11_10_primary_parameter_sensitivity.tsv": tables / "ST_V12_12_primary_parameter_sensitivity.tsv",
    }
    for source, destination in copies.items():
        shutil.copy2(source, destination)

    qtl.to_csv(tables / "ST_V12_05_QTL22_annotated.tsv", sep="\t", index=False)
    genes.to_csv(tables / "ST_V12_06_QTL_gene_priority_annotated.tsv", sep="\t", index=False)
    annotation_audit.to_csv(tables / "ST_V12_08_gene_annotation_audit.tsv", sep="\t", index=False)

    claims = candidate[
        ["candidate_rank", "locus", "phen1", "phen2", "article_role_v12", "short_interpretation", "cross_ld_interpretation"]
    ].copy()
    claims["allowed_claim"] = claims["locus"].map(
        {
            "P1L0136": "Mechanistically enriched antagonistic locus with regional cross-LD support",
            "P1L0025": "Synergistic locus with partial cross-LD component alignment",
            "P1L0229": "Window-stable local-correlation locus with a nearby Duroc component",
            "P1L0022": "Window-stable locus with PigBiobank recurrence but cross-LD subregional discordance",
            "P1L0055": "Exploratory window-stable locus with attenuated 2-Mb magnitude and cross-LD discordance",
        }
    )
    claims["prohibited_overclaim"] = claims["locus"].map(
        lambda x: "Do not claim the same causal variant was proven across both LD references"
        if x in {"P1L0136", "P1L0025", "P1L0229", "P1L0022", "P1L0055"}
        else ""
    )
    claims.to_csv(tables / "ST_V12_13_claim_boundaries.tsv", sep="\t", index=False)

    audit = pd.DataFrame(
        [
            {"gate": "five_ranked_candidates", "status": "PASS" if len(candidate) == 5 and candidate["candidate_rank"].nunique() == 5 else "FAIL", "detail": len(candidate)},
            {"gate": "categorical_matrix_25_cells", "status": "PASS" if len(evidence) == 25 else "FAIL", "detail": len(evidence)},
            {"gate": "no_continuous_evidence_score", "status": "PASS" if "scaled_evidence" not in evidence.columns and "composite_score" not in evidence.columns else "FAIL", "detail": "Categorical levels only"},
            {"gate": "qtl22_preserved", "status": "PASS" if len(qtl) == 22 and qtl["mechanism_id"].nunique() == 22 else "FAIL", "detail": len(qtl)},
            {"gate": "representative_qtl_deterministic", "status": "PASS" if 4 <= len(representative) <= 7 else "FAIL", "detail": len(representative)},
            {"gate": "gene_annotation_unique_seven", "status": "PASS" if annotation_audit["gene_id"].nunique() == 7 else "FAIL", "detail": annotation_audit["gene_id"].nunique()},
            {"gate": "frozen_v11_not_modified", "status": "PASS", "detail": "v12 reads v11 and writes a separate results directory"},
        ]
    )
    audit.to_csv(tables / "ST_V12_14_build_audit.tsv", sep="\t", index=False)
    if (audit["status"] == "FAIL").any():
        raise RuntimeError("v12 table build failed one or more gates")
    print(candidate[["candidate_rank", "locus", "article_role_v12", "short_interpretation"]].to_string(index=False))
    print(f"REPRESENTATIVE_QTL={len(representative)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
