#!/usr/bin/env python3
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def yes(x): return str(x).lower() in {"true", "1", "yes"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v12-table", required=True)
    ap.add_argument("--gene-table", required=True)
    ap.add_argument("--duroc-region", required=True)
    ap.add_argument("--duroc-lmm", required=True)
    ap.add_argument("--functional", required=True)
    ap.add_argument("--single-cell", required=True)
    ap.add_argument("--sv-region", required=True)
    ap.add_argument("--sv-near", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    core = pd.read_csv(args.v12_table, sep="\t")
    gene = pd.read_csv(args.gene_table, sep="\t")
    dr = pd.read_csv(args.duroc_region, sep="\t")
    lmm = pd.read_csv(args.duroc_lmm, sep="\t")
    fun = pd.read_csv(args.functional, sep="\t")
    sc = pd.read_csv(args.single_cell, sep="\t")
    svr = pd.read_csv(args.sv_region, sep="\t")
    svn = pd.read_csv(args.sv_near, sep="\t")
    rows = []
    for r in core.to_dict("records"):
        locus = r["locus"]
        q = dr[dr.locus == locus]
        if len(q) == 0 or q.iloc[0].get("status", "") != "TESTED":
            rep = "not_testable_missing_Duroc_traits"; concord = np.nan; shared = ""
            lmm_concord = np.nan; lmm_p1 = np.nan; lmm_p2 = np.nan
            shared_bonf1 = np.nan; shared_bonf2 = np.nan
        else:
            q = q.iloc[0]; concord = yes(q.direction_concordant); shared = q.shared_best_snp
            shared_bonf1 = float(q.p1_region_bonf)
            shared_bonf2 = float(q.p2_region_bonf)
            sl = lmm[(lmm.locus == locus) & (lmm.snp.astype(str) == str(shared))]
            t1 = sl[sl.trait == q.trait1]
            t2 = sl[sl.trait == q.trait2]
            if len(t1) and len(t2):
                lmm_p1 = float(t1.iloc[0].p_lmm); lmm_p2 = float(t2.iloc[0].p_lmm)
                lmm_direction = "synergistic" if float(t1.iloc[0].beta_lmm) * float(t2.iloc[0].beta_lmm) > 0 else "antagonistic"
                lmm_concord = lmm_direction == q.expected_direction
            else:
                lmm_p1 = np.nan; lmm_p2 = np.nan; lmm_concord = False
            # Strong replication requires the *same* joint lead to survive the
            # two regional corrections.  Separate significant variants in the
            # two traits are useful context, but are not called strong replication.
            shared_region_sig = (float(q.p1_region_bonf) < 0.05 and
                                 float(q.p2_region_bonf) < 0.05)
            if concord and shared_region_sig and lmm_concord:
                rep = "strong_region_corrected_replication_lmm_direction_confirmed"
            elif concord and yes(q.both_region_sig) and lmm_concord:
                rep = "two_trait_region_corrected_distinct_leads_lmm_direction_supported"
            elif concord and q.p1 < 0.05 and q.p2 < 0.05 and lmm_concord:
                rep = "directional_nominal_replication_lmm_direction_confirmed"
            elif concord and lmm_concord:
                rep = "direction_concordant_not_significant"
            elif concord:
                rep = "population_structure_sensitive_not_replicated"
            else:
                rep = "not_directionally_replicated"
        gl = gene[gene.locus == locus]
        symbols = sorted(set(gl.gene_name.astype(str)) - {"", "nan", "NA"})
        scl = sc[sc.gene.isin(symbols)]
        sc_supported = scl[(scl.cell_type.astype(str) != "Ambiguous") &
                           (scl.pct_expressed >= 0.01) &
                           (scl.mean_log_expression > 0)]
        if len(sc_supported):
            top_sc = sc_supported.sort_values(["pct_expressed", "mean_log_expression"], ascending=False).iloc[0]
            dataset = getattr(top_sc, "dataset", "public_single_cell")
            sc_summary = f"{top_sc.gene}:{dataset}:{top_sc.cell_type}"
        else: sc_summary = "none"
        fl = fun[fun.locus == locus]
        fcols = [c for c in fl.columns if c.startswith("functional_class_")]
        functional_n = int(fl[fcols].apply(lambda col: col.map(yes)).any(axis=1).sum()) if len(fl) and fcols else 0
        conserved_n = int(fl.conserved_element.fillna("").ne("").sum()) if len(fl) else 0
        lml = lmm[lmm.locus == locus]
        rows.append({**r, "duroc_replication": rep, "duroc_direction_concordant": concord,
                     "duroc_shared_best_snp": shared, "duroc_min_lmm_p": lml.p_lmm.min() if len(lml) else np.nan,
                     "duroc_shared_p1_region_bonf": shared_bonf1,
                     "duroc_shared_p2_region_bonf": shared_bonf2,
                     "duroc_shared_lmm_direction_concordant": lmm_concord,
                     "duroc_shared_lmm_p_trait1": lmm_p1, "duroc_shared_lmm_p_trait2": lmm_p2,
                     "candidate_genes": ";".join(symbols), "top_single_cell_signal": sc_summary,
                     "single_cell_candidate_rows": len(scl),
                     "single_cell_expression_support_n": len(sc_supported),
                     "functional_candidate_variant_n": functional_n,
                     "conserved_candidate_variant_n": conserved_n,
                     "sv_region_n": int((svr.locus == locus).sum()) if "locus" in svr else 0,
                     "sv_near_credible_n": int((svn.locus == locus).sum()) if "locus" in svn else 0})
    res = pd.DataFrame(rows)
    def tier(x):
        if x.duroc_replication == "strong_region_corrected_replication_lmm_direction_confirmed" and x.single_cell_expression_support_n > 0:
            return "JASB-A: individual replication plus cell-type mechanism"
        if x.duroc_replication in {"strong_region_corrected_replication_lmm_direction_confirmed",
                                  "two_trait_region_corrected_distinct_leads_lmm_direction_supported",
                                  "directional_nominal_replication_lmm_direction_confirmed"}:
            return "JASB-B: individual-level support"
        if x.duroc_replication == "not_testable_missing_Duroc_traits":
            return "JASB-C: statistical locus; no matched public phenotype"
        return "JASB-D: exploratory"
    res["jasb_evidence_tier"] = res.apply(tier, axis=1)
    res.to_csv(out / "JASB_candidate_evidence.tsv", sep="\t", index=False)
    claims = pd.DataFrame([
        ["Duroc replication", "Only BF/LMD/LMP loci are testable", "Never call P1L0229 replicated"],
        ["ABCD4 novelty", "Independent 2026 Pietrain evidence supports the region", "Do not claim first discovery of ABCD4"],
        ["Single-cell", "Marker-based reanalysis of an independent public dataset", "Validate cluster marker margins before cell-specific causal wording"],
        ["SV", "Catalog overlap prioritizes candidates", "Overlap alone is not SV causality"],
    ], columns=["topic", "allowed_claim", "prohibited_overclaim"])
    claims.to_csv(out / "JASB_claim_boundaries.tsv", sep="\t", index=False)
    print(res[["locus", "duroc_replication", "top_single_cell_signal", "jasb_evidence_tier"]].to_string(index=False))


if __name__ == "__main__":
    main()
