#!/usr/bin/env python3
"""Integrate PIGSVOME SV-GWAS, fine-mapping and significant cis-eQTL evidence."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


GWAS_FILES = [
    ("Duroc", "BF", "DRC/BF_GWAS_All_SV.txt.txt"),
    ("Landrace", "BackFat", "LDR/BackFat_GWAS_All_SV_LR.txt.txt"),
    ("Landrace", "LoinArea", "LDR/LoinArea_GWAS_All_SV.txt.txt"),
    ("LargeWhite", "BackFat", "LW/BackFat_GWAS_All_SV_LW.txt.txt"),
    ("LargeWhite", "LoinArea", "LW/LoinArea_GWAS_All_SV.txt.txt"),
]

FINEMAP_FILES = [
    ("Duroc", "Bfmap_results_Duroc.csv"),
    ("Landrace", "Bfmap_results_LR.csv"),
    ("LargeWhite", "Bfmap_results_LW.csv"),
]


def gwas_region_tables(root: Path, loci: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    audit = []
    for population, trait, rel in GWAS_FILES:
        path = root / rel
        x = pd.read_csv(
            path, sep=r"\s+", usecols=["CHR", "SV-SNP:", "BP", "A1", "A2", "BETA", "SE", "P"]
        ).rename(columns={"CHR": "chr", "SV-SNP:": "sv_id", "BP": "pos", "BETA": "beta", "SE": "se", "P": "p", "A1": "a1", "A2": "a2"})
        total_n = len(x)
        for loc in loci.itertuples(index=False):
            z = x.loc[(x["chr"] == int(loc.chr)) & (x["pos"] >= int(loc.start)) & (x["pos"] <= int(loc.stop))].copy()
            if z.empty:
                continue
            z.insert(0, "locus", loc.locus)
            z.insert(1, "population", population)
            z.insert(2, "trait", trait)
            z["n_variants_in_region"] = len(z)
            z["region_bonferroni_threshold"] = 0.05 / len(z)
            z["n_variants_genome"] = total_n
            z["genome_bonferroni_threshold"] = 0.05 / total_n
            z["region_significant"] = z["p"] < z["region_bonferroni_threshold"]
            z["genome_significant"] = z["p"] < z["genome_bonferroni_threshold"]
            rows.append(z)
            top = z.sort_values("p").iloc[0]
            audit.append({
                "locus": loc.locus, "population": population, "trait": trait,
                "n_variants_in_region": len(z), "top_sv_id": top.sv_id,
                "top_pos": top.pos, "top_beta": top.beta, "top_p": top.p,
                "region_bonferroni_threshold": 0.05 / len(z),
                "genome_bonferroni_threshold": 0.05 / total_n,
                "top_region_significant": bool(top.p < 0.05 / len(z)),
                "top_genome_significant": bool(top.p < 0.05 / total_n),
            })
    return pd.concat(rows, ignore_index=True), pd.DataFrame(audit)


def paired_trait_evidence(gwas: pd.DataFrame, loci: pd.DataFrame) -> pd.DataFrame:
    expected = loci.set_index("locus")["expected_direction"].to_dict()
    rows = []
    for (locus, population), x in gwas.loc[gwas["population"].isin(["Landrace", "LargeWhite"])].groupby(["locus", "population"]):
        bf = x.loc[x["trait"] == "BackFat"].copy()
        la = x.loc[x["trait"] == "LoinArea"].copy()
        if bf.empty or la.empty:
            continue
        z = bf.merge(la, on=["locus", "population", "sv_id"], suffixes=("_bf", "_loin"), validate="one_to_one")
        z["alleles_identically_aligned"] = (z["a1_bf"] == z["a1_loin"]) & (z["a2_bf"] == z["a2_loin"])
        if not z["alleles_identically_aligned"].all():
            raise RuntimeError(f"Allele alignment differs between BF and LoinArea in {locus}/{population}")
        z["beta_product"] = z["beta_bf"] * z["beta_loin"]
        z["observed_direction"] = np.where(z["beta_product"] >= 0, "synergistic", "antagonistic")
        z["expected_direction"] = expected[locus]
        z["direction_concordant"] = z["observed_direction"] == z["expected_direction"]
        z["both_nominal"] = (z["p_bf"] < 0.05) & (z["p_loin"] < 0.05)
        z["both_region_corrected"] = z["region_significant_bf"] & z["region_significant_loin"]
        z["max_pair_p"] = z[["p_bf", "p_loin"]].max(axis=1)
        rows.append(z)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def fine_mapping(root: Path, loci: pd.DataFrame) -> pd.DataFrame:
    use = ["signal", "SNPname", "Chr", "Pos", "MAF", "sample_size", "effect", "Pval", "R", "Trait", "category", "renormedProb"]
    relevant = {"BF", "BackFat", "LoinArea", "AverageDailyGain", "AverageDailyGain_Finisher", "AverageDailyGain_Nursery"}
    out = []
    for population, filename in FINEMAP_FILES:
        for chunk in pd.read_csv(root / filename, usecols=use, chunksize=200000):
            chunk = chunk.loc[chunk["category"].eq("SV") & chunk["Trait"].isin(relevant)]
            for loc in loci.itertuples(index=False):
                z = chunk.loc[(chunk["Chr"] == int(loc.chr)) & (chunk["Pos"] >= int(loc.start)) & (chunk["Pos"] <= int(loc.stop))].copy()
                if z.empty:
                    continue
                z.insert(0, "locus", loc.locus)
                z.insert(1, "population", population)
                z["sv_id"] = "SV-" + z["Chr"].astype(int).astype(str) + ":" + z["Pos"].astype(int).astype(str)
                out.append(z)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["locus", "population"] + use + ["sv_id"])


def eqtl_tables(root: Path, loci: pd.DataFrame, genes: pd.DataFrame, finemap: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    candidate_ids = set(genes["gene_id"].dropna().astype(str))
    finemap_ids = set(finemap["sv_id"].dropna().astype(str))
    candidate_rows, finemap_rows = [], []
    for path in sorted(root.glob("*.txt.gz")):
        tissue = path.name.split(".")[0]
        x = pd.read_csv(path, sep=r"\s+")
        c = x.loc[x["pheno_id"].isin(candidate_ids)].copy()
        f = x.loc[x["variant_id"].isin(finemap_ids)].copy()
        if not c.empty:
            c.insert(0, "tissue", tissue)
            candidate_rows.append(c)
        if not f.empty:
            f.insert(0, "tissue", tissue)
            finemap_rows.append(f)
    c = pd.concat(candidate_rows, ignore_index=True) if candidate_rows else pd.DataFrame()
    f = pd.concat(finemap_rows, ignore_index=True) if finemap_rows else pd.DataFrame()
    return c, f


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--gwas-root", required=True)
    p.add_argument("--finemap-root", required=True)
    p.add_argument("--eqtl-root", required=True)
    p.add_argument("--loci", required=True)
    p.add_argument("--gene-table", required=True)
    p.add_argument("--sv-region-table", required=True)
    p.add_argument("--out-dir", required=True)
    a = p.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    loci = pd.read_csv(a.loci, sep="\t")
    genes = pd.read_csv(a.gene_table, sep="\t", dtype=str)
    sv_catalog = pd.read_csv(a.sv_region_table, sep="\t", compression="infer")

    gwas, gwas_top = gwas_region_tables(Path(a.gwas_root), loci)
    paired = paired_trait_evidence(gwas, loci)
    finemap = fine_mapping(Path(a.finemap_root), loci)
    marginal = gwas.rename(columns={
        "trait": "Trait", "beta": "marginal_gwas_beta", "se": "marginal_gwas_se",
        "p": "marginal_gwas_p", "region_significant": "marginal_region_significant",
        "genome_significant": "marginal_genome_significant",
    })[[
        "locus", "population", "Trait", "sv_id", "marginal_gwas_beta",
        "marginal_gwas_se", "marginal_gwas_p", "marginal_region_significant",
        "marginal_genome_significant",
    ]]
    finemap = finemap.merge(
        marginal, on=["locus", "population", "Trait", "sv_id"], how="left",
        validate="many_to_one",
    )
    catalog_cols = ["locus", "source", "SV_ID", "SVTYPE", "svlen", "af_numeric", "Symbol", "Ensembl_ID", "Consequences"]
    raw_catalog = sv_catalog[catalog_cols].drop_duplicates(["locus", "source", "SV_ID"])
    catalog = raw_catalog.groupby(["locus", "SV_ID"], as_index=False).agg(
        catalog_sources=("source", lambda s: ";".join(sorted(set(s)))),
        SVTYPE=("SVTYPE", "first"), svlen=("svlen", "first"),
        af_min=("af_numeric", "min"), af_max=("af_numeric", "max"),
        Symbol=("Symbol", lambda s: ";".join(sorted(set(str(v) for v in s if pd.notna(v))))),
        Ensembl_ID=("Ensembl_ID", lambda s: ";".join(sorted(set(str(v) for v in s if pd.notna(v))))),
        Consequences=("Consequences", lambda s: ";".join(sorted(set(str(v) for v in s if pd.notna(v))))),
    )
    finemap_annot = finemap.merge(
        catalog, left_on=["locus", "sv_id"], right_on=["locus", "SV_ID"], how="left"
    )
    candidate_eqtl, finemap_eqtl = eqtl_tables(Path(a.eqtl_root), loci, genes, finemap)

    # A compact, claim-safe table for manuscript triage.
    key = finemap_annot.sort_values(["renormedProb", "Pval"], ascending=[False, True]).copy()
    key["evidence_label"] = np.select(
        [
            (key["renormedProb"] >= 0.5) & (key["Pval"] < 5e-7),
            key["renormedProb"] >= 0.1,
        ],
        ["high_posterior_SV_finemap", "moderate_posterior_SV_finemap"],
        default="supporting_SV_finemap",
    )
    key["claim_limit"] = "single_trait_SV_evidence_not_two_trait_causal_replication"
    key["pvalue_definition_warning"] = "Pval_from_finemap_table_not_marginal_SV_GWAS_P"

    gwas.to_csv(out / "PIGSVOME_candidate_region_GWAS.tsv.gz", sep="\t", index=False, compression="gzip")
    gwas_top.to_csv(out / "PIGSVOME_candidate_region_GWAS_top.tsv", sep="\t", index=False)
    paired.to_csv(out / "PIGSVOME_BF_LoinArea_same_SV.tsv", sep="\t", index=False)
    finemap_annot.to_csv(out / "PIGSVOME_candidate_region_SV_finemap.tsv", sep="\t", index=False)
    key.to_csv(out / "PIGSVOME_key_SV_evidence.tsv", sep="\t", index=False)
    candidate_eqtl.to_csv(out / "PIGSVOME_candidate_gene_significant_eQTL.tsv", sep="\t", index=False)
    finemap_eqtl.to_csv(out / "PIGSVOME_finemapped_SV_significant_eQTL.tsv", sep="\t", index=False)

    audit = pd.DataFrame([
        {"metric": "GWAS_candidate_region_rows", "value": len(gwas)},
        {"metric": "GWAS_top_tests", "value": len(gwas_top)},
        {"metric": "paired_BF_LoinArea_rows", "value": len(paired)},
        {"metric": "paired_both_nominal", "value": int(paired.get("both_nominal", pd.Series(dtype=bool)).sum())},
        {"metric": "paired_both_region_corrected", "value": int(paired.get("both_region_corrected", pd.Series(dtype=bool)).sum())},
        {"metric": "SV_finemap_rows", "value": len(finemap)},
        {"metric": "SV_finemap_posterior_ge_0.5", "value": int((finemap.get("renormedProb", pd.Series(dtype=float)) >= 0.5).sum())},
        {"metric": "finemapped_SV_significant_eQTL_rows", "value": len(finemap_eqtl)},
    ])
    audit.to_csv(out / "PIGSVOME_association_audit.tsv", sep="\t", index=False)
    print(audit.to_string(index=False))
    print("\nKEY_SV_EVIDENCE")
    print(key[["locus", "population", "Trait", "sv_id", "sample_size", "Pval", "marginal_gwas_p", "marginal_region_significant", "marginal_genome_significant", "renormedProb", "SVTYPE", "af_min", "af_max", "Symbol", "Consequences", "evidence_label"]].to_string(index=False))
    print(f"PIGSVOME_ASSOCIATION_COMPLETE={out}")


if __name__ == "__main__":
    main()
