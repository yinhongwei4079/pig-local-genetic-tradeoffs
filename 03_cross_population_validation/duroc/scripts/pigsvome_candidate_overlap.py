#!/usr/bin/env python3
"""Prioritise PIGSVOME structural variants around Project 1 candidate loci.

The script deliberately distinguishes broad regional overlap from proximity to a
fine-mapped SNP or an independent-cohort lead.  It also identifies approximate
cross-catalog matches (same chromosome/type, breakpoints within a configurable
tolerance) without claiming that these are molecularly identical alleles.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def read_sv(path: str, source: str) -> pd.DataFrame:
    x = pd.read_csv(path, sep=r"\s+", compression="infer", dtype=str)
    for col in ("CHR", "POS", "SVLEN", "AC", "AF"):
        x[col.lower()] = pd.to_numeric(x[col], errors="coerce")
    x = x.dropna(subset=["chr", "pos", "svlen"]).copy()
    x[["chr", "pos", "svlen"]] = x[["chr", "pos", "svlen"]].astype(int)
    x["source"] = source
    x["sv_start"] = x["pos"]
    # Insertions and breakends have a point breakpoint on the reference.  Other
    # records span the affected reference interval.
    span = np.where(x["SVTYPE"].isin(["INS", "BND"]), 0, np.maximum(x["svlen"].abs() - 1, 0))
    x["sv_end"] = x["sv_start"] + span.astype(int)
    x["af_numeric"] = pd.to_numeric(x["AF"], errors="coerce")
    x["ac_numeric"] = pd.to_numeric(x["AC"], errors="coerce")
    return x


def read_targets(credible_path: str, leads_path: str) -> pd.DataFrame:
    cs = pd.read_csv(credible_path, sep="\t", dtype=str)
    parsed = cs["SNP"].str.extract(r"^(?P<chr>\d+)_(?P<pos>\d+)_")
    cs["chr"] = pd.to_numeric(parsed["chr"], errors="coerce")
    cs["pos"] = pd.to_numeric(parsed["pos"], errors="coerce")
    cs = cs.dropna(subset=["chr", "pos"]).copy()
    cs[["chr", "pos"]] = cs[["chr", "pos"]].astype(int)
    cs["target_id"] = cs["SNP"]
    cs["target_type"] = "credible_set_SNP"
    cs["target_detail"] = (
        cs["trait"].astype(str) + ":lambda=" + cs["lambda"].astype(str)
        + ":component=" + cs["component"].astype(str)
        + ":PIP=" + cs["pip"].astype(str)
    )
    cs = cs[["locus", "chr", "pos", "target_id", "target_type", "target_detail"]]

    leads = pd.read_csv(leads_path, sep="\t", dtype=str)
    leads[["chr", "pos"]] = leads[["chr", "pos"]].astype(int)
    leads["target_id"] = leads["snp"]
    leads["target_type"] = "Duroc_shared_lead"
    leads["target_detail"] = leads["evidence"]
    leads = leads[["locus", "chr", "pos", "target_id", "target_type", "target_detail"]]
    return pd.concat([cs, leads], ignore_index=True).drop_duplicates(
        ["locus", "target_type", "target_id"]
    )


def regional_overlaps(sv: pd.DataFrame, loci: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for loc in loci.itertuples(index=False):
        z = sv.loc[
            (sv["chr"] == int(loc.chr))
            & (sv["sv_start"] <= int(loc.stop))
            & (sv["sv_end"] >= int(loc.start))
        ].copy()
        if z.empty:
            continue
        z.insert(0, "locus", loc.locus)
        z.insert(1, "phen1", loc.phen1)
        z.insert(2, "phen2", loc.phen2)
        z.insert(3, "locus_start", int(loc.start))
        z.insert(4, "locus_stop", int(loc.stop))
        rows.append(z)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def target_distances(region: pd.DataFrame, targets: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for loc, tloc in targets.groupby("locus"):
        s = region.loc[region["locus"] == loc]
        if s.empty:
            continue
        for target in tloc.itertuples(index=False):
            z = s.loc[s["chr"] == int(target.chr)].copy()
            if z.empty:
                continue
            z["target_pos"] = int(target.pos)
            z["target_id"] = target.target_id
            z["target_type"] = target.target_type
            z["target_detail"] = target.target_detail
            z["distance_bp"] = np.where(
                z["sv_end"] < int(target.pos),
                int(target.pos) - z["sv_end"],
                np.where(z["sv_start"] > int(target.pos), z["sv_start"] - int(target.pos), 0),
            ).astype(int)
            rows.append(z)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def cross_catalog(region: pd.DataFrame, tolerance: int) -> pd.DataFrame:
    ont = region.loc[region["source"] == "ONT"].copy()
    pg = region.loc[region["source"] == "PGVRP"].copy()
    rows = []
    for (loc, chrom, svtype), a in ont.groupby(["locus", "chr", "SVTYPE"]):
        b = pg.loc[(pg["locus"] == loc) & (pg["chr"] == chrom) & (pg["SVTYPE"] == svtype)]
        if b.empty:
            continue
        bpos = b["sv_start"].to_numpy()
        border = np.argsort(bpos)
        b = b.iloc[border].reset_index(drop=True)
        bpos = b["sv_start"].to_numpy()
        for r in a.itertuples(index=False):
            lo = np.searchsorted(bpos, r.sv_start - tolerance, side="left")
            hi = np.searchsorted(bpos, r.sv_start + tolerance, side="right")
            for j in range(lo, hi):
                q = b.iloc[j]
                length_ratio = min(abs(r.svlen), abs(int(q.svlen))) / max(abs(r.svlen), abs(int(q.svlen)))
                if length_ratio < 0.7:
                    continue
                rows.append({
                    "locus": loc, "chr": chrom, "SVTYPE": svtype,
                    "ont_sv_id": r.SV_ID, "ont_pos": r.sv_start, "ont_len": r.svlen,
                    "ont_af": r.af_numeric, "pgvrp_sv_id": q.SV_ID,
                    "pgvrp_pos": int(q.sv_start), "pgvrp_len": int(q.svlen),
                    "pgvrp_af": q.af_numeric, "breakpoint_delta_bp": abs(r.sv_start - int(q.sv_start)),
                    "length_ratio": length_ratio,
                    "match_definition": f"same_type_start_within_{tolerance}bp_length_ratio_ge_0.7",
                })
    return pd.DataFrame(rows)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--ont", required=True)
    p.add_argument("--pgvrp", required=True)
    p.add_argument("--loci", required=True)
    p.add_argument("--credible-sets", required=True)
    p.add_argument("--duroc-leads", required=True)
    p.add_argument("--gene-table", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--near-bp", type=int, default=10000)
    p.add_argument("--cross-catalog-tolerance", type=int, default=100)
    a = p.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    loci = pd.read_csv(a.loci, sep="\t")
    targets = read_targets(a.credible_sets, a.duroc_leads)
    genes = pd.read_csv(a.gene_table, sep="\t", dtype=str)
    candidate_symbols = set(genes.loc[genes["annotation_status"] == "mapped", "gene_name"].dropna())
    candidate_ids = set(genes["gene_id"].dropna())
    sv = pd.concat([read_sv(a.ont, "ONT"), read_sv(a.pgvrp, "PGVRP")], ignore_index=True)
    region = regional_overlaps(sv, loci)
    if region.empty:
        raise RuntimeError("No PIGSVOME SV overlaps any candidate locus")

    distances = target_distances(region, targets)
    nearest = (
        distances.sort_values(["locus", "target_type", "target_id", "distance_bp", "source", "SV_ID"])
        .groupby(["locus", "target_type", "target_id"], as_index=False)
        .head(1)
    )
    near = distances.loc[distances["distance_bp"] <= a.near_bp].copy()
    cross = cross_catalog(region, a.cross_catalog_tolerance)
    matched_ids = set(cross.get("ont_sv_id", pd.Series(dtype=str))) | set(cross.get("pgvrp_sv_id", pd.Series(dtype=str)))

    # Score all region SVs using only reproducible, pre-specified evidence.
    mind = (
        distances.sort_values(
            ["locus", "source", "SV_ID", "distance_bp", "target_type", "target_id"]
        )
        .groupby(["locus", "source", "SV_ID"], as_index=False)
        .head(1)[
            [
                "locus", "source", "SV_ID", "distance_bp", "target_id",
                "target_type", "target_pos", "target_detail",
            ]
        ]
        .rename(
            columns={
                "target_id": "nearest_target_id",
                "target_type": "nearest_target_type",
                "target_pos": "nearest_target_pos",
                "target_detail": "nearest_target_detail",
            }
        )
    )
    priority = region.merge(mind, on=["locus", "source", "SV_ID"], how="left")
    priority["cross_catalog_match"] = priority["SV_ID"].isin(matched_ids)
    priority["candidate_gene_annotation"] = priority["Symbol"].isin(candidate_symbols) | priority["Ensembl_ID"].isin(candidate_ids)
    priority["nonzero_af"] = priority["af_numeric"].fillna(0) > 0
    priority["near_credible_or_lead"] = priority["distance_bp"].fillna(np.inf) <= a.near_bp
    priority["priority_score"] = (
        4 * priority["near_credible_or_lead"].astype(int)
        + 3 * priority["candidate_gene_annotation"].astype(int)
        + 2 * priority["cross_catalog_match"].astype(int)
        + priority["nonzero_af"].astype(int)
    )
    priority["evidence_class"] = np.select(
        [
            priority["near_credible_or_lead"] & priority["cross_catalog_match"],
            priority["candidate_gene_annotation"],
            priority["near_credible_or_lead"],
            priority["cross_catalog_match"],
        ],
        ["A_near_target_cross_catalog", "B_candidate_gene_overlap", "C_near_target", "D_cross_catalog_region"],
        default="E_broad_region_only",
    )
    priority = priority.sort_values(
        ["priority_score", "locus", "distance_bp", "source", "SV_ID"],
        ascending=[False, True, True, True, True],
    )

    summary = region.assign(_nonzero=region["af_numeric"].fillna(0).gt(0)).groupby(
        ["locus", "source", "SVTYPE"], as_index=False
    ).agg(n_sv=("SV_ID", "nunique"), n_nonzero_af=("_nonzero", "sum"), median_af=("af_numeric", "median"))

    region.to_csv(out / "PIGSVOME_region_overlaps.tsv.gz", sep="\t", index=False, compression="gzip")
    summary.to_csv(out / "PIGSVOME_region_summary.tsv", sep="\t", index=False)
    near.to_csv(out / f"PIGSVOME_within_{a.near_bp}bp_of_targets.tsv", sep="\t", index=False)
    nearest.to_csv(out / "PIGSVOME_nearest_SV_per_target.tsv", sep="\t", index=False)
    cross.to_csv(out / "PIGSVOME_cross_catalog_matches.tsv", sep="\t", index=False)
    priority.loc[priority["evidence_class"] != "E_broad_region_only"].to_csv(
        out / "PIGSVOME_prioritized_SVs.tsv", sep="\t", index=False
    )
    targets.to_csv(out / "PIGSVOME_target_variants_used.tsv", sep="\t", index=False)

    counts = pd.DataFrame([
        {"metric": "all_catalog_SVs", "value": len(sv)},
        {"metric": "broad_region_overlaps", "value": len(region)},
        {"metric": f"within_{a.near_bp}bp_target_rows", "value": len(near)},
        {"metric": "unique_SVs_near_targets", "value": near[["source", "SV_ID"]].drop_duplicates().shape[0]},
        {"metric": "cross_catalog_pairs", "value": len(cross)},
        {"metric": "candidate_gene_annotated_SVs", "value": int(priority["candidate_gene_annotation"].sum())},
    ])
    counts.to_csv(out / "PIGSVOME_overlap_audit.tsv", sep="\t", index=False)
    print(counts.to_string(index=False))
    print(f"PIGSVOME_OVERLAP_COMPLETE={out}")


if __name__ == "__main__":
    main()
