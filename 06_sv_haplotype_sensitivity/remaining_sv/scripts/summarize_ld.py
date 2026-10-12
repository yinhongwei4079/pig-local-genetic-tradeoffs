#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def position_from_id(value):
    z = str(value).replace("pp_", "").replace("chr", "").split("_")
    try:
        return int(z[1])
    except (IndexError, ValueError):
        return None


def read_ld(path, panel):
    x = pd.read_csv(path, sep=r"\s+")
    x.columns = [c.upper() for c in x.columns]
    if "SNP_B" not in x or "R2" not in x:
        raise RuntimeError(f"Unexpected PLINK LD columns in {path}: {x.columns.tolist()}")
    out = x[["CHR_B", "BP_B", "SNP_B", "R2"]].copy()
    out.columns = ["chr", "pos", "variant_id", "r2"]
    out["pos"] = pd.to_numeric(out.pos, errors="coerce").astype("Int64")
    out["panel"] = panel
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--locus", required=True)
    p.add_argument("--sv-id", required=True)
    p.add_argument("--ld-all", type=Path, required=True)
    p.add_argument("--ld-largewhite", type=Path, required=True)
    p.add_argument("--primary-cs", type=Path, required=True)
    p.add_argument("--duroc-cs", type=Path, required=True)
    p.add_argument("--conditioning", type=Path, required=True)
    p.add_argument("--out-all", type=Path, required=True)
    p.add_argument("--out-selected", type=Path, required=True)
    p.add_argument("--out-summary", type=Path, required=True)
    a = p.parse_args()

    ld = pd.concat([
        read_ld(a.ld_all, "GVM_all_pigs"),
        read_ld(a.ld_largewhite, "GVM_LargeWhite")
    ], ignore_index=True)
    ld.insert(0, "sv_id", a.sv_id)
    ld.insert(0, "locus", a.locus)

    primary = pd.read_csv(a.primary_cs, sep="\t")
    primary.columns = [c.lower() for c in primary.columns]
    primary = primary.loc[primary.locus.astype(str).eq(a.locus)].copy()
    if "lambda" in primary:
        primary = primary.loc[pd.to_numeric(primary["lambda"], errors="coerce").eq(0.01)].copy()
    pids = set(primary.snp.astype(str))
    ppos = {position_from_id(x) for x in pids} - {None}

    duroc = pd.read_csv(a.duroc_cs, sep="\t")
    duroc.columns = [c.lower() for c in duroc.columns]
    duroc = duroc.loc[duroc.locus.astype(str).eq(a.locus)].copy()
    dids = set(duroc.snp.astype(str))
    dpos = {position_from_id(x) for x in dids} - {None}

    cond = pd.read_csv(a.conditioning, sep="\t")
    cond = cond.loc[cond.locus.astype(str).eq(a.locus)].copy()
    cids = set(cond.variant_id.astype(str))
    cpos = {position_from_id(x) for x in cids} - {None}

    sv_pos = position_from_id(a.sv_id)
    ld["is_candidate_sv"] = ld.pos.eq(sv_pos)
    ld["primary_credible_set"] = ld.pos.isin(ppos)
    ld["duroc_credible_set"] = ld.pos.isin(dpos)
    ld["prespecified_lead"] = ld.pos.isin(cpos)
    ld["evidence_class"] = "regional_SNP"
    ld.loc[ld.primary_credible_set, "evidence_class"] = "primary_credible_set"
    ld.loc[ld.duroc_credible_set, "evidence_class"] = "duroc_credible_set"
    ld.loc[ld.prespecified_lead, "evidence_class"] = "prespecified_lead"

    a.out_all.parent.mkdir(parents=True, exist_ok=True)
    ld.sort_values(["panel", "pos"]).to_csv(a.out_all, sep="\t", index=False)

    requested_rows = []
    for vid in sorted(pids):
        requested_rows.append({"requested_variant_id": vid, "requested_pos": position_from_id(vid), "requested_class": "primary_credible_set", "requested_label": "primary_CS"})
    for vid in sorted(dids):
        requested_rows.append({"requested_variant_id": vid, "requested_pos": position_from_id(vid), "requested_class": "duroc_credible_set", "requested_label": "duroc_CS"})
    for r in cond.itertuples(index=False):
        requested_rows.append({"requested_variant_id": r.variant_id, "requested_pos": position_from_id(r.variant_id), "requested_class": "prespecified_lead", "requested_label": r.label})
    requested = pd.DataFrame(requested_rows).drop_duplicates()
    requested = requested.merge(pd.DataFrame({"panel": ["GVM_all_pigs", "GVM_LargeWhite"]}), how="cross")
    observed = ld.loc[ld.primary_credible_set | ld.duroc_credible_set | ld.prespecified_lead].copy()
    selected = requested.merge(observed, left_on=["panel", "requested_pos"], right_on=["panel", "pos"], how="left")
    selected.insert(0, "candidate_sv_id", a.sv_id)
    selected.insert(0, "candidate_locus", a.locus)
    selected.to_csv(a.out_selected, sep="\t", index=False)

    rows = []
    for panel, z in ld.groupby("panel"):
        regional = z.loc[~z.is_candidate_sv]
        row = {
            "locus": a.locus, "sv_id": a.sv_id, "panel": panel,
            "n_ld_variants": len(z),
            "max_regional_r2_excluding_sv": regional.r2.max(),
            "max_primary_cs_r2": z.loc[z.primary_credible_set, "r2"].max(),
            "max_duroc_cs_r2": z.loc[z.duroc_credible_set, "r2"].max(),
        }
        for r in cond.itertuples(index=False):
            row[f"r2_{r.label}"] = z.loc[z.pos.eq(position_from_id(r.variant_id)), "r2"].max()
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(a.out_summary, sep="\t", index=False)
    print(summary.to_string(index=False))
    print(f"SV_LD_SUMMARY_COMPLETE={a.out_summary}")


if __name__ == "__main__":
    main()

