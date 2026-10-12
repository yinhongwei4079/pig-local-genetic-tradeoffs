#!/usr/bin/env python3
from __future__ import annotations
import argparse
import importlib.util
from pathlib import Path
import pandas as pd


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def truthy(x):
    return str(x).strip().lower() in {"true", "1", "yes", "pass"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--v15", type=Path, required=True)
    p.add_argument("--v13", type=Path, required=True)
    p.add_argument("--v12", type=Path, required=True)
    p.add_argument("--candidates", type=Path, required=True)
    p.add_argument("--conditioning", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    candidates = pd.read_csv(a.candidates, sep="\t")
    cond = pd.read_csv(a.conditioning, sep="\t")
    rows = []

    def add(item, path, ok, detail=""):
        rows.append({"item": item, "path": str(path), "status": "PASS" if ok else "FAIL", "detail": detail})

    expected = {
        ("P1L0022", "pp_chr1_162898386_DEL"),
        ("P1L0025", "pp_chr1_207896219_DEL"),
        ("P1L0055", "pp_chr2_142659545_INS"),
        ("P1L0055", "pp_chr2_143612223_DEL"),
    }
    observed = set(zip(candidates.locus.astype(str), candidates.sv_id.astype(str)))
    add("exact_four_remaining_candidates", a.candidates, observed == expected, f"observed={len(observed)}")
    add("APBB3_not_retested", a.candidates, "pp_chr2_141940037_DEL" not in set(candidates.sv_id.astype(str)), "excluded by design")
    counts = candidates.groupby("locus").size().to_dict()
    add("candidate_count_by_locus", a.candidates, counts == {"P1L0022": 1, "P1L0025": 1, "P1L0055": 2}, str(counts))

    cv_path = a.v15 / "results/tables/ST_V15_03_SV_imputation_CV.tsv"
    add("v15_cross_validation", cv_path, nonempty(cv_path))
    if nonempty(cv_path):
        cv = pd.read_csv(cv_path, sep="\t")
        cv["sv_key"] = cv.sv_id.astype(str).str.replace(r"^pp_", "", regex=True)
        merged = candidates.merge(cv[["locus", "sv_key", "imputation_pass"]], on=["locus", "sv_key"], how="left")
        ok = len(merged) == 4 and merged.imputation_pass.map(truthy).all()
        add("four_candidates_pass_five_fold_CV", cv_path, ok, f"matched={merged.imputation_pass.notna().sum()}/4")

    required_labels = {"primary_BF_lead", "primary_LMP_lead", "duroc_shared_lead"}
    cond_ok = all(set(z.label.astype(str)) == required_labels for _, z in cond.groupby("locus"))
    add("prespecified_conditioning_complete", a.conditioning, cond_ok, f"rows={len(cond)}")

    common = {
        "duroc_h5": a.v13 / "work/duroc_prepare/candidate_genotypes.h5",
        "duroc_index": a.v13 / "work/duroc_prepare/candidate_variant_index.tsv",
        "duroc_phenotypes": a.v13 / "work/duroc_prepare/duroc_phenotypes.tsv",
        "primary_credible_sets": a.v12 / "tables/ST_V12_11_primary_credible_sets.tsv",
        "duroc_credible_sets": a.v12 / "tables/ST_V12_10_Duroc_credible_sets.tsv",
        "largewhite_keep": a.v15 / "work/gvm/sample_lists/largewhite.keep",
    }
    for name, path in common.items():
        add(name, path, nonempty(path))
    for locus, chrom in sorted(set(zip(candidates.locus.astype(str), candidates.chr.astype(str)))):
        for kind in ["phased", "unphased"]:
            path = a.v15 / f"work/gvm/{locus}.reference.{kind}.vcf.gz"
            add(f"{locus}_{kind}_reference", path, nonempty(path))
        for suffix in ["pcs.tsv", "grm.npy"]:
            path = a.v13 / f"work/duroc_pcs/loco_chr{chrom}_{suffix}"
            add(f"chr{chrom}_{suffix}", path, nonempty(path))
    for mod in ["numpy", "pandas", "scipy", "h5py", "openpyxl"]:
        add(f"python:{mod}", Path("environment"), importlib.util.find_spec(mod) is not None)

    out = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    print(out.to_string(index=False))
    if (out.status != "PASS").any():
        raise SystemExit("V17_PREFLIGHT=FAIL")
    print("V17_PREFLIGHT=PASS")


if __name__ == "__main__":
    main()
