#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--input-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--gate", type=Path, required=True)
    a = p.parse_args()
    files = sorted(a.input_dir.glob("*.evaluation.tsv"))
    if not files:
        raise RuntimeError(f"no CV evaluations in {a.input_dir}")
    x = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    if x.empty:
        raise RuntimeError("CV evaluation files contain no candidate SV rows")
    x["present_in_imputed"] = x["present_in_imputed"].astype(str).str.lower().eq("true")
    out = x.groupby(["locus", "sv_id", "chr", "pos", "ref", "alt"], dropna=False).agg(
        folds_total=("fold", "nunique"), folds_present=("present_in_imputed", "sum"),
        folds_with_r2=("imputation_r2", "count"), n=("n", "sum"), truth_maf=("truth_maf", "mean"),
        truth_carriers=("truth_carriers", "sum"), imputation_r2_min=("imputation_r2", "min"),
        imputation_r2_median=("imputation_r2", "median"), beagle_dr2_min=("beagle_dr2", "min"),
        gt_concordance=("gt_concordance", "mean"), nonref_concordance=("nonref_concordance", "mean"),
    ).reset_index()
    out["imputation_pass"] = (out.folds_total == 5) & (out.folds_present >= 4) & (out.folds_with_r2 >= 4) & (out.truth_carriers >= 10) & (out.imputation_r2_min >= .8) & ((out.beagle_dr2_min >= .8) | out.beagle_dr2_min.isna())
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    gate = out.groupby("locus").imputation_pass.any().rename("has_validated_sv").reset_index()
    gate.to_csv(a.gate, sep="\t", index=False)
    print(f"SV_CV_SUMMARY={a.out} pass={out.imputation_pass.sum()}/{len(out)}")


if __name__ == "__main__":
    main()
