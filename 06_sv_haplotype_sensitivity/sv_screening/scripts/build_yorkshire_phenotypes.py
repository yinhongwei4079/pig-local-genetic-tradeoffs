#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata


def main() -> None:
    p = argparse.ArgumentParser(); p.add_argument("--root", type=Path, required=True); p.add_argument("--out", type=Path, required=True); a = p.parse_args()
    merged = None
    for path in sorted(a.root.rglob("*.phenotype.txt")):
        x = pd.read_csv(path, sep=r"\s+", engine="python")
        if x.shape[1] < 2: continue
        trait = path.name.split(".")[0]
        x = x.iloc[:, :2]; x.columns = ["IID", trait]
        x[trait] = pd.to_numeric(x[trait], errors="coerce")
        merged = x if merged is None else merged.merge(x, on="IID", how="outer")
    if merged is None or not {"BF100", "LMA100"}.issubset(merged.columns):
        raise RuntimeError("BF100/LMA100 phenotype files not found")
    for trait in [x for x in merged.columns if x != "IID"]:
        ok = merged[trait].notna(); n = int(ok.sum())
        merged.loc[ok, trait + "_INT"] = norm.ppf((rankdata(merged.loc[ok, trait]) - 0.5) / n)
    merged.insert(0, "FID", merged.IID)
    a.out.parent.mkdir(parents=True, exist_ok=True); merged.to_csv(a.out, sep="\t", index=False, na_rep="NA")
    print(f"YORKSHIRE_PHENOTYPES={a.out} samples={len(merged)}")


if __name__ == "__main__": main()
