#!/usr/bin/env python3
"""Create deterministic, bounded GWAS point sets for supplementary Manhattan/QQ plots."""

from __future__ import annotations

import argparse
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd


def esc(path: Path) -> str:
    return str(path.resolve()).replace("'", "''")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--harmonized", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(args.manifest, sep="\t")
    manifest = manifest[manifest["primary"].astype(str) == "1"]
    con = duckdb.connect()
    points = []
    qq = []
    for trait in manifest["trait"]:
        path = args.harmonized / f"{trait}.parquet"
        sampled = con.execute(f"""
          SELECT '{trait}' AS trait, try_cast(CHR AS INTEGER) AS CHR, BP, SNP, P
          FROM read_parquet('{esc(path)}')
          WHERE P <= 1e-5 OR abs(hash(SNP)) % 200 = 0
        """).fetchdf()
        points.append(sampled)
        pvals = sampled["P"].clip(lower=1e-300).sort_values().to_numpy()
        n = len(pvals)
        if n:
            expected = (pd.Series(range(1, n + 1)).to_numpy() - 0.5) / n
            qq.append(pd.DataFrame({"trait": trait, "expected": -np.log10(expected),
                                    "observed": -np.log10(pvals)}))
    pd.concat(points, ignore_index=True).to_csv(args.out_dir / "manhattan_points.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(qq, ignore_index=True).to_csv(args.out_dir / "qq_points.tsv.gz", sep="\t", index=False, compression="gzip")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
