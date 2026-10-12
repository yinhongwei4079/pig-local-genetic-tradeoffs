#!/usr/bin/env python3
"""Intersect GWAS credible sets with released PigGTEx SuSiE PIP/credible sets."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import pandas as pd


def normalise(value: str) -> str:
    return value.lower().removeprefix("chr").replace(":", "_")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gwas-credible", required=True, type=Path)
    ap.add_argument("--piggtex-eqtl", required=True, type=Path)
    ap.add_argument("--piggtex-sqtl", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--min-pip", type=float, default=0.01)
    args = ap.parse_args()

    gwas = pd.read_csv(args.gwas_credible, sep="\t")
    if gwas.empty:
        pd.DataFrame().to_csv(args.out, sep="\t", index=False)
        return 0
    gwas["variant_norm"] = gwas["SNP"].astype(str).map(normalise)
    gwas = gwas[["locus", "trait", "component", "SNP", "pip", "variant_norm"]]
    output = []
    for qtl_type, root in (("eQTL", args.piggtex_eqtl), ("sQTL", args.piggtex_sqtl)):
        for tissue in ("Muscle", "Adipose", "Liver", "Hypothalamus"):
            path = root / f"{tissue}.susieinf.gz"
            if not path.is_file():
                raise FileNotFoundError(path)
            for chunk in pd.read_csv(path, sep="\t", compression="gzip", chunksize=500_000,
                                     usecols=lambda c: c in {"tissue","gene_id","variant_id","prob","cs","zval","post_mean"}):
                chunk["prob"] = pd.to_numeric(chunk["prob"], errors="coerce").fillna(0)
                chunk = chunk[(chunk["prob"] >= args.min_pip) | (pd.to_numeric(chunk["cs"], errors="coerce") >= 0)]
                if chunk.empty:
                    continue
                chunk["variant_norm"] = chunk["variant_id"].astype(str).map(normalise)
                hit = gwas.merge(chunk, on="variant_norm", how="inner", suffixes=("_gwas", "_qtl"))
                if hit.empty:
                    continue
                hit["qtl_type"] = qtl_type
                hit["tissue"] = tissue
                output.append(hit)
    ans = pd.concat(output, ignore_index=True) if output else pd.DataFrame()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    ans.to_csv(args.out, sep="\t", index=False)
    print(f"PigGTEx fine-map overlaps: {len(ans)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
