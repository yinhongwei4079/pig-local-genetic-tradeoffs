#!/usr/bin/env python3
"""P-only PigBiobank locus replication and F2 best-QTL directional support."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from pathlib import Path

import pandas as pd


def pigbiobank(root: Path, loci: pd.DataFrame) -> pd.DataFrame:
    out = []
    for path in sorted(root.glob("*.txt.gz")):
        trait = path.name.removesuffix(".txt.gz")
        for chunk in pd.read_csv(path, sep="\t", chunksize=500_000, compression="gzip"):
            chunk["chromosome"] = pd.to_numeric(chunk["chromosome"], errors="coerce")
            chunk["position"] = pd.to_numeric(chunk["position"], errors="coerce")
            chunk["p_value"] = pd.to_numeric(chunk["p_value"], errors="coerce")
            for r in loci.itertuples(index=False):
                hit = chunk[(chunk.chromosome == r.chr) & chunk.position.between(r.start, r.stop)]
                if hit.empty:
                    continue
                best = hit.loc[hit.p_value.idxmin()]
                out.append(dict(locus=r.locus, trait=trait, chr=int(r.chr), position=int(best.position),
                                min_p=float(best.p_value), n_variants=len(hit), direction_available=False))
    if not out:
        return pd.DataFrame(columns=["locus","trait","chr","position","min_p","n_variants","direction_available"])
    frame = pd.DataFrame(out)
    return frame.sort_values("min_p").drop_duplicates(["locus", "trait"])


def f2_support(path: Path, qtl_type: str, credible: set[str]) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    frame["SNP"] = frame["variant_id"].str.replace(r"^chr", "", regex=True).str.replace("_", ":", regex=False)
    frame["in_gwas_credible_set"] = frame["SNP"].isin(credible)
    frame["qtl_type"] = qtl_type
    keep = [c for c in ["phenotype_id","variant_id","slope","slope_se","pval_nominal","qval","is_eGene",
                         "in_gwas_credible_set","qtl_type"] if c in frame]
    return frame.loc[frame["in_gwas_credible_set"], keep]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", required=True, type=Path)
    ap.add_argument("--pigbiobank", required=True, type=Path)
    ap.add_argument("--credible", required=True, type=Path)
    ap.add_argument("--f2-dir", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    loci = pd.read_csv(args.loci, sep="\t")
    pigbiobank(args.pigbiobank, loci).to_csv(args.out_dir / "pigbiobank_locus_replication.tsv", sep="\t", index=False)
    cs = pd.read_csv(args.credible, sep="\t") if args.credible.stat().st_size else pd.DataFrame()
    credible = set(cs.get("SNP", pd.Series(dtype=str)).astype(str).str.replace("_", ":", regex=False))
    f2 = pd.concat([
        f2_support(args.f2_dir / "F2.582id.cis-eqtl.fdr0.05.txt", "eQTL", credible),
        f2_support(args.f2_dir / "F2.582id.cis-sqtl.fdr0.05.txt", "sQTL", credible),
    ], ignore_index=True)
    f2.to_csv(args.out_dir / "f2_credible_set_support.tsv", sep="\t", index=False)
    print(f"Wrote replication outputs to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

