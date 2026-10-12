#!/usr/bin/env python3
"""Create candidate loci from significant LAVA blocks and genome-wide GWAS leads."""

from __future__ import annotations

import argparse
import csv
import itertools
from collections import defaultdict
from pathlib import Path

import duckdb
import pandas as pd


def merge_intervals(rows: list[dict], flank: int) -> list[dict]:
    rows = sorted(rows, key=lambda r: (int(r["chr"]), int(r["start"]), int(r["stop"])))
    merged = []
    for row in rows:
        chrom, start, stop = int(row["chr"]), max(1, int(row["start"]) - flank), int(row["stop"]) + flank
        pair = row.get("pair", "")
        source = row.get("source", "")
        if merged and merged[-1]["chr"] == chrom and start <= merged[-1]["stop"]:
            merged[-1]["stop"] = max(merged[-1]["stop"], stop)
            merged[-1]["pairs"].add(pair)
            merged[-1]["sources"].add(source)
        else:
            merged.append(dict(chr=chrom, start=start, stop=stop, pairs={pair}, sources={source}))
    return merged


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lava", required=True, type=Path)
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--harmonized", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--unique-out", required=True, type=Path)
    ap.add_argument("--local-fdr", type=float, default=0.05)
    ap.add_argument("--gwas-p", type=float, default=5e-8)
    ap.add_argument("--flank", type=int, default=500_000)
    args = ap.parse_args()

    rows: list[dict] = []
    lava = pd.read_csv(args.lava, sep="\t")
    if "q" not in lava:
        lava["q"] = lava["p"].rank(method="first") / len(lava) * lava["p"].sort_values().values
    for _, r in lava[lava["q"] <= args.local_fdr].iterrows():
        rows.append(dict(chr=int(r["chr"]), start=int(r["start"]), stop=int(r["stop"]),
                         pair=f"{r['phen1']}|{r['phen2']}", source="LAVA"))

    manifest = pd.read_csv(args.manifest, sep="\t")
    primary_traits = manifest.loc[manifest["primary"].astype(str) == "1", "trait"].tolist()
    con = duckdb.connect()
    for trait in primary_traits:
        path = (args.harmonized / f"{trait}.parquet").resolve()
        query = f"SELECT CHR, BP FROM read_parquet('{str(path).replace(chr(39), chr(39)*2)}') WHERE P <= ? ORDER BY CHR, BP"
        leads = con.execute(query, [args.gwas_p]).fetchdf()
        for chrom, group in leads.groupby("CHR"):
            last = -10**18
            for bp in sorted(group["BP"].astype(int)):
                if bp - last >= 1_000_000:
                    rows.append(dict(chr=int(chrom), start=max(1, bp-250_000), stop=bp+250_000,
                                     pair=f"{trait}|{trait}", source="GWAS_LEAD"))
                    last = bp

    merged = merge_intervals(rows, args.flank)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    long_rows = []
    unique_rows = []
    for i, region in enumerate(merged, 1):
        locus = f"P1L{i:04d}"
        unique_rows.append(dict(locus=locus, chr=region["chr"], start=region["start"], stop=region["stop"],
                                sources=";".join(sorted(x for x in region["sources"] if x))))
        pairs = set(x for x in region["pairs"] if x and "|" in x)
        pairs.update(f"{a}|{b}" for a, b in itertools.combinations(primary_traits, 2))
        for pair in pairs:
            p1, p2 = pair.split("|", 1)
            if p1 != p2:
                long_rows.append(dict(locus=locus, chr=region["chr"], start=region["start"], stop=region["stop"],
                                      phen1=p1, phen2=p2, sources=";".join(sorted(region["sources"]))))
    pd.DataFrame(long_rows).to_csv(args.out, sep="\t", index=False)
    pd.DataFrame(unique_rows).to_csv(args.unique_out, sep="\t", index=False)
    print(f"Wrote {len(unique_rows)} unique regions and {len(long_rows)} trait-pair tests")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
