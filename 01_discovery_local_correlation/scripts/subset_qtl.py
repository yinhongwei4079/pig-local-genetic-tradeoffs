#!/usr/bin/env python3
"""Scan each full PigGTEx QTL file once and retain only candidate regions."""

from __future__ import annotations

import argparse
from pathlib import Path

import duckdb
import pandas as pd


def esc(path: Path) -> str:
    return str(path.resolve()).replace("'", "''")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", required=True, type=Path)
    ap.add_argument("--qtl-root", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    loci = pd.read_csv(args.loci, sep="\t")
    con = duckdb.connect(str(args.out_dir / "qtl_subset.duckdb"))
    con.register("loci_frame", loci)
    con.execute("CREATE OR REPLACE TABLE loci AS SELECT * FROM loci_frame")

    for qtl_type in ("eQTL", "sQTL"):
        for tissue in ("Muscle", "Adipose", "Liver", "Hypothalamus"):
            source = args.qtl_root / f"{qtl_type}__{tissue}.cis_qtl_pairs.1_18.txt.gz"
            if not source.is_file():
                raise FileNotFoundError(source)
            out = args.out_dir / f"{qtl_type}_{tissue}.candidate.tsv.gz"
            con.execute(f"""
              COPY (
                WITH q AS (
                  SELECT *, try_cast(split_part(variant_id, '_', 1) AS INTEGER) AS CHR,
                         try_cast(split_part(variant_id, '_', 2) AS BIGINT) AS BP,
                         upper(split_part(variant_id, '_', 3)) AS REF,
                         upper(split_part(variant_id, '_', 4)) AS ALT
                  FROM read_csv_auto('{esc(source)}', delim='\t', header=true,
                       compression='gzip', sample_size=200000)
                )
                SELECT l.locus, l.chr, l.start, l.stop, '{qtl_type}' AS qtl_type,
                       '{tissue}' AS tissue, q.* EXCLUDE(CHR, BP)
                FROM q JOIN loci l ON q.CHR=l.chr AND q.BP BETWEEN l.start AND l.stop
              ) TO '{esc(out)}' (FORMAT CSV, HEADER, DELIMITER '\t', COMPRESSION GZIP)
            """)
            print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

