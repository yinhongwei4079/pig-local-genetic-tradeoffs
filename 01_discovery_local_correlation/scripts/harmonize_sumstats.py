#!/usr/bin/env python3
"""Standardise signed GWAS and align every effect to the PigGTEx LD reference A1."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

import duckdb


def sql_path(path: Path) -> str:
    return str(path.resolve()).replace("'", "''")


def qid(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


FORMATS = {
    "alpha": dict(chr="CHR", bp="POS", snp="SNP", a1="A1", a2="A2", n="N", af="AF1",
                  beta="BETA", se="SE", p="P"),
    "gwasatlas_imputation": dict(chr="chr", bp="ps", snp="rs", a1="allele1", a2="allele0",
                                  n=None, af="af", beta="beta", se="se", p="p_wald"),
    "gwasatlas_array": dict(chr="chr", bp="ps", snp="rs", a1="allele1", a2="allele0",
                             n=None, af="af", beta="beta", se="se", p="p_wald"),
}


def complement(expr: str) -> str:
    return f"CASE upper({expr}) WHEN 'A' THEN 'T' WHEN 'T' THEN 'A' WHEN 'C' THEN 'G' WHEN 'G' THEN 'C' ELSE upper({expr}) END"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--ref-bim", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--qc-out", required=True, type=Path)
    ap.add_argument("--maf", type=float, default=0.01)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    args.qc_out.parent.mkdir(parents=True, exist_ok=True)

    with args.manifest.open(encoding="utf-8") as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))

    con = duckdb.connect(str(args.outdir / "harmonization.duckdb"))
    con.execute("PRAGMA threads=8")
    con.execute("PRAGMA preserve_insertion_order=false")
    con.execute("DROP TABLE IF EXISTS ref")
    con.execute(f"""
        CREATE TABLE ref AS
        SELECT CAST(CHR AS VARCHAR) AS CHR, CAST(SNP AS VARCHAR) AS SNP,
               CAST(BP AS BIGINT) AS BP, upper(A1) AS RA1, upper(A2) AS RA2
        FROM read_csv('{sql_path(args.ref_bim)}', delim='\t', header=false,
          columns={{'CHR':'VARCHAR','SNP':'VARCHAR','CM':'DOUBLE','BP':'BIGINT','A1':'VARCHAR','A2':'VARCHAR'}})
        WHERE try_cast(CHR AS INTEGER) BETWEEN 1 AND 18
    """)
    con.execute("CREATE INDEX ref_pos ON ref(CHR, BP)")

    qc_rows = []
    lava_info = []
    for row in traits:
        trait = row["trait"]
        is_primary = str(row.get("primary", "1")) == "1"
        fmt = FORMATS[row["source"]]
        source = Path(row["file"])
        direction = float(row["direction"])
        n_expr = qid(fmt["n"]) if fmt["n"] else "(1490 - coalesce(try_cast(\"n_miss\" AS DOUBLE),0))"
        read_expr = (
            f"read_csv_auto('{sql_path(source)}', delim='\\t', header=true, sample_size=200000, "
            "compression='auto', nullstr='NA', ignore_errors=false)"
        )
        con.execute("DROP VIEW IF EXISTS raw")
        con.execute(f"CREATE TEMP VIEW raw AS SELECT * FROM {read_expr}")
        raw_n = con.execute("SELECT count(*) FROM raw").fetchone()[0]

        a1 = f"upper(trim(cast({qid(fmt['a1'])} AS VARCHAR)))"
        a2 = f"upper(trim(cast({qid(fmt['a2'])} AS VARCHAR)))"
        chr_expr = f"regexp_replace(cast({qid(fmt['chr'])} AS VARCHAR), '^(chr|CHR)', '')"
        bp_expr = f"try_cast({qid(fmt['bp'])} AS BIGINT)"
        beta_expr = f"try_cast({qid(fmt['beta'])} AS DOUBLE) * ({direction})"
        se_expr = f"try_cast({qid(fmt['se'])} AS DOUBLE)"
        p_expr = f"greatest(try_cast({qid(fmt['p'])} AS DOUBLE), 1e-300)"
        af_expr = f"try_cast({qid(fmt['af'])} AS DOUBLE)"

        con.execute("DROP TABLE IF EXISTS norm")
        con.execute(f"""
            CREATE TEMP TABLE norm AS
            SELECT {chr_expr} AS CHR, {bp_expr} AS BP, {a1} AS A1, {a2} AS A2,
                   try_cast({n_expr} AS DOUBLE) AS N, {af_expr} AS AF,
                   {beta_expr} AS BETA0, {se_expr} AS SE, {p_expr} AS P
            FROM raw
            WHERE try_cast({chr_expr} AS INTEGER) BETWEEN 1 AND 18
              AND {bp_expr} > 0 AND {se_expr} > 0
              AND {p_expr} > 0 AND {p_expr} <= 1
              AND {af_expr} BETWEEN {args.maf} AND {1-args.maf}
              AND length({a1}) > 0 AND length({a2}) > 0
              AND NOT (({a1}='A' AND {a2}='T') OR ({a1}='T' AND {a2}='A')
                    OR ({a1}='C' AND {a2}='G') OR ({a1}='G' AND {a2}='C'))
        """)
        valid_n = con.execute("SELECT count(*) FROM norm").fetchone()[0]
        ca1, ca2 = complement("n.A1"), complement("n.A2")
        con.execute("DROP TABLE IF EXISTS aligned")
        con.execute(f"""
            CREATE TEMP TABLE aligned AS
            SELECT r.CHR, r.BP, r.SNP, r.RA1 AS A1, r.RA2 AS A2, n.N,
                   CASE
                     WHEN n.A1=r.RA1 AND n.A2=r.RA2 THEN n.AF
                     WHEN n.A1=r.RA2 AND n.A2=r.RA1 THEN 1-n.AF
                     WHEN {ca1}=r.RA1 AND {ca2}=r.RA2 THEN n.AF
                     WHEN {ca1}=r.RA2 AND {ca2}=r.RA1 THEN 1-n.AF
                   END AS AF,
                   CASE
                     WHEN n.A1=r.RA1 AND n.A2=r.RA2 THEN n.BETA0
                     WHEN n.A1=r.RA2 AND n.A2=r.RA1 THEN -n.BETA0
                     WHEN {ca1}=r.RA1 AND {ca2}=r.RA2 THEN n.BETA0
                     WHEN {ca1}=r.RA2 AND {ca2}=r.RA1 THEN -n.BETA0
                   END AS BETA,
                   n.SE, n.P, n.BETA0/n.SE AS Z_ORIGINAL,
                   row_number() OVER (PARTITION BY r.SNP ORDER BY n.P, n.SE) AS rn
            FROM norm n JOIN ref r ON n.CHR=r.CHR AND n.BP=r.BP
            WHERE (n.A1=r.RA1 AND n.A2=r.RA2)
               OR (n.A1=r.RA2 AND n.A2=r.RA1)
               OR ({ca1}=r.RA1 AND {ca2}=r.RA2)
               OR ({ca1}=r.RA2 AND {ca2}=r.RA1)
        """)
        matched_n = con.execute("SELECT count(*) FROM aligned WHERE rn=1").fetchone()[0]
        # Primary traits require enough overlap for LDSC/LAVA/fine mapping.
        # IMF_ARRAY is explicitly secondary and is retained only as a sparse
        # array-platform sensitivity panel, so it must not stop the core run.
        minimum_matched = 10_000 if is_primary else 1_000
        if matched_n < minimum_matched:
            role = "primary" if is_primary else "secondary"
            raise RuntimeError(
                f"{trait} ({role}): only {matched_n} variants matched the LD reference; "
                f"minimum is {minimum_matched}"
            )

        parquet = args.outdir / f"{trait}.parquet"
        tsv = args.outdir / f"{trait}.lava.tsv.gz"
        con.execute(f"""COPY (
            SELECT CHR, BP, SNP, A1, A2, N, AF, BETA, SE, P, BETA/SE AS Z
            FROM aligned WHERE rn=1 ORDER BY try_cast(CHR AS INTEGER), BP
        ) TO '{sql_path(parquet)}' (FORMAT PARQUET, COMPRESSION ZSTD)""")
        con.execute(f"""COPY (
            SELECT CHR, BP, SNP, A1, A2, N, AF, BETA, SE, P, BETA/SE AS Z
            FROM aligned WHERE rn=1 ORDER BY try_cast(CHR AS INTEGER), BP
        ) TO '{sql_path(tsv)}' (FORMAT CSV, HEADER, DELIMITER '\t', COMPRESSION GZIP)""")

        qc_rows.append(dict(trait=trait, source=str(source), raw_variants=raw_n,
                            valid_nonambiguous=valid_n, matched_reference=matched_n,
                            match_fraction=matched_n / max(raw_n, 1), direction=direction,
                            analysis_role="primary" if is_primary else "secondary_sensitivity",
                            status="PASS" if ((matched_n >= 100_000 and matched_n / raw_n >= 0.02)
                                              if is_primary else matched_n >= minimum_matched) else "REVIEW"))
        if is_primary:
            lava_info.append(dict(phenotype=trait, cases="NA", controls="NA", filename=str(tsv.resolve())))

    with args.qc_out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(qc_rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(qc_rows)
    info_path = args.outdir / "lava_input.info.txt"
    with info_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(lava_info[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(lava_info)
    (args.outdir / "harmonization_parameters.json").write_text(
        json.dumps({"maf": args.maf, "drop_palindromic": True, "reference": str(args.ref_bim)}, indent=2),
        encoding="utf-8",
    )
    print(f"Harmonised {len(traits)} traits. QC: {args.qc_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
