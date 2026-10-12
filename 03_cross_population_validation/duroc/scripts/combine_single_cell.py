#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--muscle-dir", required=True)
    ap.add_argument("--adipose-dir", default="")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    dirs = [Path(args.muscle_dir)]
    if args.adipose_dir and Path(args.adipose_dir).is_dir():
        dirs.append(Path(args.adipose_dir))
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    expr = [pd.read_csv(d / "candidate_gene_celltype_expression.tsv", sep="\t") for d in dirs]
    audit = [pd.read_csv(d / "cluster_annotation_audit.tsv", sep="\t") for d in dirs]
    pd.concat(expr, ignore_index=True).to_csv(
        out / "candidate_gene_celltype_expression.tsv", sep="\t", index=False)
    pd.concat(audit, ignore_index=True).to_csv(
        out / "cluster_annotation_audit.tsv", sep="\t", index=False)
    print(f"SINGLE_CELL_COMBINED datasets={len(dirs)} expression_rows={sum(map(len, expr))}")


if __name__ == "__main__":
    main()
