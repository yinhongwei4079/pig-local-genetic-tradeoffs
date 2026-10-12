#!/usr/bin/env python3
"""Annotate the frozen v11 QTL ledger with the project-matched Sscrofa11.1 GTF."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import re
from pathlib import Path

import pandas as pd


ATTR_GTF = re.compile(r'(\S+)\s+"([^"]+)"')


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" else path.open("rt", encoding="utf-8", errors="replace")


def sha256(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(block_size)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def parse_attributes(text: str) -> dict[str, str]:
    attrs = dict(ATTR_GTF.findall(text))
    if attrs:
        return attrs
    out: dict[str, str] = {}
    for field in text.rstrip(";").split(";"):
        if "=" not in field:
            continue
        key, value = field.split("=", 1)
        out[key.strip()] = value.strip()
    return out


def load_gene_annotation(path: Path, wanted: set[str]) -> pd.DataFrame:
    rows: list[dict[str, str]] = []
    with open_text(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = parse_attributes(fields[8])
            gene_id = (attrs.get("gene_id") or attrs.get("ID") or "").replace("gene:", "").split(".")[0]
            if gene_id not in wanted:
                continue
            rows.append(
                {
                    "gene_id": gene_id,
                    "annotated_gene_name": attrs.get("gene_name") or attrs.get("Name") or gene_id,
                    "annotated_gene_biotype": attrs.get("gene_biotype") or attrs.get("gene_type") or attrs.get("biotype") or "",
                    "annotation_chr": fields[0],
                    "annotation_start": fields[3],
                    "annotation_end": fields[4],
                    "annotation_strand": fields[6],
                }
            )
    if not rows:
        return pd.DataFrame(
            columns=[
                "gene_id",
                "annotated_gene_name",
                "annotated_gene_biotype",
                "annotation_chr",
                "annotation_start",
                "annotation_end",
                "annotation_strand",
            ]
        )
    return pd.DataFrame(rows).drop_duplicates("gene_id", keep="first")


def truthy_name(name: object, gene_id: object) -> bool:
    value = str(name or "").strip()
    return bool(value) and value != str(gene_id).strip()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--v11-root", required=True, type=Path)
    parser.add_argument("--v12-root", required=True, type=Path)
    parser.add_argument("--gtf", required=True, type=Path)
    args = parser.parse_args()

    source = args.v11_root / "results" / "qtl" / "QTL22_mechanism_ledger.tsv"
    source_genes = args.v11_root / "results" / "qtl" / "QTL22_gene_priority.tsv"
    if not source.is_file() or not source_genes.is_file():
        raise FileNotFoundError("v11 QTL ledger or gene-priority table is missing")
    if not args.gtf.is_file():
        raise FileNotFoundError(f"Project-matched GTF is missing: {args.gtf}")

    qtl = pd.read_csv(source, sep="\t", dtype={"gene_id": str})
    genes = pd.read_csv(source_genes, sep="\t", dtype={"gene_id": str})
    wanted = set(qtl["gene_id"].astype(str).str.split(".").str[0])
    annotation = load_gene_annotation(args.gtf, wanted)

    def annotate(frame: pd.DataFrame) -> pd.DataFrame:
        out = frame.copy()
        out["gene_id"] = out["gene_id"].astype(str).str.split(".").str[0]
        out = out.drop(columns=[c for c in ["gene_name", "gene_biotype"] if c in out.columns])
        out = out.merge(annotation, on="gene_id", how="left", validate="many_to_one")
        out["gene_name"] = out["annotated_gene_name"].fillna(out["gene_id"])
        out["gene_biotype"] = out["annotated_gene_biotype"].fillna("")
        out["annotation_status"] = ["mapped" if truthy_name(n, g) else "unresolved" for n, g in zip(out["gene_name"], out["gene_id"])]
        return out.drop(columns=["annotated_gene_name", "annotated_gene_biotype"])

    annotated_qtl = annotate(qtl)
    annotated_genes = annotate(genes)
    unique_audit = annotated_genes[
        [
            "gene_id",
            "gene_name",
            "gene_biotype",
            "annotation_chr",
            "annotation_start",
            "annotation_end",
            "annotation_strand",
            "annotation_status",
        ]
    ].drop_duplicates("gene_id")
    unique_audit["gtf_file"] = args.gtf.name
    unique_audit["gtf_sha256"] = sha256(args.gtf)

    outdir = args.v12_root / "results" / "qtl"
    outdir.mkdir(parents=True, exist_ok=True)
    annotated_qtl.to_csv(outdir / "QTL22_mechanism_ledger_annotated.tsv", sep="\t", index=False)
    annotated_genes.to_csv(outdir / "QTL22_gene_priority_annotated.tsv", sep="\t", index=False)
    unique_audit.to_csv(outdir / "gene_annotation_audit.tsv", sep="\t", index=False)

    mapped = int((unique_audit["annotation_status"] == "mapped").sum())
    total = len(unique_audit)
    print(f"GTF={args.gtf}")
    print(f"GTF_SHA256={unique_audit['gtf_sha256'].iloc[0] if total else sha256(args.gtf)}")
    print(f"GENE_ANNOTATION_MAPPED={mapped}/{total}")
    if total != 7:
        raise RuntimeError(f"Expected seven unique v11 QTL genes, found {total}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
