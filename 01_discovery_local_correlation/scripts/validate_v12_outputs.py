#!/usr/bin/env python3
"""Validate v12 figures, tables, annotations, workbook, and v11 immutability contract."""
from __future__ import annotations

import argparse
import struct
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook


def png_size(path: Path) -> tuple[int, int]:
    with path.open("rb") as handle:
        signature = handle.read(24)
    if len(signature) < 24 or signature[:8] != b"\x89PNG\r\n\x1a\n":
        raise RuntimeError(f"Invalid PNG: {path}")
    return struct.unpack(">II", signature[16:24])


def valid_pdf(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size < 1000:
        return False
    with path.open("rb") as handle:
        return handle.read(5) == b"%PDF-"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--v11-root", required=True, type=Path)
    parser.add_argument("--v12-root", required=True, type=Path)
    args = parser.parse_args()

    res = args.v12_root / "results"
    tables = res / "tables"
    gates: list[dict[str, object]] = []

    candidate = pd.read_csv(tables / "Table1_v12_candidate_ranking.tsv", sep="\t")
    evidence = pd.read_csv(tables / "ST_V12_03_categorical_evidence_matrix.tsv", sep="\t")
    qtl = pd.read_csv(tables / "ST_V12_05_QTL22_annotated.tsv", sep="\t")
    annotation = pd.read_csv(tables / "ST_V12_08_gene_annotation_audit.tsv", sep="\t")
    build_audit = pd.read_csv(tables / "ST_V12_14_build_audit.tsv", sep="\t")

    gates.append({"gate": "five_candidates_unique_rank", "status": "PASS" if len(candidate) == 5 and candidate["candidate_rank"].nunique() == 5 else "FAIL", "detail": len(candidate)})
    gates.append({"gate": "categorical_evidence_only", "status": "PASS" if len(evidence) == 25 and set(evidence["support_level"]) <= {"Strong", "Moderate", "Limited", "Absent"} else "FAIL", "detail": len(evidence)})
    gates.append({"gate": "qtl22_unique", "status": "PASS" if len(qtl) == 22 and qtl["mechanism_id"].nunique() == 22 else "FAIL", "detail": len(qtl)})
    mapped = int((annotation["annotation_status"] == "mapped").sum())
    gates.append({"gate": "seven_gene_annotation_records", "status": "PASS" if annotation["gene_id"].nunique() == 7 else "FAIL", "detail": annotation["gene_id"].nunique()})
    gates.append({"gate": "gene_symbols_resolved", "status": "PASS" if mapped == 7 else "REVIEW", "detail": f"{mapped}/7"})
    gates.append({"gate": "table_build_audit", "status": "PASS" if not (build_audit["status"] == "FAIL").any() else "FAIL", "detail": f"{int((build_audit['status'] == 'PASS').sum())}/{len(build_audit)} PASS"})

    main_pdf = sorted((res / "figures" / "main").glob("*.pdf"))
    main_png = sorted((res / "figures" / "main").glob("*.png"))
    supp_pdf = sorted((res / "figures" / "supplementary").glob("*.pdf"))
    supp_png = sorted((res / "figures" / "supplementary").glob("*.png"))
    gates.append({"gate": "five_main_figure_pairs", "status": "PASS" if len(main_pdf) == 5 and len(main_png) == 5 and all(valid_pdf(p) for p in main_pdf) else "FAIL", "detail": f"pdf={len(main_pdf)} png={len(main_png)}"})
    gates.append({"gate": "five_supplementary_figure_pairs", "status": "PASS" if len(supp_pdf) == 5 and len(supp_png) == 5 and all(valid_pdf(p) for p in supp_pdf) else "FAIL", "detail": f"pdf={len(supp_pdf)} png={len(supp_png)}"})
    png_ok = True
    png_detail: list[str] = []
    for path in main_png + supp_png:
        width, height = png_size(path)
        png_ok &= width >= 1500 and height >= 1200
        png_detail.append(f"{path.name}:{width}x{height}")
    gates.append({"gate": "figure_resolution", "status": "PASS" if png_ok else "FAIL", "detail": "; ".join(png_detail)})

    workbook_path = res / "Project1_Part1_v12_publication_evidence.xlsx"
    workbook = load_workbook(workbook_path, read_only=True, data_only=False) if workbook_path.is_file() else None
    required_sheets = {"Summary", "Candidate_ranking", "Evidence_matrix", "Representative_QTL", "QTL22_annotated", "Gene_annotation", "Build_audit", "ReadMe"}
    sheets = set(workbook.sheetnames) if workbook else set()
    gates.append({"gate": "workbook_required_sheets", "status": "PASS" if required_sheets.issubset(sheets) else "FAIL", "detail": f"{len(sheets)} sheets"})
    gates.append({"gate": "figure_legends_present", "status": "PASS" if (res / "Figure_Table_legends_v12.md").stat().st_size > 1000 else "FAIL", "detail": "Figure_Table_legends_v12.md"})

    source_qtl = args.v11_root / "results" / "qtl" / "QTL22_mechanism_ledger.tsv"
    gates.append({"gate": "v11_source_remains_present", "status": "PASS" if source_qtl.is_file() and len(pd.read_csv(source_qtl, sep="\t")) == 22 else "FAIL", "detail": str(source_qtl)})

    report = pd.DataFrame(gates)
    qc_dir = res / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    report.to_csv(qc_dir / "v12_validation.tsv", sep="\t", index=False)
    print(report.to_string(index=False))
    if (report["status"] == "FAIL").any():
        raise RuntimeError("v12 validation failed")
    print("V12_VALIDATION=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
