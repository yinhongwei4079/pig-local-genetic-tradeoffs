#!/usr/bin/env python3
"""Build the v12 publication evidence workbook from frozen, typed TSV tables."""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.worksheet.table import Table, TableStyleInfo


BLUE = "17365D"
LIGHT_BLUE = "D9EAF7"
MID_BLUE = "5B9BD5"
LIGHT_GREY = "F2F2F2"
GREEN = "D9EAD3"
YELLOW = "FFF2CC"
ORANGE = "FCE5CD"
THIN = Side(style="thin", color="D9E1F2")


def clean(value):
    if pd.isna(value):
        return None
    if isinstance(value, np.generic):
        return value.item()
    return value


def natural(text: str):
    return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", text)]


def safe_sheet_name(raw: str, used: set[str]) -> str:
    name = re.sub(r"[\\/*?:\[\]]", "_", raw)[:31]
    base = name
    suffix = 1
    while name in used:
        suffix += 1
        name = (base[: 30 - len(str(suffix))] + f"_{suffix}")[:31]
    used.add(name)
    return name


def format_table_sheet(ws, frame: pd.DataFrame, table_name: str) -> None:
    ws.sheet_view.showGridLines = False
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    ws.row_dimensions[1].height = 32
    for cell in ws[1]:
        cell.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor=BLUE)
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for column in ws.columns:
        letter = column[0].column_letter
        values = [str(cell.value) if cell.value is not None else "" for cell in column[:300]]
        ws.column_dimensions[letter].width = min(max(10, max(map(len, values), default=8) + 2), 38)
        for cell in column[1:]:
            cell.font = Font(name="Arial", size=10, color="222222")
            cell.alignment = Alignment(vertical="top", wrap_text=False)
            cell.border = Border(bottom=THIN)
    if ws.max_row > 1 and ws.max_column > 0:
        table = Table(displayName=table_name, ref=ws.dimensions)
        table.tableStyleInfo = TableStyleInfo(
            name="TableStyleMedium2",
            showFirstColumn=False,
            showLastColumn=False,
            showRowStripes=True,
            showColumnStripes=False,
        )
        ws.add_table(table)
    for index, column_name in enumerate(frame.columns, 1):
        lower = column_name.lower()
        if any(token in lower for token in ["pp_h", "_h4", "rho", "jaccard", "prob", "pip"]):
            for cell in ws.iter_cols(min_col=index, max_col=index, min_row=2, max_row=ws.max_row):
                for value_cell in cell:
                    value_cell.number_format = "0.000"
        elif lower.endswith("_q") or lower.endswith("_p") or "min_p" in lower:
            for cell in ws.iter_cols(min_col=index, max_col=index, min_row=2, max_row=ws.max_row):
                for value_cell in cell:
                    value_cell.number_format = "0.00E+00"


def add_frame(wb: Workbook, used: set[str], sheet_name: str, frame: pd.DataFrame, table_index: int):
    ws = wb.create_sheet(safe_sheet_name(sheet_name, used))
    ws.append(list(frame.columns))
    for row in frame.itertuples(index=False, name=None):
        ws.append([clean(value) for value in row])
    format_table_sheet(ws, frame, f"V12Table{table_index}")
    return ws


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--table-dir", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    required = {
        "Candidate_ranking": "Table1_v12_candidate_ranking.tsv",
        "Evidence_matrix": "ST_V12_03_categorical_evidence_matrix.tsv",
        "Representative_QTL": "ST_V12_04_representative_QTL.tsv",
        "QTL22_annotated": "ST_V12_05_QTL22_annotated.tsv",
        "Gene_priority": "ST_V12_06_QTL_gene_priority_annotated.tsv",
        "LAVA_windows": "ST_V12_01_LAVA_window_sensitivity.tsv",
        "Component_alignment": "ST_V12_02_component_alignment_publication.tsv",
        "PigBiobank": "ST_V12_07_PigBiobank_candidate_pair_only.tsv",
        "Gene_annotation": "ST_V12_08_gene_annotation_audit.tsv",
        "Duroc_components": "ST_V12_09_all_Duroc_components.tsv",
        "Claim_boundaries": "ST_V12_13_claim_boundaries.tsv",
        "Build_audit": "ST_V12_14_build_audit.tsv",
    }
    for filename in required.values():
        if not (args.table_dir / filename).is_file():
            raise FileNotFoundError(args.table_dir / filename)

    data = {name: pd.read_csv(args.table_dir / filename, sep="\t") for name, filename in required.items()}
    wb = Workbook()
    wb.remove(wb.active)
    used: set[str] = set()

    summary = wb.create_sheet(safe_sheet_name("Summary", used))
    summary.sheet_view.showGridLines = False
    summary["A2"] = "Project 1 Part 1 - v12 publication evidence"
    summary["A2"].font = Font(name="Arial", size=16, bold=True, color=BLUE)
    summary["A3"] = "Frozen v11 statistics with project-matched gene annotation and revised categorical evidence presentation"
    summary["A3"].font = Font(name="Arial", size=10, italic=True, color="666666")
    summary["A5"] = "Candidate"
    summary["B5"] = "Article role"
    summary["C5"] = "Interpretation"
    summary["D5"] = "Local rho"
    summary["E5"] = "Cross-LD interpretation"
    for cell in summary[5]:
        cell.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor=BLUE)
        cell.alignment = Alignment(horizontal="center", vertical="center")
    rank = data["Candidate_ranking"].sort_values("candidate_rank")
    for row_index, row in enumerate(rank.itertuples(index=False), 6):
        summary.cell(row_index, 1, row.locus)
        summary.cell(row_index, 2, row.article_role_v12)
        summary.cell(row_index, 3, row.short_interpretation)
        summary.cell(row_index, 4, float(row.local_rho)).number_format = "0.000"
        summary.cell(row_index, 5, row.cross_ld_interpretation)
    note_row = 13
    summary.cell(note_row, 1, "Interpretation boundaries")
    summary.cell(note_row, 1).font = Font(name="Arial", size=11, bold=True, color=BLUE)
    notes = [
        "Candidate rank is an editorial evidence priority, not a quantitative composite score.",
        "Evidence categories are defined within each evidence domain; they are not placed on a shared continuous scale.",
        "Region-max H4 and component-aligned cross-LD support are different quantities.",
        "No locus proves the same causal variant across both LD references.",
        "The complete 22-mechanism QTL ledger remains available; the main-figure subset follows a deterministic rule.",
    ]
    for offset, note in enumerate(notes, 1):
        summary.cell(note_row + offset, 1, note)
        summary.merge_cells(start_row=note_row + offset, start_column=1, end_row=note_row + offset, end_column=5)
        summary.cell(note_row + offset, 1).font = Font(name="Arial", size=10, color="333333")
    summary.column_dimensions["A"].width = 16
    summary.column_dimensions["B"].width = 30
    summary.column_dimensions["C"].width = 52
    summary.column_dimensions["D"].width = 14
    summary.column_dimensions["E"].width = 38
    summary.freeze_panes = "A6"

    for index, (sheet_name, frame) in enumerate(data.items(), 1):
        ws = add_frame(wb, used, sheet_name, frame, index)
        if sheet_name == "Evidence_matrix":
            support_col = list(frame.columns).index("support_level") + 1
            fills = {"Strong": GREEN, "Moderate": LIGHT_BLUE, "Limited": YELLOW, "Absent": LIGHT_GREY}
            for row_number in range(2, ws.max_row + 1):
                level = ws.cell(row_number, support_col).value
                if level in fills:
                    ws.cell(row_number, support_col).fill = PatternFill("solid", fgColor=fills[level])
                    ws.cell(row_number, support_col).font = Font(name="Arial", size=10, bold=True, color="222222")
        if sheet_name in {"Gene_annotation", "Build_audit"}:
            status_name = "annotation_status" if sheet_name == "Gene_annotation" else "status"
            status_col = list(frame.columns).index(status_name) + 1
            for row_number in range(2, ws.max_row + 1):
                status = str(ws.cell(row_number, status_col).value)
                fill = GREEN if status in {"mapped", "PASS"} else ORANGE
                ws.cell(row_number, status_col).fill = PatternFill("solid", fgColor=fill)

    readme = wb.create_sheet(safe_sheet_name("ReadMe", used))
    readme.sheet_view.showGridLines = False
    rows = [
        ("Workbook", "Project 1 Part 1 v12 publication evidence"),
        ("Source", "Frozen Project 1 Part 1 v11 outputs; v12 does not recompute LAVA, fine-mapping, colocalization, or QTL screens."),
        ("Genome build", "Sscrofa11.1"),
        ("Gene annotation", "Sus_scrofa.Sscrofa11.1.100.gtf.gz from the uploaded project reference directory; see Gene_annotation for SHA256 and mapping status."),
        ("Evidence matrix", "Strong, Moderate, Limited, and Absent are domain-specific categories. They must not be treated as a numerical score."),
        ("Representative QTL", "Includes every high-evidence mechanism plus the highest-H4 additional moderate mechanism per locus whose gene is not already represented by a high mechanism."),
        ("Missing values", "Blank means unavailable or not estimable. It does not mean zero."),
        ("F2", "No valid positive F2 support was observed; v12 does not manufacture or display positive F2 evidence."),
    ]
    for row in rows:
        readme.append(row)
    readme.column_dimensions["A"].width = 24
    readme.column_dimensions["B"].width = 112
    for row_number in range(1, readme.max_row + 1):
        readme.cell(row_number, 1).font = Font(name="Arial", size=10, bold=True, color=BLUE)
        readme.cell(row_number, 2).font = Font(name="Arial", size=10, color="222222")
        readme.cell(row_number, 2).alignment = Alignment(wrap_text=True, vertical="top")
        readme.row_dimensions[row_number].height = 32

    args.out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(args.out)

    check = load_workbook(args.out, read_only=True, data_only=False)
    expected_sheets = {"Summary", "Candidate_ranking", "Evidence_matrix", "QTL22_annotated", "Gene_annotation", "Build_audit", "ReadMe"}
    if not expected_sheets.issubset(set(check.sheetnames)):
        raise RuntimeError(f"Workbook is missing sheets: {sorted(expected_sheets - set(check.sheetnames))}")
    if check["Candidate_ranking"].max_row != 6:
        raise RuntimeError("Candidate_ranking must contain five candidates plus the header")
    if check["QTL22_annotated"].max_row != 23:
        raise RuntimeError("QTL22_annotated must contain 22 mechanisms plus the header")
    print(f"V12_WORKBOOK={args.out}")
    print(f"V12_WORKBOOK_SHEETS={len(check.sheetnames)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
