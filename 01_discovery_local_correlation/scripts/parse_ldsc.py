#!/usr/bin/env python3
"""Parse LDSC 3 log files and build LAVA's sampling-correlation matrix."""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd


PAIR_COLUMNS = [
    "p1", "p2", "rg", "se", "z", "p", "h2_obs", "h2_obs_se",
    "h2_int", "h2_int_se", "gcov_int", "gcov_int_se",
]
NUMERIC_PAIR_COLUMNS = PAIR_COLUMNS[2:]
NUMBER = r"(?:[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|NA|NaN|nan)"


def trait_from_path(value: str) -> str:
    name = Path(value).name
    return name.split(".ldsc.sumstats.gz")[0].split(".sumstats.gz")[0]


def as_float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def estimate_pair(lines: list[str], label: str) -> tuple[float, float]:
    pattern = re.compile(
        rf"^{re.escape(label)}:\s+({NUMBER})\s+\(({NUMBER})\)", re.IGNORECASE
    )
    for line in lines:
        match = pattern.search(line.strip())
        if match:
            return as_float(match.group(1)), as_float(match.group(2))
    return float("nan"), float("nan")


def parse_h2_log(log: Path, trait: str) -> dict[str, object]:
    lines = log.read_text(errors="replace").splitlines()
    h2, h2_se = estimate_pair(lines, "Total Observed scale h2")
    intercept, intercept_se = estimate_pair(lines, "Intercept")
    mean_chi2 = float("nan")
    for line in lines:
        match = re.search(rf"^Mean Chi\^2:\s+({NUMBER})", line.strip(), re.IGNORECASE)
        if match:
            mean_chi2 = as_float(match.group(1))
            break
    flags: list[str] = []
    if not math.isfinite(h2):
        flags.append("NONFINITE_H2")
    elif h2 <= 0:
        flags.append("NONPOSITIVE_H2")
    elif math.isfinite(h2_se) and h2_se > 0 and h2 / h2_se < 2:
        flags.append("WEAK_H2_Z_LT_2")
    if not math.isfinite(intercept):
        flags.append("NONFINITE_INTERCEPT")
    elif not 0.8 <= intercept <= 1.2:
        flags.append("INTERCEPT_OUTSIDE_0.8_1.2")
    return {
        "trait": trait,
        "h2_obs": h2,
        "h2_obs_se": h2_se,
        "h2_z": h2 / h2_se if math.isfinite(h2_se) and h2_se > 0 else float("nan"),
        "intercept": intercept,
        "intercept_se": intercept_se,
        "mean_chi2": mean_chi2,
        "qc_status": "PASS" if not flags else ";".join(flags),
        "source_file": str(log),
    }


def parse_rg_log(log: Path) -> dict[str, object]:
    lines = log.read_text(errors="replace").splitlines()
    record: dict[str, object] | None = None
    for index, line in enumerate(lines):
        header = line.split()
        if len(header) < 2 or header[0:2] != ["p1", "p2"] or "gcov_int" not in header:
            continue
        for candidate in lines[index + 1:]:
            values = candidate.split()
            if not values:
                continue
            if len(values) == len(header):
                record = dict(zip(header, values))
                break
        if record is not None:
            break
    if record is None:
        raise ValueError(f"No genetic-correlation summary table in {log}")

    for name in PAIR_COLUMNS:
        record.setdefault(name, float("nan"))
    for name in NUMERIC_PAIR_COLUMNS:
        record[name] = as_float(record[name])
    record["phen1"] = trait_from_path(str(record["p1"]))
    record["phen2"] = trait_from_path(str(record["p2"]))
    record["source_file"] = str(log)

    rg = as_float(record["rg"])
    se = as_float(record["se"])
    p_value = as_float(record["p"])
    if not all(math.isfinite(x) for x in (rg, se, p_value)):
        status = "UNINTERPRETABLE_H2_OR_NUMERIC"
    elif abs(rg) > 1:
        status = "RG_OUTSIDE_-1_1"
    else:
        status = "PASS"
    record["rg_interpretable"] = status == "PASS"
    record["qc_status"] = status
    return record


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ldsc-dir", required=True, type=Path)
    ap.add_argument("--traits", required=True, type=Path)
    ap.add_argument("--global-out", required=True, type=Path)
    ap.add_argument("--overlap-out", required=True, type=Path)
    args = ap.parse_args()

    trait_frame = pd.read_csv(args.traits, sep="\t")
    if "primary" in trait_frame:
        trait_frame = trait_frame[trait_frame["primary"].astype(str) == "1"]
    traits = trait_frame["trait"].tolist()

    h2_rows = []
    for trait in traits:
        log = args.ldsc_dir / "h2" / f"{trait}.log"
        if not log.exists():
            raise FileNotFoundError(f"Missing LDSC h2 log: {log}")
        h2_rows.append(parse_h2_log(log, trait))
    h2_qc = pd.DataFrame(h2_rows)

    rows = []
    errors = []
    for log in sorted((args.ldsc_dir / "rg").glob("*.log")):
        try:
            rows.append(parse_rg_log(log))
        except ValueError as exc:
            errors.append(str(exc))
    expected_pairs = len(traits) * (len(traits) - 1) // 2
    if len(rows) != expected_pairs:
        detail = "; ".join(errors[:5])
        raise RuntimeError(
            f"Parsed {len(rows)} LDSC rg logs; expected {expected_pairs}. {detail}"
        )

    global_rg = pd.DataFrame(rows)
    h2_status = h2_qc.set_index("trait")["qc_status"].to_dict()
    for index, row in global_rg.iterrows():
        flags = [] if row["qc_status"] == "PASS" else [str(row["qc_status"])]
        for trait in (row["phen1"], row["phen2"]):
            status = h2_status.get(trait, "MISSING_H2_QC")
            if status != "PASS":
                flags.append(f"{trait}_H2_QC_{status}")
        global_rg.loc[index, "qc_status"] = "PASS" if not flags else ";".join(flags)
        global_rg.loc[index, "rg_interpretable"] = not flags
    ordered = [
        "phen1", "phen2", "rg", "se", "z", "p", "rg_interpretable",
        "qc_status", "h2_obs", "h2_obs_se", "h2_int", "h2_int_se",
        "gcov_int", "gcov_int_se", "p1", "p2", "source_file",
    ]
    global_rg = global_rg[[x for x in ordered if x in global_rg.columns]]
    args.global_out.parent.mkdir(parents=True, exist_ok=True)
    global_rg.to_csv(args.global_out, sep="\t", index=False, na_rep="NA")
    h2_qc.to_csv(
        args.global_out.with_name("heritability_qc.tsv"),
        sep="\t", index=False, na_rep="NA",
    )

    # LDSC intercepts estimate correlated sampling error caused by overlapping
    # cohorts. They remain useful here even if rg is unavailable because a
    # trait's SNP-h2 estimate is non-positive.
    covariance = pd.DataFrame(np.eye(len(traits)), index=traits, columns=traits)
    h2_by_trait = h2_qc.set_index("trait")
    for trait in traits:
        value = as_float(h2_by_trait.loc[trait, "intercept"])
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"Invalid LDSC univariate intercept for {trait}: {value}")
        covariance.loc[trait, trait] = value
    for _, row in global_rg.iterrows():
        i, j = row["phen1"], row["phen2"]
        value = as_float(row["gcov_int"])
        if i in covariance.index and j in covariance.index and math.isfinite(value):
            covariance.loc[i, j] = covariance.loc[j, i] = value

    diag = np.sqrt(np.diag(covariance).astype(float))
    corr = covariance.values.astype(float) / np.outer(diag, diag)
    corr = np.clip(corr, -0.99, 0.99)
    np.fill_diagonal(corr, 1.0)
    eig_min_before = float(np.linalg.eigvalsh(corr).min())
    if eig_min_before < 1e-6:
        corr += np.eye(len(traits)) * (1e-6 - eig_min_before)
        corr = corr / np.sqrt(np.outer(np.diag(corr), np.diag(corr)))
    eig_min_after = float(np.linalg.eigvalsh(corr).min())
    out = pd.DataFrame(corr, index=traits, columns=traits)
    out.to_csv(args.overlap_out, sep="\t", index=True, float_format="%.6g")

    valid_rg = int(global_rg["rg_interpretable"].sum())
    print(
        f"Parsed {len(global_rg)}/{expected_pairs} global rg rows "
        f"({valid_rg} interpretable); wrote {len(traits)}x{len(traits)} "
        f"LAVA overlap matrix (minimum eigenvalue {eig_min_before:.3g} -> {eig_min_after:.3g})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
