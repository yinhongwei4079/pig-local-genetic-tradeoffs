#!/usr/bin/env python3
from __future__ import annotations
import argparse
import gzip
from pathlib import Path
import numpy as np
import pandas as pd


def open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def dosage(gt: str) -> float:
    if not gt or "." in gt:
        return np.nan
    alleles = gt.replace("|", "/").split("/")
    try:
        return float(sum(int(x) for x in alleles))
    except ValueError:
        return np.nan


def load_vcf(path: Path, prefer_ds: bool) -> tuple[list[str], dict]:
    samples, variants = [], {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            elif line.startswith("#"):
                continue
            else:
                f = line.rstrip().split("\t")
                key = f[2] if f[2] != "." else f"{f[0]}:{f[1]}:{f[3]}:{f[4]}"
                fmt = f[8].split(":")
                gt_i = fmt.index("GT") if "GT" in fmt else None
                ds_i = fmt.index("DS") if "DS" in fmt else None
                vals = []
                for cell in f[9:]:
                    item = cell.split(":")
                    if prefer_ds and ds_i is not None and ds_i < len(item) and item[ds_i] not in {".", ""}:
                        try: vals.append(float(item[ds_i]))
                        except ValueError: vals.append(np.nan)
                    elif gt_i is not None and gt_i < len(item):
                        vals.append(dosage(item[gt_i]))
                    else:
                        vals.append(np.nan)
                info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";") if x)
                variants[key] = (f[0], int(f[1]), f[3], f[4], np.asarray(vals, float), info)
    return samples, variants


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--imputed", type=Path, required=True)
    p.add_argument("--locus", required=True)
    p.add_argument("--fold", required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    ts, truth = load_vcf(a.truth, False)
    ps, pred = load_vcf(a.imputed, True)
    if not truth:
        raise RuntimeError(f"no observed candidate SV records in {a.truth}")
    common_samples = sorted(set(ts) & set(ps))
    if not common_samples:
        raise RuntimeError("truth and imputed VCFs have no common samples")
    ti = [ts.index(x) for x in common_samples]; pi = [ps.index(x) for x in common_samples]
    rows = []
    for vid in sorted(truth):
        chrom, pos, ref, alt, y0, _ = truth[vid]
        present = vid in pred
        if present:
            _, _, _, _, y1, info = pred[vid]
            y, x = y0[ti], y1[pi]
            ok = np.isfinite(y) & np.isfinite(x)
            y, x = y[ok], x[ok]
        else:
            y = y0[ti]
            y = y[np.isfinite(y)]
            x = np.full(len(y), np.nan)
            info = {}
        if not present or len(y) < 10 or np.var(y) == 0 or np.var(x) == 0:
            r2 = np.nan
        else:
            r2 = float(np.corrcoef(y, x)[0, 1] ** 2)
        gt_pred = np.rint(x)
        rows.append({
            "locus": a.locus, "fold": a.fold, "sv_id": vid, "chr": chrom, "pos": pos, "ref": ref, "alt": alt,
            "present_in_imputed": present,
            "n": len(y), "truth_maf": np.nan if len(y) == 0 else min(y.mean()/2, 1-y.mean()/2),
            "truth_carriers": int((y > 0).sum()), "imputation_r2": r2,
            "rmse": np.nan if not present or len(y) == 0 else float(np.sqrt(np.mean((x-y)**2))),
            "gt_concordance": np.nan if not present or len(y) == 0 else float(np.mean(gt_pred == y)),
            "nonref_concordance": np.nan if not present or not np.any(y > 0) else float(np.mean(gt_pred[y > 0] == y[y > 0])),
            "beagle_dr2": pd.to_numeric(info.get("DR2", np.nan), errors="coerce"),
        })
    a.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    print(f"SV_IMPUTATION_EVALUATION={a.out} variants={len(rows)} present={sum(x['present_in_imputed'] for x in rows)} samples={len(common_samples)}")


if __name__ == "__main__":
    main()
