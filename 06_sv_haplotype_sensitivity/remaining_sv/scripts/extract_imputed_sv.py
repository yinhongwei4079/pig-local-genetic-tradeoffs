#!/usr/bin/env python3
from __future__ import annotations
import argparse
import gzip
from pathlib import Path
import numpy as np
import pandas as pd


def dosage(cell, fmt):
    fields = cell.split(":")
    if "DS" in fmt:
        v = fields[fmt.index("DS")]
        if v not in {"", "."}:
            return float(v)
    if "GT" in fmt:
        gt = fields[fmt.index("GT")]
        if "." not in gt:
            return float(sum(int(x) for x in gt.replace("|", "/").split("/")))
    return np.nan


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--vcf", type=Path, required=True)
    p.add_argument("--sv-id", required=True)
    p.add_argument("--out-dosage", type=Path, required=True)
    p.add_argument("--out-qc", type=Path, required=True)
    a = p.parse_args()
    samples, found, info, vals = [], False, {}, []
    opener = gzip.open if a.vcf.suffix == ".gz" else open
    with opener(a.vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            elif line.startswith("#"):
                continue
            else:
                z = line.rstrip().split("\t")
                if z[2] != a.sv_id:
                    continue
                if found:
                    raise RuntimeError(f"Duplicate imputed SV ID: {a.sv_id}")
                found = True
                info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in z[7].split(";") if x)
                fmt = z[8].split(":")
                vals = [dosage(x, fmt) for x in z[9:]]
    a.out_dosage.parent.mkdir(parents=True, exist_ok=True)
    if not found:
        pd.DataFrame(columns=["IID", "sv_dosage"]).to_csv(a.out_dosage, sep="\t", index=False)
        qc = {"sv_id": a.sv_id, "status": "NOT_FOUND", "n": 0, "maf": np.nan,
              "carriers": 0, "beagle_dr2": np.nan, "association_allowed": False}
    else:
        x = np.asarray(vals, float)
        pd.DataFrame({"IID": samples, "sv_dosage": x}).to_csv(a.out_dosage, sep="\t", index=False)
        called = np.isfinite(x)
        af = float(np.nanmean(x) / 2)
        maf = min(af, 1-af)
        dr2 = pd.to_numeric(info.get("DR2", np.nan), errors="coerce")
        allowed = bool(called.sum() >= 1000 and maf >= 0.01 and np.isfinite(dr2) and dr2 >= 0.8)
        qc = {"sv_id": a.sv_id, "status": "PASS" if allowed else "NOT_TESTABLE_QC",
              "n": int(called.sum()), "maf": maf, "carriers": int(np.sum(x[called] > 0)),
              "beagle_dr2": dr2, "association_allowed": allowed}
    pd.DataFrame([qc]).to_csv(a.out_qc, sep="\t", index=False)
    print(pd.DataFrame([qc]).to_string(index=False))
    print(f"DUROC_IMPUTED_SV_EXTRACTION={a.out_dosage}")


if __name__ == "__main__":
    main()

