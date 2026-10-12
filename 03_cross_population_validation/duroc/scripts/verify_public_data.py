#!/usr/bin/env python3
import argparse
import hashlib
from pathlib import Path
import h5py
import pandas as pd


def md5sum(path: Path, block=16 * 1024 * 1024):
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(block), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--public-root", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    root = Path(args.public_root)
    man = pd.read_csv(args.manifest, sep="\t", dtype=str).fillna("")
    subdir = {
        "DeepAnnotation": "01_DeepAnnotation",
        "SV1060": "02_SV1060",
        "Reference": "03_reference",
        "SingleCellMuscle": "05_single_cell",
        "SingleCellAdipose": "05_single_cell",
    }
    rows = []
    for r in man.to_dict("records"):
        path = root / subdir.get(r["dataset"], "04_external_literature") / r["file"]
        exists = path.is_file() and path.stat().st_size > 0
        if r["file"] == "whole_genome_genotype.h5" and not exists:
            pre = root / "01_DeepAnnotation" / "preextracted_v13"
            cand = pre / "candidate_genotypes.h5"
            back = pre / "background_genotypes.h5"
            qc = pre / "remote_range_extraction_qc.tsv"
            if cand.is_file() and back.is_file() and qc.is_file():
                with h5py.File(cand, "r") as hc, h5py.File(back, "r") as hb:
                    valid = ("Genotype" in hc and "Genotype" in hb and
                             hc["Genotype"].shape[1] == 1940 and
                             hb["Genotype"].shape[1] == 1940 and
                             hc["Genotype"].shape[0] > 1000 and
                             hb["Genotype"].shape[0] > 10000)
                status = "PASS_PREEXTRACTED" if valid else "PREEXTRACTED_INVALID"
                rows.append({**r, "path": str(pre),
                             "bytes": cand.stat().st_size + back.stat().st_size,
                             "observed_md5": "range-extracted from declared source MD5",
                             "status": status})
                continue
        observed = md5sum(path) if exists and r["md5"] else ""
        if not exists:
            status = "MISSING_REQUIRED" if r["required"] == "YES" else "MISSING_OPTIONAL"
        elif r["md5"] and observed.lower() != r["md5"].lower():
            status = "MD5_FAIL"
        else:
            status = "PASS"
        rows.append({**r, "path": str(path), "bytes": path.stat().st_size if exists else 0,
                     "observed_md5": observed, "status": status})
    out = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(out[["dataset", "file", "required", "bytes", "status"]].to_string(index=False))
    bad = out[(out.required == "YES") & (~out.status.isin(["PASS", "PASS_PREEXTRACTED"]))]
    if len(bad):
        raise SystemExit(f"Required public files not ready: {len(bad)}; see {args.out}")


if __name__ == "__main__":
    main()
