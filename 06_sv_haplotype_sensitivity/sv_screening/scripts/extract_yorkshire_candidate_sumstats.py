#!/usr/bin/env python3
"""Stream Yorkshire GWAS files from the official ZIP and retain the five candidate intervals."""
from __future__ import annotations
import argparse
import gzip
import io
import json
import re
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

TRAITS = ("BF100", "LMA100", "D100", "LTN", "RTN", "TTN")
N_DEFAULT = {"BF100": 16673, "LMA100": 15852, "D100": 16732, "LTN": 13726, "RTN": 13726, "TTN": 13726}


def norm(value: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(value).upper())


def pick(cols, names, contains=()):
    lookup = {norm(c): c for c in cols}
    for name in names:
        if norm(name) in lookup:
            return lookup[norm(name)]
    for c in cols:
        nc = norm(c)
        if any(norm(x) in nc for x in contains):
            return c
    return None


def trait_from_name(name: str) -> str | None:
    u = name.upper()
    for trait in TRAITS:
        if re.search(rf"(^|[^A-Z0-9]){re.escape(trait)}([^A-Z0-9]|$)", u):
            return trait
    return None


def open_member(zf, info):
    raw = zf.open(info)
    return gzip.GzipFile(fileobj=raw) if info.filename.lower().endswith(".gz") else raw


def standardise(chunk: pd.DataFrame, trait: str, intervals: pd.DataFrame) -> pd.DataFrame:
    cols = list(chunk.columns)
    chrom = pick(cols, ["CHR", "CHROM", "#CHROM", "chromosome"])
    pos = pick(cols, ["BP", "POS", "POSITION", "base_pair_location"])
    pcol = pick(cols, [f"{trait}_PVAL", "P", "PVALUE", "P_VALUE", "P_BOLT_LMM_INF"], contains=("PVALUE", "PVAL"))
    if not chrom or not pos or not pcol:
        raise ValueError(f"required columns absent: CHR={chrom}, POS={pos}, P={pcol}; columns={cols}")
    x = pd.DataFrame()
    x["CHR"] = pd.to_numeric(chunk[chrom].astype(str).str.replace("chr", "", case=False, regex=False), errors="coerce")
    x["POS"] = pd.to_numeric(chunk[pos], errors="coerce")
    keep = np.zeros(len(x), dtype=bool)
    for row in intervals.itertuples():
        keep |= (x.CHR.to_numpy() == row.chr) & (x.POS.to_numpy() >= row.start) & (x.POS.to_numpy() <= row.stop)
    if not keep.any():
        return pd.DataFrame()
    chunk = chunk.loc[keep].reset_index(drop=True)
    x = x.loc[keep].reset_index(drop=True)
    a1 = pick(cols, ["A1", "ALT", "EA", "EFFECT_ALLELE", "ALLELE1"])
    a2 = pick(cols, ["A2", "REF", "NEA", "OTHER_ALLELE", "ALLELE0"])
    sid = pick(cols, ["SNP", "ID", "MARKERNAME", "variant_id", "rsid"])
    beta = pick(cols, [f"{trait}_BETA", "BETA", "EFFECT", "ESTIMATE"], contains=("BETA",))
    se = pick(cols, [f"{trait}_SE", "SE", "STDERR", "STANDARD_ERROR"])
    zcol = pick(cols, ["Z", "ZSCORE", "Z_STAT"])
    orcol = pick(cols, ["OR", "ODDSRATIO"])
    ncol = pick(cols, ["N", "OBS_CT", "TOTALN", "NMISS"])
    eaf = pick(cols, ["EAF", "A1FREQ", "AF", "ALT_FREQS", "MAF"])
    x["A1"] = chunk[a1].astype(str).str.upper() if a1 else "NA"
    x["A2"] = chunk[a2].astype(str).str.upper() if a2 else "NA"
    if sid:
        x["SNP"] = chunk[sid].astype(str)
    else:
        x["SNP"] = x.CHR.astype("Int64").astype(str) + "_" + x.POS.astype("Int64").astype(str) + "_" + x.A1 + "_" + x.A2
    if beta:
        x["BETA"] = pd.to_numeric(chunk[beta], errors="coerce")
        effect_source = "BETA"
    elif orcol:
        x["BETA"] = np.log(pd.to_numeric(chunk[orcol], errors="coerce"))
        effect_source = "LOG_OR"
    elif zcol:
        x["BETA"] = pd.to_numeric(chunk[zcol], errors="coerce")
        effect_source = "Z_AS_DIRECTION"
    else:
        x["BETA"] = np.nan
        effect_source = "MISSING"
    x["SE"] = pd.to_numeric(chunk[se], errors="coerce") if se else np.nan
    x["P"] = pd.to_numeric(chunk[pcol], errors="coerce")
    x["N"] = pd.to_numeric(chunk[ncol], errors="coerce") if ncol else N_DEFAULT[trait]
    x["EAF"] = pd.to_numeric(chunk[eaf], errors="coerce") if eaf else np.nan
    x["TRAIT"] = trait
    x["EFFECT_SOURCE"] = effect_source
    x["KEY"] = x.CHR.astype("Int64").astype(str) + ":" + x.POS.astype("Int64").astype(str)
    return x[(x.P > 0) & (x.P <= 1) & x.CHR.notna() & x.POS.notna()].copy()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--loci", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--qc", type=Path, required=True)
    ap.add_argument("--traits", default="BF100,LMA100,D100")
    args = ap.parse_args()
    loci = pd.read_csv(args.loci, sep="\t")
    intervals = loci[["chr", "start", "stop"]].drop_duplicates()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    qc = []
    written = {t: False for t in TRAITS}
    wanted = {x.strip().upper() for x in args.traits.split(",") if x.strip()}
    with zipfile.ZipFile(args.archive) as zf:
        for info in zf.infolist():
            trait = trait_from_name(info.filename)
            if not trait or trait not in wanted or info.is_dir() or info.filename.lower().endswith((".pdf", ".png", ".jpg", ".jpeg")):
                continue
            try:
                with open_member(zf, info) as stream:
                    header = stream.readline().decode("utf-8", errors="replace")
                sep = "\t" if "\t" in header else "," if "," in header else r"\s+"
                rows_in = rows_out = 0
                with open_member(zf, info) as stream:
                    for chunk in pd.read_csv(stream, sep=sep, engine="python" if sep == r"\s+" else "c", chunksize=300000, low_memory=False):
                        rows_in += len(chunk)
                        out = standardise(chunk, trait, intervals)
                        rows_out += len(out)
                        if len(out):
                            path = args.out_dir / f"{trait}.candidate_sumstats.tsv.gz"
                            out.to_csv(path, sep="\t", index=False, compression="gzip", mode="at", header=not written[trait])
                            written[trait] = True
                qc.append({"member": info.filename, "trait": trait, "status": "PASS", "rows_in": rows_in, "candidate_rows": rows_out, "detail": ""})
            except Exception as exc:
                qc.append({"member": info.filename, "trait": trait, "status": "SKIP", "rows_in": 0, "candidate_rows": 0, "detail": str(exc)[:1000]})
    q = pd.DataFrame(qc)
    args.qc.parent.mkdir(parents=True, exist_ok=True)
    q.to_csv(args.qc, sep="\t", index=False)
    for trait in ("BF100", "LMA100"):
        if not written[trait]:
            raise RuntimeError(f"No usable {trait} summary-statistics file was found; inspect {args.qc}")
    print(f"YORKSHIRE_CANDIDATE_EXTRACTION_COMPLETE={args.out_dir}")


if __name__ == "__main__":
    main()
