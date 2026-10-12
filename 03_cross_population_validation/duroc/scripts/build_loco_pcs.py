#!/usr/bin/env python3
import argparse
from pathlib import Path
import h5py
import numpy as np
import pandas as pd


def standardize(x, maf_min=0.01, miss_max=0.05):
    x = np.asarray(x, dtype=np.float64)
    bad = ~np.isfinite(x) | (x < -1.1) | (x > 2.1)
    # Support {-1,0,1} genotype coding; values with many non-integers are retained as dosages.
    finite = x[~bad]
    if finite.size and finite.min() >= -1.01 and finite.max() <= 1.01 and finite.min() < -0.1:
        x = x + 1.0
        bad = ~np.isfinite(x) | (x < -0.1) | (x > 2.1)
    miss = bad.mean(axis=1)
    x[bad] = np.nan
    mu = np.nanmean(x, axis=1)
    x = np.where(np.isnan(x), mu[:, None], x)
    p = mu / 2.0
    keep = (miss <= miss_max) & (p >= maf_min) & (p <= 1 - maf_min) & (np.nanstd(x, axis=1) > 1e-8)
    x = x[keep]; mu = mu[keep]
    sd = x.std(axis=1, ddof=1)
    return ((x - mu[:, None]) / sd[:, None]).astype(np.float32), keep, p[keep], miss[keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--background-h5", required=True)
    ap.add_argument("--background-index", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--pcs", type=int, default=20)
    ap.add_argument("--block", type=int, default=1000)
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(args.background_index, sep="\t").sort_values("row_index").reset_index(drop=True)
    # Only chromosomes with a testable BF/LMD/LMP candidate are needed.
    # Chr13 contains P1L0229, but the public Duroc cohort has no FCR/RFI.
    target_chrs = ["1", "2", "7"]
    with h5py.File(args.background_h5, "r") as f:
        ds = f["Genotype"]; n = ds.shape[1]
        sample = [x.decode() if isinstance(x, bytes) else str(x) for x in f["sample"][:]]
        Ks = {c: np.zeros((n, n), dtype=np.float64) for c in target_chrs}
        counts = {c: 0 for c in target_chrs}
        qc_rows = []
        for lo in range(0, ds.shape[0], args.block):
            hi = min(ds.shape[0], lo + args.block)
            z, keep, maf, miss = standardize(ds[lo:hi, :])
            m = meta.iloc[lo:hi].loc[keep].reset_index(drop=True)
            qc_rows.append(pd.DataFrame({"snp": m.snp, "chr": m.chr, "maf": maf, "missing": miss}))
            for c in target_chrs:
                zz = z[m.chr.astype(str).to_numpy() != c]
                if len(zz):
                    Ks[c] += zz.T @ zz
                    counts[c] += len(zz)
        for c in target_chrs:
            if counts[c] < 1000:
                raise RuntimeError(f"Too few LOCO SNPs for chromosome {c}: {counts[c]}")
            K = Ks[c] / counts[c]
            K = (K + K.T) / 2
            np.save(out / f"loco_chr{c}_grm.npy", K.astype(np.float32))
            vals, vecs = np.linalg.eigh(K)
            order = np.argsort(vals)[::-1][:args.pcs]
            pcs = pd.DataFrame(vecs[:, order], columns=[f"PC{i+1}" for i in range(len(order))])
            pcs.insert(0, "IID", sample); pcs.insert(0, "FID", sample)
            pcs.to_csv(out / f"loco_chr{c}_pcs.tsv", sep="\t", index=False)
            pd.DataFrame({"component": np.arange(1, len(order)+1), "eigenvalue": vals[order]}).to_csv(
                out / f"loco_chr{c}_eigenvalues.tsv", sep="\t", index=False)
        pd.concat(qc_rows, ignore_index=True).to_csv(out / "background_variant_qc.tsv", sep="\t", index=False)
    print("LOCO_PCA_COMPLETE " + " ".join(f"chr{c}={counts[c]}" for c in target_chrs))


if __name__ == "__main__":
    main()
