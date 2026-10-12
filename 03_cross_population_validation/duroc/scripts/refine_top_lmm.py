#!/usr/bin/env python3
import argparse
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import t as tdist


def fit_null(y, X, K):
    s, U = np.linalg.eigh((K + K.T) / 2)
    s = np.maximum(s, 0); yt = U.T @ y; Xt = U.T @ X
    n, p = X.shape
    def objective(log_delta):
        w = 1.0 / (s + np.exp(log_delta))
        xtwx = Xt.T @ (w[:, None] * Xt)
        inv = np.linalg.pinv(xtwx)
        beta = inv @ (Xt.T @ (w * yt))
        r = yt - Xt @ beta
        rss = float(np.sum(w * r * r))
        sign, ld_x = np.linalg.slogdet(xtwx)
        if sign <= 0 or rss <= 0: return np.inf
        return 0.5 * (np.sum(np.log(s + np.exp(log_delta))) + ld_x + (n-p)*np.log(rss/(n-p)))
    opt = minimize_scalar(objective, bounds=(-12, 12), method="bounded", options={"xatol": 1e-5})
    delta = float(np.exp(opt.x)); w = 1.0 / (s + delta)
    inv = np.linalg.pinv(Xt.T @ (w[:, None] * Xt))
    b = inv @ (Xt.T @ (w * yt)); r = yt - Xt @ b
    sigma2 = float(np.sum(w * r * r) / (n-p))
    return U, s, w, Xt, yt, r, sigma2, delta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-h5", required=True)
    ap.add_argument("--candidate-index", required=True)
    ap.add_argument("--associations", required=True)
    ap.add_argument("--phenotypes", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--pc-dir", required=True)
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    meta = pd.read_csv(args.candidate_index, sep="\t").sort_values("row_index").reset_index(drop=True)
    meta["h5_index"] = np.arange(len(meta), dtype=np.int64)
    asc = pd.read_csv(args.associations, sep="\t")
    asc = asc[asc.scale == "raw"]
    phe = pd.read_csv(args.phenotypes, sep="\t")
    loci = pd.read_csv(args.loci, sep="\t", dtype={"chr": str}, keep_default_na=False)
    rows = []
    null_cache = {}
    with h5py.File(args.candidate_h5, "r") as f:
        ds = f["Genotype"]
        for lr in loci.to_dict("records"):
            if lr["duroc_trait1"] == "NA": continue
            chrom = str(lr["chr"])
            pcs = pd.read_csv(Path(args.pc_dir) / f"loco_chr{chrom}_pcs.tsv", sep="\t")
            pcs = phe[["IID"]].merge(pcs, on="IID", validate="one_to_one")
            X = np.column_stack([np.ones(len(phe)), pcs[[f"PC{i+1}" for i in range(10)]].to_numpy()])
            K = np.load(Path(args.pc_dir) / f"loco_chr{chrom}_grm.npy")
            locus_assoc = asc[asc.locus == lr["locus"]]
            a1 = locus_assoc[locus_assoc.trait == lr["duroc_trait1"]][["snp", "p"]]
            a2 = locus_assoc[locus_assoc.trait == lr["duroc_trait2"]][["snp", "p"]]
            joint = a1.merge(a2, on="snp", suffixes=("1", "2"))
            joint_score = -np.log10(np.maximum(joint.p1, 1e-300)) - np.log10(np.maximum(joint.p2, 1e-300))
            shared_best = str(joint.iloc[int(np.argmax(joint_score))].snp)
            for trait in [lr["duroc_trait1"], lr["duroc_trait2"]]:
                a = asc[(asc.locus == lr["locus"]) & (asc.trait == trait)].nsmallest(args.top, "p")
                if shared_best not in set(a.snp.astype(str)):
                    a = pd.concat([a, asc[(asc.locus == lr["locus"]) &
                                         (asc.trait == trait) & (asc.snp.astype(str) == shared_best)]],
                                  ignore_index=True)
                a = a.drop_duplicates("snp")
                m = a[["snp"]].merge(meta, on="snp", how="left", validate="one_to_one")
                if m.h5_index.isna().any():
                    raise RuntimeError(f"Candidate HDF5 lookup failed for {lr['locus']} {trait}")
                h5_index = m.h5_index.astype(int).to_numpy()
                if len(np.unique(h5_index)) != len(h5_index):
                    raise RuntimeError(f"Duplicate candidate HDF5 rows for {lr['locus']} {trait}")
                # h5py requires fancy indices to be strictly increasing.  The
                # association table is intentionally ordered by P value, so read
                # in HDF5-row order and then restore the original variant order.
                read_order = np.argsort(h5_index)
                restore_order = np.empty_like(read_order)
                restore_order[read_order] = np.arange(len(read_order))
                G_sorted = np.asarray(ds[h5_index[read_order], :], dtype=float)
                G = G_sorted[restore_order, :]
                bad = ~np.isfinite(G) | (G < -1.1) | (G > 2.1)
                if np.nanmin(np.where(bad, np.nan, G)) < -0.1: G += 1
                G[bad] = np.nan; mu = np.nanmean(G, axis=1); G = np.where(np.isnan(G), mu[:,None], G)
                y = phe[trait].to_numpy(float)
                key = (chrom, trait)
                if key not in null_cache:
                    null_cache[key] = fit_null(y, X, K)
                U, s, w, Xt, yt, r, sigma2, delta = null_cache[key]
                for k, (_, vr) in enumerate(m.iterrows()):
                    gt = U.T @ G[k]
                    bx = np.linalg.pinv(Xt.T @ (w[:,None] * Xt)) @ (Xt.T @ (w * gt))
                    gr = gt - Xt @ bx
                    den = float(np.sum(w * gr * gr))
                    beta = float(np.sum(w * gr * r) / den)
                    se = float(np.sqrt(sigma2 / den)); stat = beta / se
                    pval = float(2 * tdist.sf(abs(stat), len(y) - X.shape[1] - 1))
                    rows.append({"locus": lr["locus"], "chr": chrom, "trait": trait,
                                 "snp": vr.snp, "pos": vr.pos, "bim_a1": vr.a1, "bim_a2": vr.a2,
                                 "dosage_effect_allele": "publisher_H5_dosage_allele",
                                 "is_shared_bivariate_best": str(vr.snp) == shared_best,
                                 "beta_lmm": beta, "se_lmm": se, "stat_lmm": stat,
                                 "p_lmm": pval, "delta": delta, "n": len(y)})
    out = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(f"LMM_REFINEMENT_COMPLETE rows={len(out)}")


if __name__ == "__main__":
    main()
