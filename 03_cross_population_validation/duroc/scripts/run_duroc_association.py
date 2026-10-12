#!/usr/bin/env python3
import argparse
import gzip
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata, t as tdist


def norm_genotypes(x):
    x = np.asarray(x, dtype=np.float64)
    bad = ~np.isfinite(x) | (x < -1.1) | (x > 2.1)
    finite = x[~bad]
    shifted = False
    if finite.size and finite.min() >= -1.01 and finite.max() <= 1.01 and finite.min() < -0.1:
        x += 1.0; shifted = True
        bad = ~np.isfinite(x) | (x < -0.1) | (x > 2.1)
    miss = bad.mean(axis=1); x[bad] = np.nan
    mu = np.nanmean(x, axis=1)
    x = np.where(np.isnan(x), mu[:, None], x)
    p = mu / 2
    keep = (miss <= 0.05) & (p >= 0.01) & (p <= 0.99) & (x.std(axis=1) > 1e-8)
    return x[keep], keep, p[keep], miss[keep], shifted


def invnorm(y):
    r = rankdata(y, method="average")
    from scipy.stats import norm
    return norm.ppf((r - 0.5) / len(r))


def scan_ols(G, y, cov):
    # samples x covariates, variants x samples
    q, _ = np.linalg.qr(cov, mode="reduced")
    yr = y - q @ (q.T @ y)
    Gr = G - (G @ q) @ q.T
    den = np.sum(Gr * Gr, axis=1)
    beta = (Gr @ yr) / den
    resid_ss = np.sum(yr * yr) - beta * beta * den
    df = len(y) - cov.shape[1] - 1
    sigma2 = np.maximum(resid_ss / df, np.finfo(float).tiny)
    se = np.sqrt(sigma2 / den)
    stat = beta / se
    p = 2 * tdist.sf(np.abs(stat), df)
    return beta, se, stat, p, df


def bh(p):
    p = np.asarray(p); n = len(p); order = np.argsort(p)
    q = np.empty(n); q[order] = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-h5", required=True)
    ap.add_argument("--candidate-index", required=True)
    ap.add_argument("--phenotypes", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--pc-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--n-pcs", type=int, default=10)
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(args.candidate_index, sep="\t").sort_values("row_index").reset_index(drop=True)
    phe = pd.read_csv(args.phenotypes, sep="\t")
    loci = pd.read_csv(args.loci, sep="\t", dtype={"chr": str}, keep_default_na=False)
    all_rows, pair_rows = [], []
    with h5py.File(args.candidate_h5, "r") as f:
        ds = f["Genotype"]
        hs = [x.decode() if isinstance(x, bytes) else str(x) for x in f["sample"][:]]
        if hs != phe.IID.astype(str).tolist():
            raise RuntimeError("Candidate HDF5 and phenotype sample order mismatch")
        for lr in loci.to_dict("records"):
            if lr["duroc_trait1"] == "NA" or lr["duroc_trait2"] == "NA":
                pair_rows.append({"locus": lr["locus"], "status": "NOT_TESTABLE_MISSING_TRAITS",
                                  "detail": "Duroc public cohort lacks FCR/RFI"})
                continue
            ix = np.flatnonzero(meta.locus.to_numpy() == lr["locus"])
            m = meta.iloc[ix].reset_index(drop=True)
            G, keep, maf, missing, shifted = norm_genotypes(ds[ix, :])
            m = m.loc[keep].reset_index(drop=True)
            pcs = pd.read_csv(Path(args.pc_dir) / f"loco_chr{lr['chr']}_pcs.tsv", sep="\t")
            pcs = phe[["IID"]].merge(pcs, on="IID", validate="one_to_one")
            cov = np.column_stack([np.ones(len(phe)), pcs[[f"PC{i+1}" for i in range(args.n_pcs)]].to_numpy()])
            trait_results = {}
            for trait in [lr["duroc_trait1"], lr["duroc_trait2"]]:
                for scale, y in [("raw", phe[trait].to_numpy(float)), ("INT", invnorm(phe[trait].to_numpy(float)))]:
                    beta, se, stat, p, df = scan_ols(G, y, cov)
                    z = m[["locus", "chr", "pos", "snp", "a1", "a2", "row_index"]].copy()
                    z["trait"] = trait; z["scale"] = scale; z["n"] = len(y); z["df"] = df
                    # The publisher documents the HDF5 dosage values but does not
                    # explicitly identify which BIM allele they count.  Keep both
                    # BIM alleles and label the fitted effect honestly.  The sign
                    # product used for two-trait direction is invariant to a global
                    # dosage-allele flip and is therefore still interpretable.
                    z["dosage_effect_allele"] = "publisher_H5_dosage_allele"
                    z["bim_a1"] = z["a1"]
                    z["bim_a2"] = z["a2"]
                    z["beta"] = beta; z["se"] = se; z["stat"] = stat; z["p"] = p
                    z["maf"] = np.minimum(maf, 1-maf); z["missing"] = missing
                    z["p_region_bonf"] = np.minimum(1, p * len(p)); z["q_region_bh"] = bh(p)
                    z["genotype_shifted_from_minus1_0_1"] = shifted
                    all_rows.append(z)
                    if scale == "raw": trait_results[trait] = z
            a, b = trait_results[lr["duroc_trait1"]], trait_results[lr["duroc_trait2"]]
            j = a[["snp", "beta", "p", "p_region_bonf"]].merge(
                b[["snp", "beta", "p", "p_region_bonf"]], on="snp", suffixes=("1", "2"))
            score = -np.log10(np.maximum(j.p1, 1e-300)) - np.log10(np.maximum(j.p2, 1e-300))
            best = j.iloc[int(np.argmax(score))]
            product = float(best.beta1 * best.beta2)
            observed = "synergistic" if product > 0 else "antagonistic"
            pair_rows.append({
                "locus": lr["locus"], "chr": lr["chr"], "trait1": lr["duroc_trait1"],
                "trait2": lr["duroc_trait2"], "expected_direction": lr["expected_direction"],
                "shared_best_snp": best.snp, "beta1": best.beta1, "p1": best.p1,
                "p1_region_bonf": best.p_region_bonf1,
                "beta2": best.beta2, "p2": best.p2,
                "p2_region_bonf": best.p_region_bonf2, "beta_product": product,
                "observed_direction": observed, "direction_concordant": observed == lr["expected_direction"],
                "trait1_region_sig": bool((a.p_region_bonf < 0.05).any()),
                "trait2_region_sig": bool((b.p_region_bonf < 0.05).any()),
                "both_region_sig": bool((a.p_region_bonf < 0.05).any() and (b.p_region_bonf < 0.05).any()),
                "n_variants": len(j), "status": "TESTED"
            })
    assoc = pd.concat(all_rows, ignore_index=True)
    assoc.to_csv(out / "duroc_candidate_associations.tsv.gz", sep="\t", index=False,
                 compression="gzip")
    pd.DataFrame(pair_rows).to_csv(out / "duroc_region_replication.tsv", sep="\t", index=False)
    print(pd.DataFrame(pair_rows).to_string(index=False))


if __name__ == "__main__":
    main()
