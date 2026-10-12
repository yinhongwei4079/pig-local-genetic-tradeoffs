#!/usr/bin/env python3
from __future__ import annotations
import argparse
import gzip
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm, rankdata, t as tdist


def variant_position(value):
    z = str(value).replace("pp_", "").replace("chr", "").split("_")
    try:
        return int(z[1])
    except (IndexError, ValueError):
        return None


def vcf_dosages(path, wanted):
    samples, found = [], {}
    requested_by_pos = {variant_position(x): x for x in wanted}
    requested_by_pos.pop(None, None)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            elif line.startswith("#"):
                continue
            else:
                z = line.rstrip().split("\t")
                observed_id = z[2]
                try: observed_pos = int(z[1])
                except ValueError: continue
                if observed_id in wanted:
                    canonical_id = observed_id
                elif observed_pos in requested_by_pos:
                    canonical_id = requested_by_pos[observed_pos]
                else:
                    continue
                if canonical_id in found:
                    raise RuntimeError(
                        f"Multiple VCF records match requested variant {canonical_id} "
                        f"at position {observed_pos}"
                    )
                fmt = z[8].split(":"); vals = []
                for cell in z[9:]:
                    q = cell.split(":"); value = np.nan
                    if "DS" in fmt and fmt.index("DS") < len(q) and q[fmt.index("DS")] not in {"", "."}:
                        value = float(q[fmt.index("DS")])
                    elif "GT" in fmt and fmt.index("GT") < len(q):
                        gt = q[fmt.index("GT")]
                        if "." not in gt: value = sum(int(x) for x in gt.replace("|", "/").split("/"))
                    vals.append(value)
                info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in z[7].split(";") if x)
                found[canonical_id] = {
                    "dosage": np.asarray(vals, float),
                    "dr2": pd.to_numeric(info.get("DR2", np.nan), errors="coerce"),
                    "observed_id": observed_id, "chr": z[0], "pos": observed_pos,
                    "ref": z[3], "alt": z[4],
                    "match_mode": "exact_id" if observed_id == canonical_id else "unique_position",
                    "dosage_effect_allele": "VCF_ALT",
                }
    return samples, found


def add_h5_fallback(geno, requested, h5_path, index_path, vcf_samples):
    """Add conditioning SNPs absent from GVM using the original Duroc HDF5.

    Signed effects for these SNPs remain labelled against the undocumented
    publisher dosage allele. Conditioning and P values are invariant to a
    0/2 allele-count flip.
    """
    if not requested:
        return geno
    meta = pd.read_csv(index_path, sep="\t", dtype={"chr": str})
    meta = meta.sort_values("row_index").reset_index(drop=True)
    meta["h5_index"] = np.arange(len(meta), dtype=np.int64)
    with h5py.File(h5_path, "r") as h:
        hs = [x.decode() if isinstance(x, bytes) else str(x) for x in h["sample"][:]]
        if set(hs) != set(vcf_samples):
            raise RuntimeError("Duroc HDF5 and imputed VCF sample sets differ")
        reorder = np.asarray([hs.index(x) for x in vcf_samples], dtype=int)
        for vid in sorted(requested):
            pos = variant_position(vid)
            hit = meta.loc[(meta.chr.astype(str) == "2") & (meta.pos.astype(int) == pos)]
            if len(hit) != 1:
                raise RuntimeError(
                    f"Duroc HDF5 fallback requires one record for {vid} at chr2:{pos}; observed={len(hit)}"
                )
            r = hit.iloc[0]
            x = np.asarray(h["Genotype"][int(r.h5_index), :], dtype=float)[reorder]
            finite = x[np.isfinite(x)]
            if finite.size and finite.min() >= -1.01 and finite.max() <= 1.01 and finite.min() < -0.1:
                x = x + 1.0
            x[(x < -0.1) | (x > 2.1)] = np.nan
            geno[vid] = {
                "dosage": x, "dr2": np.nan, "observed_id": str(r.snp),
                "chr": str(r.chr), "pos": int(r.pos),
                "ref": str(r.a2), "alt": str(r.a1),
                "match_mode": "duroc_h5_coordinate_fallback",
                "dosage_effect_allele": "publisher_H5_dosage_allele",
            }
    return geno


def invnorm(y):
    r = rankdata(y, method="average")
    return norm.ppf((r - 0.5) / len(r))


def fit_null(y, X, K):
    s, U = np.linalg.eigh((K + K.T) / 2)
    s = np.maximum(s, 0); yt = U.T @ y; Xt = U.T @ X
    n, p = X.shape
    def objective(log_delta):
        w = 1.0 / (s + np.exp(log_delta))
        m = Xt.T @ (w[:, None] * Xt)
        b = np.linalg.pinv(m) @ (Xt.T @ (w * yt))
        r = yt - Xt @ b; rss = float(np.sum(w * r * r))
        sign, ld = np.linalg.slogdet(m)
        if sign <= 0 or rss <= 0: return np.inf
        return 0.5 * (np.sum(np.log(s + np.exp(log_delta))) + ld + (n-p)*np.log(rss/(n-p)))
    opt = minimize_scalar(objective, bounds=(-12, 12), method="bounded")
    return U, s, float(np.exp(opt.x))


def gls(y, X0, terms, U, s, delta):
    Z = np.column_stack([X0] + [v for _, v in terms])
    Zt, yt = U.T @ Z, U.T @ y
    w = 1.0 / (s + delta)
    inv = np.linalg.pinv(Zt.T @ (w[:, None] * Zt))
    beta = inv @ (Zt.T @ (w * yt))
    resid = yt - Zt @ beta
    df = len(y) - Z.shape[1]
    sigma2 = float(np.sum(w * resid * resid) / df)
    se = np.sqrt(np.maximum(np.diag(inv) * sigma2, 0))
    rows = []
    for j, (name, _) in enumerate(terms, start=X0.shape[1]):
        stat = beta[j] / se[j]
        rows.append({"term": name, "beta": beta[j], "se": se[j], "stat": stat,
                     "p": 2 * tdist.sf(abs(stat), df), "df": df, "delta": delta})
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--imputed-vcf", type=Path, required=True)
    p.add_argument("--sv-id", required=True)
    p.add_argument("--conditioning", type=Path, required=True)
    p.add_argument("--phenotypes", type=Path, required=True)
    p.add_argument("--candidate-h5", type=Path, required=True)
    p.add_argument("--candidate-index", type=Path, required=True)
    p.add_argument("--pcs", type=Path, required=True)
    p.add_argument("--grm", type=Path, required=True)
    p.add_argument("--sv-qc", type=Path, required=True)
    p.add_argument("--out-association", type=Path, required=True)
    p.add_argument("--out-conditional", type=Path, required=True)
    p.add_argument("--out-summary", type=Path, required=True)
    a = p.parse_args()
    cond = pd.read_csv(a.conditioning, sep="\t")
    wanted = {a.sv_id} | set(cond.variant_id.astype(str))
    samples, geno = vcf_dosages(a.imputed_vcf, wanted)
    svqc = pd.read_csv(a.sv_qc, sep="\t")
    allowed = str(svqc.association_allowed.iloc[0]).lower() == "true"
    a.out_association.parent.mkdir(parents=True, exist_ok=True)
    if not allowed or a.sv_id not in geno:
        pd.DataFrame([{"status": "NOT_TESTABLE_IMPUTATION_QC", "sv_id": a.sv_id}]).to_csv(a.out_summary, sep="\t", index=False)
        pd.DataFrame(columns=["trait", "scale", "model", "term", "beta", "se", "p"]).to_csv(a.out_association, sep="\t", index=False)
        pd.DataFrame(columns=["trait", "scale", "conditioning_variant", "sv_beta_marginal", "sv_p_marginal", "sv_beta_conditional", "sv_p_conditional"]).to_csv(a.out_conditional, sep="\t", index=False)
        print("DUROC_SV_LMM=NOT_TESTABLE_IMPUTATION_QC")
        return
    missing_conditioning = set(cond.variant_id.astype(str)) - set(geno)
    geno = add_h5_fallback(
        geno, missing_conditioning, a.candidate_h5, a.candidate_index, samples
    )
    missing = wanted - set(geno)
    if missing:
        raise RuntimeError(f"Conditioning variants absent after imputation: {sorted(missing)}")
    phe = pd.read_csv(a.phenotypes, sep="\t")
    pcs = pd.read_csv(a.pcs, sep="\t")
    order = pd.DataFrame({"IID": samples})
    dat = order.merge(phe, on="IID", validate="one_to_one").merge(pcs, on="IID", validate="one_to_one")
    if len(dat) != len(samples): raise RuntimeError("VCF, phenotype and PC samples do not match")
    X0 = np.column_stack([np.ones(len(dat)), dat[[f"PC{i}" for i in range(1, 11)]].to_numpy(float)])
    K = np.load(a.grm)
    if K.shape != (len(dat), len(dat)): raise RuntimeError(f"GRM shape mismatch: {K.shape}")
    # Existing V13 files use the same Duroc order. Fail rather than silently reorder K.
    if dat.IID.astype(str).tolist() != phe.IID.astype(str).tolist():
        raise RuntimeError("Duroc imputed VCF order differs from phenotype/GRM order")
    G = {k: np.asarray(v["dosage"], float) for k, v in geno.items()}
    for k, x in G.items():
        if np.mean(np.isfinite(x)) < .95: raise RuntimeError(f"Excess missing dosage for {k}")
        G[k] = np.where(np.isfinite(x), x, np.nanmean(x))
        if np.std(G[k]) < 1e-8: raise RuntimeError(f"Monomorphic dosage for {k}")
    rows = []
    for trait in ["BF", "LMP"]:
        y0 = dat[trait].to_numpy(float)
        for scale, y in [("raw", y0), ("INT", invnorm(y0))]:
            U, s, delta = fit_null(y, X0, K)
            models = [("SV_marginal", [(a.sv_id, G[a.sv_id])])]
            for r in cond.itertuples(index=False):
                models.append((f"lead_marginal:{r.label}", [(r.variant_id, G[r.variant_id])]))
                models.append((f"SV_plus_lead:{r.label}", [(a.sv_id, G[a.sv_id]), (r.variant_id, G[r.variant_id])]))
            for model, terms in models:
                for z in gls(y, X0, terms, U, s, delta):
                    rows.append({"trait": trait, "scale": scale, "model": model, **z,
                                 "observed_term_id": geno[z["term"]]["observed_id"],
                                 "term_match_mode": geno[z["term"]]["match_mode"],
                                 "term_ref": geno[z["term"]]["ref"], "term_alt": geno[z["term"]]["alt"],
                                 "term_dosage_effect_allele": geno[z["term"]]["dosage_effect_allele"],
                                 "n": len(y), "term_maf": min(np.mean(dict(terms)[z["term"]])/2, 1-np.mean(dict(terms)[z["term"]])/2)})
    assoc = pd.DataFrame(rows)
    assoc.to_csv(a.out_association, sep="\t", index=False)
    cres = []
    for trait in ["BF", "LMP"]:
        for scale in ["raw", "INT"]:
            z = assoc[(assoc.trait == trait) & (assoc.scale == scale)]
            marginal = z[(z.model == "SV_marginal") & (z.term == a.sv_id)].iloc[0]
            for r in cond.itertuples(index=False):
                joint = z[(z.model == f"SV_plus_lead:{r.label}") & (z.term == a.sv_id)].iloc[0]
                cres.append({"trait": trait, "scale": scale, "conditioning_label": r.label,
                             "conditioning_variant": r.variant_id,
                             "sv_beta_marginal": marginal.beta, "sv_p_marginal": marginal.p,
                             "sv_beta_conditional": joint.beta, "sv_p_conditional": joint.p,
                             "absolute_beta_attenuation": 1-abs(joint.beta/marginal.beta) if marginal.beta != 0 else np.nan,
                             "conditional_retained_p_lt_0_05": joint.p < .05})
    conditional = pd.DataFrame(cres)
    conditional.to_csv(a.out_conditional, sep="\t", index=False)
    raw = assoc[(assoc.scale == "raw") & (assoc.model == "SV_marginal") & (assoc.term == a.sv_id)].set_index("trait")
    product = float(raw.loc["BF", "beta"] * raw.loc["LMP", "beta"])
    summary = pd.DataFrame([{
        "status": "TESTED", "sv_id": a.sv_id, "n": len(dat),
        "sv_beagle_dr2": float(svqc.beagle_dr2.iloc[0]), "sv_maf": float(svqc.maf.iloc[0]),
        "BF_beta": raw.loc["BF", "beta"], "BF_p": raw.loc["BF", "p"],
        "LMP_beta": raw.loc["LMP", "beta"], "LMP_p": raw.loc["LMP", "p"],
        "beta_product": product, "observed_raw_direction": "antagonistic" if product < 0 else "synergistic",
        "expected_raw_direction": "antagonistic", "direction_concordant": product < 0,
        "both_trait_bonferroni_0_025": bool((raw.p < .025).all()),
        "sv_retained_after_both_leads_all_traits": bool(conditional.loc[conditional.scale == "raw", "conditional_retained_p_lt_0_05"].all()),
        "primary_lead_observed_id": geno["2_142887998_G_T"]["observed_id"],
        "duroc_lead_observed_id": geno["2_143469628_G_C"]["observed_id"],
        "conditioning_coordinate_match_audit": (
            "PASS_WITH_H5_FALLBACK" if missing_conditioning else "PASS"
        )
    }])
    summary.to_csv(a.out_summary, sep="\t", index=False)
    print(summary.to_string(index=False))
    print(f"DUROC_SV_LMM_COMPLETE={a.out_summary}")


if __name__ == "__main__":
    main()
