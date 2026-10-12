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
    requested_by_pos = {}
    for vid in wanted:
        pos = variant_position(vid)
        if pos is not None:
            if pos in requested_by_pos and requested_by_pos[pos] != vid:
                raise RuntimeError(f"Two requested variants share position {pos}")
            requested_by_pos[pos] = vid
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
                try:
                    observed_pos = int(z[1])
                except ValueError:
                    continue
                canonical_id = observed_id if observed_id in wanted else requested_by_pos.get(observed_pos)
                if canonical_id is None:
                    continue
                if canonical_id in found:
                    raise RuntimeError(f"Multiple VCF records match {canonical_id} at {observed_pos}")
                fmt = z[8].split(":")
                vals = []
                for cell in z[9:]:
                    q = cell.split(":")
                    value = np.nan
                    if "DS" in fmt and fmt.index("DS") < len(q) and q[fmt.index("DS")] not in {"", "."}:
                        value = float(q[fmt.index("DS")])
                    elif "GT" in fmt and fmt.index("GT") < len(q):
                        gt = q[fmt.index("GT")]
                        if "." not in gt:
                            value = sum(int(x) for x in gt.replace("|", "/").split("/"))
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
    if not samples:
        raise RuntimeError(f"No VCF sample header in {path}")
    return samples, found


def add_h5_fallback(geno, requested, chrom, h5_path, index_path, vcf_samples):
    if not requested:
        return geno, set()
    meta = pd.read_csv(index_path, sep="\t", dtype={"chr": str})
    meta = meta.sort_values("row_index").reset_index(drop=True)
    meta["h5_index"] = np.arange(len(meta), dtype=np.int64)
    used = set()
    with h5py.File(h5_path, "r") as h:
        hs = [x.decode() if isinstance(x, bytes) else str(x) for x in h["sample"][:]]
        if set(hs) != set(vcf_samples):
            raise RuntimeError("Duroc HDF5 and imputed VCF sample sets differ")
        sample_to_i = {s: i for i, s in enumerate(hs)}
        reorder = np.asarray([sample_to_i[x] for x in vcf_samples], dtype=int)
        for vid in sorted(requested):
            pos = variant_position(vid)
            hit = meta.loc[(meta.chr.astype(str).str.replace("chr", "", regex=False) == str(chrom)) & (meta.pos.astype(int) == pos)]
            if len(hit) != 1:
                raise RuntimeError(f"HDF5 fallback requires one record for {vid} at chr{chrom}:{pos}; observed={len(hit)}")
            r = hit.iloc[0]
            x = np.asarray(h["Genotype"][int(r.h5_index), :], dtype=float)[reorder]
            finite = x[np.isfinite(x)]
            if finite.size and finite.min() >= -1.01 and finite.max() <= 1.01 and finite.min() < -0.1:
                x = x + 1.0
            x[(x < -0.1) | (x > 2.1)] = np.nan
            geno[vid] = {
                "dosage": x, "dr2": np.nan, "observed_id": str(r.snp),
                "chr": str(r.chr), "pos": int(r.pos), "ref": str(r.a2), "alt": str(r.a1),
                "match_mode": "duroc_h5_coordinate_fallback",
                "dosage_effect_allele": "publisher_H5_dosage_allele",
            }
            used.add(vid)
    return geno, used


def invnorm(y):
    r = rankdata(y, method="average")
    return norm.ppf((r - 0.5) / len(r))


def fit_null(y, X, K):
    s, U = np.linalg.eigh((K + K.T) / 2)
    s = np.maximum(s, 0)
    yt, Xt = U.T @ y, U.T @ X
    n, p = X.shape

    def objective(log_delta):
        w = 1.0 / (s + np.exp(log_delta))
        m = Xt.T @ (w[:, None] * Xt)
        b = np.linalg.pinv(m) @ (Xt.T @ (w * yt))
        resid = yt - Xt @ b
        rss = float(np.sum(w * resid * resid))
        sign, ld = np.linalg.slogdet(m)
        if sign <= 0 or rss <= 0:
            return np.inf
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


def as_bool(value):
    return str(value).strip().lower() in {"true", "1", "yes", "pass"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--locus", required=True)
    p.add_argument("--chr", required=True)
    p.add_argument("--imputed-vcf", type=Path, required=True)
    p.add_argument("--candidates", type=Path, required=True)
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

    candidates = pd.read_csv(a.candidates, sep="\t")
    candidates = candidates.loc[candidates.locus.astype(str).eq(a.locus)].copy()
    cond = pd.read_csv(a.conditioning, sep="\t")
    cond = cond.loc[cond.locus.astype(str).eq(a.locus)].copy()
    if candidates.empty or cond.empty:
        raise RuntimeError(f"Missing candidates or conditioning rows for {a.locus}")
    candidate_ids = set(candidates.sv_id.astype(str))
    condition_ids = set(cond.variant_id.astype(str))
    wanted = candidate_ids | condition_ids
    samples, geno = vcf_dosages(a.imputed_vcf, wanted)
    missing_conditioning = condition_ids - set(geno)
    geno, h5_fallback = add_h5_fallback(
        geno, missing_conditioning, a.chr, a.candidate_h5, a.candidate_index, samples
    )
    missing_conditions = condition_ids - set(geno)
    if missing_conditions:
        raise RuntimeError(f"Conditioning variants absent after VCF/HDF5 audit: {sorted(missing_conditions)}")

    phe = pd.read_csv(a.phenotypes, sep="\t")
    pcs = pd.read_csv(a.pcs, sep="\t")
    order = pd.DataFrame({"IID": samples})
    dat = order.merge(phe, on="IID", how="left", validate="one_to_one").merge(pcs, on="IID", how="left", validate="one_to_one")
    needed = ["BF", "LMP"] + [f"PC{i}" for i in range(1, 11)]
    if len(dat) != len(samples) or dat[needed].isna().any().any():
        raise RuntimeError("VCF, phenotypes and PCs do not match without missing values")
    if dat.IID.astype(str).tolist() != phe.IID.astype(str).tolist():
        raise RuntimeError("Duroc imputed VCF order differs from phenotype/GRM order")
    X0 = np.column_stack([np.ones(len(dat)), dat[[f"PC{i}" for i in range(1, 11)]].to_numpy(float)])
    K = np.load(a.grm)
    if K.shape != (len(dat), len(dat)):
        raise RuntimeError(f"GRM shape mismatch: {K.shape}")

    svqc = pd.read_csv(a.sv_qc, sep="\t")
    testable_candidate_ids = set()
    for sv_id in candidate_ids:
        qrow = svqc.loc[svqc.sv_id.astype(str).eq(sv_id)]
        if len(qrow) == 1 and as_bool(qrow.association_allowed.iloc[0]) and sv_id in geno:
            testable_candidate_ids.add(sv_id)
    required_genotypes = condition_ids | testable_candidate_ids
    G = {}
    for key in required_genotypes:
        item = geno[key]
        x = np.asarray(item["dosage"], float)
        if np.mean(np.isfinite(x)) < .95:
            raise RuntimeError(f"Excess missing dosage for {key}")
        x = np.where(np.isfinite(x), x, np.nanmean(x))
        if np.std(x) < 1e-8:
            raise RuntimeError(f"Monomorphic dosage for {key}")
        G[key] = x

    assoc_rows, conditional_rows, summary_rows = [], [], []
    nulls = {}
    for trait in ["BF", "LMP"]:
        y0 = dat[trait].to_numpy(float)
        for scale, y in [("raw", y0), ("INT", invnorm(y0))]:
            nulls[(trait, scale)] = (y, *fit_null(y, X0, K))

    unique_cond = cond.drop_duplicates("variant_id")
    all_leads = [(r.variant_id, G[r.variant_id]) for r in unique_cond.itertuples(index=False)]
    for cand in candidates.itertuples(index=False):
        sv_id = str(cand.sv_id)
        qrow = svqc.loc[svqc.sv_id.astype(str).eq(sv_id)]
        allowed = len(qrow) == 1 and as_bool(qrow.association_allowed.iloc[0]) and sv_id in G
        if not allowed:
            summary_rows.append({
                "locus": a.locus, "sv_id": sv_id, "gene": cand.gene,
                "prior_class": cand.prior_class, "status": "NOT_TESTABLE_IMPUTATION_QC",
                "sv_beagle_dr2": float(qrow.beagle_dr2.iloc[0]) if len(qrow) == 1 else np.nan,
                "sv_maf": float(qrow.maf.iloc[0]) if len(qrow) == 1 else np.nan,
                "expected_raw_direction": cand.expected_raw_direction,
            })
            continue
        for trait in ["BF", "LMP"]:
            for scale in ["raw", "INT"]:
                y, U, s, delta = nulls[(trait, scale)]
                models = [("SV_marginal", [(sv_id, G[sv_id])])]
                for r in cond.itertuples(index=False):
                    models.append((f"SV_plus_lead:{r.label}", [(sv_id, G[sv_id]), (r.variant_id, G[r.variant_id])]))
                models.append(("SV_plus_all_unique_leads", [(sv_id, G[sv_id])] + all_leads))
                for model, terms in models:
                    for z in gls(y, X0, terms, U, s, delta):
                        item = geno[z["term"]]
                        assoc_rows.append({
                            "locus": a.locus, "candidate_sv": sv_id, "trait": trait,
                            "scale": scale, "model": model, **z,
                            "observed_term_id": item["observed_id"],
                            "term_match_mode": item["match_mode"], "term_ref": item["ref"],
                            "term_alt": item["alt"], "term_dosage_effect_allele": item["dosage_effect_allele"],
                            "n": len(y), "term_maf": min(np.mean(G[z["term"]])/2, 1-np.mean(G[z["term"]])/2)
                        })

    assoc_columns = [
        "locus", "candidate_sv", "trait", "scale", "model", "term", "beta", "se",
        "stat", "p", "df", "delta", "observed_term_id", "term_match_mode", "term_ref",
        "term_alt", "term_dosage_effect_allele", "n", "term_maf"
    ]
    conditional_columns = [
        "locus", "sv_id", "trait", "scale", "conditioning_label", "conditioning_variant",
        "conditioning_scope", "sv_beta_marginal", "sv_p_marginal", "sv_beta_conditional",
        "sv_p_conditional", "absolute_beta_attenuation", "conditional_p_lt_0_05",
        "conditional_p_lt_global_bonf_0_00625"
    ]
    assoc = pd.DataFrame(assoc_rows, columns=assoc_columns)
    if not assoc.empty:
        for cand in candidates.itertuples(index=False):
            sv_id = str(cand.sv_id)
            if sv_id not in set(assoc.candidate_sv):
                continue
            for trait in ["BF", "LMP"]:
                for scale in ["raw", "INT"]:
                    z = assoc.loc[(assoc.candidate_sv == sv_id) & (assoc.trait == trait) & (assoc.scale == scale)]
                    marginal = z.loc[(z.model == "SV_marginal") & (z.term == sv_id)].iloc[0]
                    for r in cond.itertuples(index=False):
                        joint = z.loc[(z.model == f"SV_plus_lead:{r.label}") & (z.term == sv_id)].iloc[0]
                        conditional_rows.append({
                            "locus": a.locus, "sv_id": sv_id, "trait": trait, "scale": scale,
                            "conditioning_label": r.label, "conditioning_variant": r.variant_id,
                            "conditioning_scope": r.conditioning_scope,
                            "sv_beta_marginal": marginal.beta, "sv_p_marginal": marginal.p,
                            "sv_beta_conditional": joint.beta, "sv_p_conditional": joint.p,
                            "absolute_beta_attenuation": 1-abs(joint.beta/marginal.beta) if marginal.beta != 0 else np.nan,
                            "conditional_p_lt_0_05": joint.p < .05,
                            "conditional_p_lt_global_bonf_0_00625": joint.p < .00625,
                        })
                    all_joint = z.loc[(z.model == "SV_plus_all_unique_leads") & (z.term == sv_id)].iloc[0]
                    conditional_rows.append({
                        "locus": a.locus, "sv_id": sv_id, "trait": trait, "scale": scale,
                        "conditioning_label": "all_unique_leads", "conditioning_variant": ";".join(v for v, _ in all_leads),
                        "conditioning_scope": "both", "sv_beta_marginal": marginal.beta,
                        "sv_p_marginal": marginal.p, "sv_beta_conditional": all_joint.beta,
                        "sv_p_conditional": all_joint.p,
                        "absolute_beta_attenuation": 1-abs(all_joint.beta/marginal.beta) if marginal.beta != 0 else np.nan,
                        "conditional_p_lt_0_05": all_joint.p < .05,
                        "conditional_p_lt_global_bonf_0_00625": all_joint.p < .00625,
                    })

            raw = assoc.loc[(assoc.candidate_sv == sv_id) & (assoc.scale == "raw") & (assoc.model == "SV_marginal") & (assoc.term == sv_id)].set_index("trait")
            product = float(raw.loc["BF", "beta"] * raw.loc["LMP", "beta"])
            observed = "antagonistic" if product < 0 else "synergistic"
            expected = str(cand.expected_raw_direction)
            ctab = pd.DataFrame(conditional_rows)
            ctab = ctab.loc[(ctab.sv_id == sv_id) & (ctab.scale == "raw")]
            primary_ps = []
            for trait in ["BF", "LMP"]:
                label = f"primary_{trait}_lead"
                hit = ctab.loc[(ctab.trait == trait) & (ctab.conditioning_label == label), "sv_p_conditional"]
                primary_ps.append(float(hit.iloc[0]) if len(hit) == 1 else np.nan)
            duroc_ps = [float(ctab.loc[(ctab.trait == trait) & (ctab.conditioning_label == "duroc_shared_lead"), "sv_p_conditional"].iloc[0]) for trait in ["BF", "LMP"]]
            all_ps = [float(ctab.loc[(ctab.trait == trait) & (ctab.conditioning_label == "all_unique_leads"), "sv_p_conditional"].iloc[0]) for trait in ["BF", "LMP"]]
            qrow = svqc.loc[svqc.sv_id.astype(str).eq(sv_id)].iloc[0]
            summary_rows.append({
                "locus": a.locus, "sv_id": sv_id, "gene": cand.gene, "prior_class": cand.prior_class,
                "status": "TESTED", "n": len(dat), "sv_beagle_dr2": float(qrow.beagle_dr2),
                "sv_maf": float(qrow.maf), "BF_beta": raw.loc["BF", "beta"], "BF_p": raw.loc["BF", "p"],
                "LMP_beta": raw.loc["LMP", "beta"], "LMP_p": raw.loc["LMP", "p"],
                "beta_product": product, "observed_raw_direction": observed,
                "expected_raw_direction": expected, "direction_concordant": observed == expected,
                "both_trait_global_bonf_0_00625": bool((raw.p < .00625).all()),
                "any_trait_global_bonf_0_00625": bool((raw.p < .00625).any()),
                "both_trait_nominal_0_05": bool((raw.p < .05).all()),
                "retained_after_trait_specific_primary_both_p_lt_0_05": bool(np.all(np.asarray(primary_ps) < .05)),
                "retained_after_duroc_shared_both_p_lt_0_05": bool(np.all(np.asarray(duroc_ps) < .05)),
                "retained_after_all_leads_both_p_lt_0_05": bool(np.all(np.asarray(all_ps) < .05)),
                "conditioning_h5_fallback_n": len(h5_fallback),
                "conditioning_coordinate_match_audit": "PASS_WITH_H5_FALLBACK" if h5_fallback else "PASS",
            })

    conditional = pd.DataFrame(conditional_rows, columns=conditional_columns)
    summary_columns = [
        "locus", "sv_id", "gene", "prior_class", "status", "n", "sv_beagle_dr2", "sv_maf",
        "BF_beta", "BF_p", "LMP_beta", "LMP_p", "beta_product", "observed_raw_direction",
        "expected_raw_direction", "direction_concordant", "both_trait_global_bonf_0_00625",
        "any_trait_global_bonf_0_00625", "both_trait_nominal_0_05",
        "retained_after_trait_specific_primary_both_p_lt_0_05",
        "retained_after_duroc_shared_both_p_lt_0_05",
        "retained_after_all_leads_both_p_lt_0_05", "conditioning_h5_fallback_n",
        "conditioning_coordinate_match_audit"
    ]
    summary = pd.DataFrame(summary_rows).reindex(columns=summary_columns)
    a.out_association.parent.mkdir(parents=True, exist_ok=True)
    assoc.to_csv(a.out_association, sep="\t", index=False)
    conditional.to_csv(a.out_conditional, sep="\t", index=False)
    summary.to_csv(a.out_summary, sep="\t", index=False)
    print(summary.to_string(index=False))
    print(f"DUROC_MULTI_SV_LMM_COMPLETE={a.out_summary}")


if __name__ == "__main__":
    main()
