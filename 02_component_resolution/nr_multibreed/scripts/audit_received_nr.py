#!/usr/bin/env python3
"""Audit the regional number-of-ribs package received from the Zhang group.

The script reads summary-statistic and variant-order files directly from the ZIP.
It deliberately does not load the multi-GB LD matrices into memory.  With
--test-zip it streams every member and verifies the ZIP CRC, including all LD
matrices.
"""

from __future__ import annotations

import argparse
import io
import itertools
import json
import math
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd


BREEDS = ("Duroc", "Landrace", "Yorkshire", "Pietrain")
FROZEN = {
    "primary_BFT": 97_600_601,
    "primary_LMD": 97_570_736,
    "published_LY_NR_NTLV": 97_595_573,
}


def breed_from_name(name: str) -> str | None:
    low = name.lower()
    for breed in BREEDS[:3]:
        if breed.lower() in low:
            return breed
    if "train" in low:  # robust to a broken Piétrain filename encoding
        return "Pietrain"
    return None


def read_tsv(zf: zipfile.ZipFile, member: str) -> pd.DataFrame:
    with zf.open(member) as raw:
        return pd.read_csv(raw, sep="\t")


def read_lines(zf: zipfile.ZipFile, member: str) -> list[str]:
    with zf.open(member) as raw:
        return [x.decode("utf-8", errors="replace").rstrip("\r\n") for x in raw]


def normal_two_sided_p(z: np.ndarray) -> np.ndarray:
    # math.erfc is stable and keeps the local audit independent of SciPy.
    return np.asarray([math.erfc(abs(float(v)) / math.sqrt(2.0)) for v in z])


def chi2_sf_small_df(q: np.ndarray, df: np.ndarray) -> np.ndarray:
    """Chi-square survival function for df=1,2,3 (four cohorts at most)."""
    ans = np.full(len(q), np.nan, dtype=float)
    for i, (qq, dd) in enumerate(zip(q, df)):
        if not np.isfinite(qq) or dd < 1:
            continue
        x = float(qq) / 2.0
        if dd == 1:
            ans[i] = math.erfc(math.sqrt(x))
        elif dd == 2:
            ans[i] = math.exp(-x)
        elif dd == 3:
            ans[i] = math.erfc(math.sqrt(x)) + 2.0 * math.sqrt(x) * math.exp(-x) / math.sqrt(math.pi)
        else:
            raise ValueError(f"Unsupported heterogeneity df={dd}")
    return ans


def complement(a: pd.Series) -> pd.Series:
    return a.astype(str).str.upper().map(str.maketrans("ACGT", "TGCA"))


def allele_align(meta: pd.DataFrame, breed: pd.DataFrame) -> pd.DataFrame:
    cols = [
        "variant_ID",
        "effect_allele",
        "other_allele",
        "BETA",
        "SE",
        "P_value",
        "sample_size",
        "effect_allele_frequency",
    ]
    x = meta[["variant_ID", "Allele1", "Allele2"]].merge(
        breed[cols], on="variant_ID", how="left", validate="one_to_one"
    )
    direct = (x.effect_allele == x.Allele1) & (x.other_allele == x.Allele2)
    swap = (x.effect_allele == x.Allele2) & (x.other_allele == x.Allele1)
    strand = (complement(x.effect_allele) == x.Allele1) & (
        complement(x.other_allele) == x.Allele2
    )
    strand_swap = (complement(x.effect_allele) == x.Allele2) & (
        complement(x.other_allele) == x.Allele1
    )
    sign = np.select([direct | strand, swap | strand_swap], [1.0, -1.0], default=np.nan)
    x["aligned_beta"] = x.BETA * sign
    x["aligned_eaf"] = np.where(sign == 1, x.effect_allele_frequency, 1 - x.effect_allele_frequency)
    x["align_status"] = np.select(
        [direct, swap, strand, strand_swap],
        ["direct", "swap", "strand", "strand_swap"],
        default="missing_or_incompatible",
    )
    return x


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--test-zip", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    report: dict[str, object] = {"zip": str(args.zip.resolve())}
    qc_rows: list[dict[str, object]] = []
    lead_rows: list[dict[str, object]] = []
    frozen_rows: list[dict[str, object]] = []
    pcheck_rows: list[pd.DataFrame] = []

    with zipfile.ZipFile(args.zip) as zf:
        bad = zf.testzip() if args.test_zip else None
        report["zip_crc"] = "PASS" if args.test_zip and bad is None else (
            f"FAIL:{bad}" if bad else "NOT_RUN"
        )
        names = [i.filename for i in zf.infolist() if not i.is_dir()]
        report["members"] = len(names)

        summary_members: dict[str, str] = {}
        vars_members: dict[str, str] = {}
        ld_members: dict[str, str] = {}
        meta_member = next(n for n in names if "meta_GWAS_summary" in n)
        cojo_member = next(n for n in names if n.endswith(".jma.cojo"))
        for n in names:
            breed = breed_from_name(n)
            if not breed:
                continue
            if n.endswith("GWAS_summary.txt") and "meta_" not in n:
                summary_members[breed] = n
            elif n.endswith(".vcor2.vars"):
                vars_members[breed] = n
            elif n.endswith(".vcor2"):
                ld_members[breed] = n

        if set(summary_members) != set(BREEDS) or set(vars_members) != set(BREEDS):
            raise RuntimeError(
                f"Missing breed files: summaries={summary_members}; vars={vars_members}"
            )

        breed_frames: dict[str, pd.DataFrame] = {}
        for breed in BREEDS:
            df = read_tsv(zf, summary_members[breed])
            var_ids = read_lines(zf, vars_members[breed])
            breed_frames[breed] = df
            required = {
                "variant_ID", "CHR", "BP", "effect_allele", "other_allele",
                "BETA", "SE", "P_value", "effect_allele_frequency",
                "sample_size", "imputation_INFO",
            }
            missing = sorted(required - set(df.columns))
            if missing:
                raise RuntimeError(f"{breed}: missing columns {missing}")
            z = df.BETA.to_numpy(float) / df.SE.to_numpy(float)
            p_calc = normal_two_sided_p(z)
            finite = (df.P_value.to_numpy(float) > 0) & (p_calc > 0)
            p_log10_error = np.abs(
                np.log10(df.P_value.to_numpy(float)[finite]) - np.log10(p_calc[finite])
            )
            pcheck = df.loc[finite, ["variant_ID", "BP", "BETA", "SE", "P_value"]].copy()
            pcheck["cohort"] = breed
            pcheck["z_from_beta_se"] = z[finite]
            pcheck["p_from_beta_se"] = p_calc[finite]
            pcheck["abs_log10_p_error"] = p_log10_error
            pcheck_rows.append(pcheck.nlargest(25, "abs_log10_p_error"))
            ids_from_bp = "chr" + df.CHR.astype(str) + ":" + df.BP.astype(str)
            seq_match = len(var_ids) == len(df) and np.array_equal(
                np.asarray(var_ids, dtype=object), df.variant_ID.astype(str).to_numpy()
            )
            n = len(df)
            expected_text_cells = n * n
            ld_size = zf.getinfo(ld_members[breed]).file_size
            qc_rows.append({
                "cohort": breed,
                "n_variants": n,
                "n_unique_ids": int(df.variant_ID.nunique()),
                "chr_values": ",".join(map(str, sorted(df.CHR.unique()))),
                "min_bp": int(df.BP.min()),
                "max_bp": int(df.BP.max()),
                "sample_size_values": ",".join(map(str, sorted(df.sample_size.unique()))),
                "min_eaf": float(df.effect_allele_frequency.min()),
                "max_eaf": float(df.effect_allele_frequency.max()),
                "min_info": float(df.imputation_INFO.min()),
                "max_info": float(df.imputation_INFO.max()),
                "min_p": float(df.P_value.min()),
                "invalid_se": int((df.SE <= 0).sum()),
                "invalid_p": int(((df.P_value < 0) | (df.P_value > 1)).sum()),
                "invalid_eaf": int(((df.effect_allele_frequency < 0) | (df.effect_allele_frequency > 1)).sum()),
                "invalid_allele": int((~df.effect_allele.isin(list("ACGT")) | ~df.other_allele.isin(list("ACGT"))).sum()),
                "id_bp_mismatch": int((df.variant_ID.astype(str) != ids_from_bp).sum()),
                "summary_order_equals_vars": bool(seq_match),
                "max_abs_log10_p_error": float(p_log10_error.max()) if len(p_log10_error) else np.nan,
                "median_abs_log10_p_error": float(np.median(p_log10_error)) if len(p_log10_error) else np.nan,
                "p95_abs_log10_p_error": float(np.quantile(p_log10_error, 0.95)) if len(p_log10_error) else np.nan,
                "n_abs_log10_p_error_gt_0_1": int((p_log10_error > 0.1).sum()),
                "n_abs_log10_p_error_gt_1": int((p_log10_error > 1).sum()),
                "ld_matrix_format": "text_square_r2_unsigned",
                "ld_uncompressed_bytes": ld_size,
                "ld_expected_cells": expected_text_cells,
                "signed_ld_available": False,
            })
            lead = df.loc[df.P_value.idxmin()]
            lead_rows.append({
                "cohort": breed,
                "variant_ID": lead.variant_ID,
                "BP": int(lead.BP),
                "effect_allele": lead.effect_allele,
                "other_allele": lead.other_allele,
                "BETA": float(lead.BETA),
                "SE": float(lead.SE),
                "P_value": float(lead.P_value),
                "EAF": float(lead.effect_allele_frequency),
                "N": int(lead.sample_size),
                "INFO": float(lead.imputation_INFO),
            })
            for label, bp in FROZEN.items():
                hit = df[df.BP == bp]
                row: dict[str, object] = {"cohort": breed, "target": label, "BP": bp, "n_matches": len(hit)}
                if len(hit) == 1:
                    h = hit.iloc[0]
                    row.update({
                        "variant_ID": h.variant_ID,
                        "effect_allele": h.effect_allele,
                        "other_allele": h.other_allele,
                        "BETA": float(h.BETA),
                        "SE": float(h.SE),
                        "P_value": float(h.P_value),
                        "EAF": float(h.effect_allele_frequency),
                        "N": int(h.sample_size),
                        "INFO": float(h.imputation_INFO),
                    })
                nearest = df.iloc[(df.BP - bp).abs().argmin()]
                row.update({
                    "nearest_variant_ID": nearest.variant_ID,
                    "nearest_BP": int(nearest.BP),
                    "nearest_distance_bp": int(abs(int(nearest.BP) - bp)),
                    "nearest_BETA": float(nearest.BETA),
                    "nearest_SE": float(nearest.SE),
                    "nearest_P_value": float(nearest.P_value),
                })
                frozen_rows.append(row)

        meta = read_tsv(zf, meta_member)
        cojo = read_tsv(zf, cojo_member)
        alignments = {b: allele_align(meta, breed_frames[b]) for b in BREEDS}

        # Determine the Direction string slot order empirically.
        slot_scores: dict[tuple[int, str], float] = {}
        direction = meta.Direction.astype(str)
        for slot in range(4):
            chars = direction.str.pad(4, side="right", fillchar="?").str[slot]
            for breed in BREEDS:
                a = alignments[breed]
                expected = np.where(a.aligned_beta > 0, "+", np.where(a.aligned_beta < 0, "-", "0"))
                valid = (chars.to_numpy() != "?") & np.isfinite(a.aligned_beta.to_numpy())
                slot_scores[(slot, breed)] = float(np.mean(chars.to_numpy()[valid] == expected[valid])) if valid.any() else np.nan
        best_perm = max(
            itertools.permutations(BREEDS),
            key=lambda p: np.nansum([slot_scores[(i, p[i])] for i in range(4)]),
        )

        # Recompute inverse-variance fixed effects and heterogeneity from breed files.
        beta_mat = np.column_stack([alignments[b].aligned_beta.to_numpy(float) for b in BREEDS])
        se_mat = np.column_stack([alignments[b].SE.to_numpy(float) for b in BREEDS])
        present = np.isfinite(beta_mat) & np.isfinite(se_mat) & (se_mat > 0)
        weights = np.where(present, 1.0 / np.square(se_mat), 0.0)
        wsum = weights.sum(axis=1)
        iv_beta = np.divide((weights * np.nan_to_num(beta_mat)).sum(axis=1), wsum, out=np.full(len(meta), np.nan), where=wsum > 0)
        iv_se = np.divide(1.0, np.sqrt(wsum), out=np.full(len(meta), np.nan), where=wsum > 0)
        q = (weights * np.square(np.nan_to_num(beta_mat - iv_beta[:, None]))).sum(axis=1)
        k = present.sum(axis=1)
        q_p = chi2_sf_small_df(q, np.maximum(k - 1, 0))
        i2 = np.zeros(len(q), dtype=float)
        i2_ok = (q > 0) & (k > 1)
        i2[i2_ok] = np.maximum(0.0, (q[i2_ok] - (k[i2_ok] - 1)) / q[i2_ok]) * 100.0
        meta_audit = meta.copy()
        meta_audit["iv_beta_recomputed"] = iv_beta
        meta_audit["iv_se_recomputed"] = iv_se
        meta_audit["Q"] = q
        meta_audit["Q_df"] = np.maximum(k - 1, 0)
        meta_audit["Q_p"] = q_p
        meta_audit["I2_percent"] = i2
        meta_audit["n_breeds_recomputed"] = k
        meta_audit["abs_beta_difference"] = np.abs(meta.BETA.to_numpy(float) - iv_beta)
        meta_audit["abs_se_difference"] = np.abs(meta.SE.to_numpy(float) - iv_se)

        meta_lead = meta.loc[meta.P_value.idxmin()]
        lead_rows.append({
            "cohort": "META",
            "variant_ID": meta_lead.variant_ID,
            "BP": int(meta_lead.BP),
            "effect_allele": meta_lead.Allele1,
            "other_allele": meta_lead.Allele2,
            "BETA": float(meta_lead.BETA),
            "SE": float(meta_lead.SE),
            "P_value": float(meta_lead.P_value),
            "EAF": float(meta_lead.Freq1),
            "N": int(meta_lead.sample_size),
            "INFO": float(meta_lead.imputation_INFO),
        })
        for label, bp in FROZEN.items():
            hit = meta[meta.BP == bp]
            row = {"cohort": "META", "target": label, "BP": bp, "n_matches": len(hit)}
            if len(hit) == 1:
                h = hit.iloc[0]
                row.update({
                    "variant_ID": h.variant_ID,
                    "effect_allele": h.Allele1,
                    "other_allele": h.Allele2,
                    "BETA": float(h.BETA), "SE": float(h.SE),
                    "P_value": float(h.P_value), "EAF": float(h.Freq1),
                    "N": int(h.sample_size), "INFO": float(h.imputation_INFO),
                    "Direction": h.Direction, "Study": int(h.Study),
                })
            frozen_rows.append(row)

        report.update({
            "assembly_from_paper": "Sscrofa11.1",
            "region": "SSC7:95,500,001-99,500,000",
            "meta_n_variants": int(len(meta)),
            "meta_duplicate_ids": int(meta.variant_ID.duplicated().sum()),
            "meta_study_counts": {str(k0): int(v) for k0, v in meta.Study.value_counts().sort_index().items()},
            "direction_slot_order_empirical": list(best_perm),
            "direction_slot_accuracy": {
                str(i + 1): {b: slot_scores[(i, b)] for b in BREEDS} for i in range(4)
            },
            "meta_recompute_median_abs_beta_difference": float(np.nanmedian(meta_audit.abs_beta_difference)),
            "meta_recompute_max_abs_beta_difference": float(np.nanmax(meta_audit.abs_beta_difference)),
            "meta_recompute_median_abs_se_difference": float(np.nanmedian(meta_audit.abs_se_difference)),
            "cojo_rows_total": int(len(cojo)),
            "cojo_rows_in_received_region": int(cojo.bp.between(95_500_001, 99_500_000).sum()),
            "analysis_capability": {
                "regional_replication": "YES",
                "effect_direction_by_breed": "YES",
                "fixed_effect_meta_reproduction": "YES",
                "heterogeneity_Q_I2": "YES",
                "single_causal_coloc_ABF": "YES_with_matching_external_trait_summary",
                "multi_causal_finemapping": "NO_requires_signed_LD_r_or_genotypes",
                "summary_conditional_analysis": "NO_requires_signed_LD_r_or_genotypes",
                "credible_set_cross_population_comparison": "NO_requires_signed_LD_r_or_genotypes",
            },
        })

    qc = pd.DataFrame(qc_rows)
    leads = pd.DataFrame(lead_rows)
    frozen = pd.DataFrame(frozen_rows)
    qc.to_csv(args.out / "01_file_and_cohort_qc.tsv", sep="\t", index=False)
    leads.to_csv(args.out / "02_regional_leads.tsv", sep="\t", index=False)
    frozen.to_csv(args.out / "03_frozen_variant_lookup.tsv", sep="\t", index=False)
    pd.concat(pcheck_rows, ignore_index=True).sort_values(
        ["cohort", "abs_log10_p_error"], ascending=[True, False]
    ).to_csv(args.out / "03b_beta_se_p_consistency_worst.tsv", sep="\t", index=False)
    meta_audit.to_csv(args.out / "04_meta_recomputed_heterogeneity.tsv.gz", sep="\t", index=False, compression="gzip")
    key_mask = meta_audit.BP.isin(list(FROZEN.values()))
    key_mask.iloc[int(np.nanargmin(meta_audit.P_value.to_numpy(float)))] = True
    meta_audit[key_mask].to_csv(args.out / "04b_key_meta_heterogeneity.tsv", sep="\t", index=False)
    cojo.to_csv(args.out / "05_received_cojo.tsv", sep="\t", index=False)
    with (args.out / "audit_summary.json").open("w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=2)

    gates = []
    gates.append(("zip_crc", report["zip_crc"] if args.test_zip else "NOT_RUN"))
    gates.append(("four_breed_summaries", "PASS" if len(qc) == 4 else "FAIL"))
    gates.append(("summary_vars_order", "PASS" if qc.summary_order_equals_vars.all() else "FAIL"))
    gates.append(("summary_numeric_qc", "PASS" if (qc[["invalid_se", "invalid_p", "invalid_eaf", "invalid_allele", "id_bp_mismatch"]].sum().sum() == 0) else "FAIL"))
    gates.append(("signed_ld_for_finemapping", "FAIL_NOT_PROVIDED"))
    gates.append(("multi_causal_finemapping_ready", "FAIL_BLOCKED_BY_UNSIGNED_R2"))
    pd.DataFrame(gates, columns=["gate", "status"]).to_csv(
        args.out / "00_analysis_gates.tsv", sep="\t", index=False
    )
    print(pd.DataFrame(gates, columns=["gate", "status"]).to_string(index=False))
    print(f"AUDIT_COMPLETE={args.out.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
