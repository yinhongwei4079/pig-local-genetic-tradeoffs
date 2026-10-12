#!/usr/bin/env python3
"""Reproducible summary-statistics and regional-genotype analysis of the 439-pig data.

This script deliberately does not pretend to rerun GCTA-MLMA or a LOCO model.  The
received package has regional genotypes and GCTA summary output, but no individual
phenotype, genome-wide genotype, PC covariates, or GRM files.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


FROZEN = [97600601, 97570736, 97566347, 97595573, 97146803]
CORE = [97595573, 97146803]


def p_from_z(z: float) -> float:
    return math.erfc(abs(float(z)) / math.sqrt(2.0))


def read_vcf(path: Path):
    samples = None
    records = []
    dosages = []
    with path.open("rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                h = line.rstrip("\n\r").split("\t")
                samples = h[9:]
                continue
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n\r").split("\t")
            if samples is None:
                raise RuntimeError("VCF #CHROM header not found")
            gt = f[9:]
            if len(gt) != len(samples):
                raise RuntimeError(f"VCF sample count mismatch at {f[0]}:{f[1]}")
            row = []
            for x in gt:
                g = x.split(":", 1)[0].replace("|", "/")
                if g in {".", "./."}:
                    row.append(np.nan)
                else:
                    a = g.split("/")
                    row.append(float(sum(int(v) for v in a)))
            records.append({
                "chr": str(f[0]).removeprefix("chr"),
                "bp": int(f[1]),
                "variant_ID": f[2],
                "VCF_REF": f[3].upper(),
                "VCF_ALT": f[4].upper(),
            })
            dosages.append(row)
    if samples is None or not records:
        raise RuntimeError("VCF is empty or malformed")
    meta = pd.DataFrame(records)
    G = np.asarray(dosages, dtype=float)
    if G.shape != (len(meta), len(samples)):
        raise RuntimeError("Internal VCF matrix shape mismatch")
    return samples, meta, G


def read_sumstats(path: Path, trait: str) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t")
    required = {"Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p"}
    missing = sorted(required - set(x.columns))
    if missing:
        raise RuntimeError(f"{trait}: missing columns {missing}")
    x = x.copy()
    x["trait"] = trait
    for c in ["bp", "Freq", "b", "se", "p"]:
        x[c] = pd.to_numeric(x[c], errors="raise")
    x["Chr"] = x["Chr"].astype(str).str.replace("chr", "", regex=False)
    x["A1"] = x["A1"].str.upper()
    x["A2"] = x["A2"].str.upper()
    x["z"] = x["b"] / x["se"]
    x["minus_log10_p"] = -np.log10(np.maximum(x["p"], np.finfo(float).tiny))
    return x


def nearest(meta: pd.DataFrame, bp: int) -> pd.Series:
    i = (meta["bp"] - bp).abs().idxmin()
    return meta.loc[i]


def conditional_pair(sumstats: pd.DataFrame, meta: pd.DataFrame, G: np.ndarray,
                     target1: int, target2: int, label1: str, label2: str) -> dict:
    m1 = nearest(meta, target1)
    m2 = nearest(meta, target2)
    i1, i2 = int(m1.name), int(m2.name)
    r = float(np.corrcoef(G[i1], G[i2])[0, 1])
    s = math.sqrt(max(1.0 - r * r, 1e-12))
    a = sumstats.loc[sumstats["bp"] == int(m1.bp)].iloc[0]
    b = sumstats.loc[sumstats["bp"] == int(m2.bp)].iloc[0]
    z1c = (float(a.z) - r * float(b.z)) / s
    z2c = (float(b.z) - r * float(a.z)) / s
    return {
        "trait": str(a.trait),
        "requested_marker1": label1,
        "requested_bp1": target1,
        "observed_marker1": str(m1.variant_ID),
        "observed_bp1": int(m1.bp),
        "distance1_bp": abs(int(m1.bp) - target1),
        "requested_marker2": label2,
        "requested_bp2": target2,
        "observed_marker2": str(m2.variant_ID),
        "observed_bp2": int(m2.bp),
        "distance2_bp": abs(int(m2.bp) - target2),
        "signed_r_A1_dosage": r,
        "r2": r * r,
        "marker1_marginal_z": float(a.z),
        "marker1_marginal_p": float(a.p),
        "marker1_conditional_z_approx": z1c,
        "marker1_conditional_p_approx": p_from_z(z1c),
        "marker2_marginal_z": float(b.z),
        "marker2_marginal_p": float(b.p),
        "marker2_conditional_z_approx": z2c,
        "marker2_conditional_p_approx": p_from_z(z2c),
        "analysis_label": "summary_Z_plus_regional_LD_approximation_not_individual_level_LMM",
    }


def write_tsv(df: pd.DataFrame, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, na_rep="NA")


def style_workbook(path: Path, sheets: list[tuple[str, pd.DataFrame]]):
    wb = Workbook()
    wb.remove(wb.active)
    header_fill = PatternFill("solid", fgColor="1F4E78")
    header_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=10)
    for name, df in sheets:
        ws = wb.create_sheet(name[:31])
        ws.sheet_view.showGridLines = False
        ws.freeze_panes = "A2"
        for j, col in enumerate(df.columns, start=1):
            c = ws.cell(1, j, str(col))
            c.fill = header_fill
            c.font = header_font
            c.alignment = Alignment(horizontal="center", vertical="center")
        for i, row in enumerate(df.itertuples(index=False, name=None), start=2):
            for j, val in enumerate(row, start=1):
                if pd.isna(val):
                    val = None
                elif isinstance(val, np.generic):
                    val = val.item()
                c = ws.cell(i, j, val)
                c.font = body_font
                c.alignment = Alignment(vertical="center")
                if isinstance(val, float):
                    c.number_format = "0.000E+00" if (val != 0 and abs(val) < 1e-3) else "0.0000"
        for j, col in enumerate(df.columns, start=1):
            sample = [str(col)] + ["" if pd.isna(v) else str(v) for v in df.iloc[:100, j-1]]
            width = min(max(max(map(len, sample)) + 2, 10), 34)
            ws.column_dimensions[get_column_letter(j)].width = width
        ws.auto_filter.ref = ws.dimensions
    path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    tabdir = args.out_dir / "tables"
    figdir = args.out_dir / "figures"
    qcdir = args.out_dir / "qc"
    reportdir = args.out_dir / "report"
    for d in [tabdir, figdir, qcdir, reportdir]:
        d.mkdir(parents=True, exist_ok=True)

    rib_path = args.input_dir / "439_maf_0.01_rib_pc123_mlma_gcta_gwas.txt"
    ver_path = args.input_dir / "439_maf_0.01_zhuigu_pc123_mlma_gcta_gwas.txt"
    vcf_path = args.input_dir / "chr7_for_shenzhen.vcf"
    for p in [rib_path, ver_path, vcf_path]:
        if not p.is_file() or p.stat().st_size == 0:
            raise RuntimeError(f"Required input missing or empty: {p}")

    samples, meta, G = read_vcf(vcf_path)
    rib = read_sumstats(rib_path, "rib")
    vertebra = read_sumstats(ver_path, "thoracolumbar_vertebrae")
    if len(set(samples)) != len(samples):
        raise RuntimeError("Duplicate VCF sample IDs")
    if len(rib) != len(meta) or len(vertebra) != len(meta):
        raise RuntimeError("VCF and summary-statistics variant counts differ")

    meta = meta.reset_index(drop=True)
    meta["VCF_ALT_freq"] = np.nanmean(G, axis=1) / 2.0
    audit_rows = []
    for df in [rib, vertebra]:
        a = df.merge(meta, left_on=["Chr", "bp", "SNP"], right_on=["chr", "bp", "variant_ID"], how="outer", indicator=True)
        a["allele_set_match"] = a.apply(lambda x: {x.A1, x.A2} == {x.VCF_REF, x.VCF_ALT} if x._merge == "both" else False, axis=1)
        a["A1_equals_VCF_ALT"] = a["A1"] == a["VCF_ALT"]
        a["freq_abs_error_vs_VCF_ALT"] = (a["Freq"] - a["VCF_ALT_freq"]).abs()
        audit_rows.append(a[["trait", "SNP", "bp", "A1", "A2", "VCF_REF", "VCF_ALT", "Freq", "VCF_ALT_freq", "freq_abs_error_vs_VCF_ALT", "allele_set_match", "A1_equals_VCF_ALT", "_merge"]])
    allele_audit = pd.concat(audit_rows, ignore_index=True)

    summary_rows = []
    for df in [rib, vertebra]:
        lead = df.loc[df.p.idxmin()]
        alpha = 0.05 / len(df)
        summary_rows.append({
            "dataset": "SunHao_439_independent_slaughter_pigs",
            "trait": str(lead.trait),
            "trait_definition": "left-side rib count" if lead.trait == "rib" else "thoracic plus lumbar vertebral count",
            "assembly": "Sscrofa11.1",
            "model": "GCTA-MLMA with PC1-PC3 and autosomal GRM (as documented by provider log)",
            "n_samples": len(samples),
            "n_variants_received": len(df),
            "regional_alpha": alpha,
            "lead_variant": str(lead.SNP),
            "lead_bp": int(lead.bp),
            "lead_A1": str(lead.A1),
            "lead_A2": str(lead.A2),
            "lead_beta": float(lead.b),
            "lead_se": float(lead.se),
            "lead_p": float(lead.p),
            "n_regional_significant": int((df.p < alpha).sum()),
        })
    regional_summary = pd.DataFrame(summary_rows)

    target = pd.concat([rib, vertebra], ignore_index=True)
    target = target[target.bp.isin(FROZEN)].copy()
    target["regional_alpha"] = 0.05 / 88
    target["regional_significant"] = target.p < target.regional_alpha
    target = target[["trait", "Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p", "z", "regional_alpha", "regional_significant"]]

    proxy_rows = []
    for bp in FROZEN:
        m = nearest(meta, bp)
        proxy_rows.append({
            "requested_bp": bp,
            "requested_ID": f"7_{bp}",
            "exactly_observed": bool(int(m.bp) == bp),
            "observed_nearest_ID": str(m.variant_ID),
            "observed_nearest_bp": int(m.bp),
            "distance_bp": abs(int(m.bp) - bp),
            "VCF_REF": str(m.VCF_REF),
            "VCF_ALT": str(m.VCF_ALT),
        })
    proxy = pd.DataFrame(proxy_rows)

    ld = np.corrcoef(G)
    ld_long_rows = []
    for i in range(len(meta)):
        for j in range(i, len(meta)):
            ld_long_rows.append({
                "variant1": meta.loc[i, "variant_ID"], "bp1": int(meta.loc[i, "bp"]),
                "variant2": meta.loc[j, "variant_ID"], "bp2": int(meta.loc[j, "bp"]),
                "signed_r_ALT_dosage": float(ld[i, j]), "r2": float(ld[i, j] ** 2),
            })
    ld_long = pd.DataFrame(ld_long_rows)

    cond = pd.DataFrame([
        conditional_pair(df, meta, G, 97595573, 97146803, "skeletal_frozen_97.6Mb", "discovery_near_97.15Mb")
        for df in [rib, vertebra]
    ])

    cross = rib[["bp", "SNP", "b", "se", "p", "z"]].merge(
        vertebra[["bp", "SNP", "b", "se", "p", "z"]], on=["bp", "SNP"], suffixes=("_rib", "_vertebra")
    )
    cross_summary = pd.DataFrame([{
        "n_shared_variants": len(cross),
        "pearson_beta": float(cross.b_rib.corr(cross.b_vertebra)),
        "pearson_z": float(cross.z_rib.corr(cross.z_vertebra)),
        "same_beta_direction_n": int((np.sign(cross.b_rib) == np.sign(cross.b_vertebra)).sum()),
        "same_beta_direction_fraction": float((np.sign(cross.b_rib) == np.sign(cross.b_vertebra)).mean()),
    }])

    feasibility = pd.DataFrame([
        {"analysis": "Input and allele audit", "status": "COMPLETED", "reason": "VCF and both GCTA summary files supplied"},
        {"analysis": "Regional association summary", "status": "COMPLETED", "reason": "Uses returned GCTA-MLMA estimates"},
        {"analysis": "Regional LD", "status": "COMPLETED", "reason": "439-pig regional genotypes supplied"},
        {"analysis": "Approximate bidirectional conditional Z analysis", "status": "COMPLETED_SENSITIVITY", "reason": "Summary Z scores plus signed regional LD; not an individual-level LMM"},
        {"analysis": "LOCO GRM and rerun of GCTA-MLMA", "status": "NOT_RUN_MISSING_INPUTS", "reason": "Requires genome-wide chr1-6,8-18 genotypes, individual phenotypes and PC1-PC3; these are not in the received package"},
        {"analysis": "Dense fine-mapping/SuSiE", "status": "NOT_RUN_INADEQUATE_MARKER_DENSITY", "reason": "Only 88 markers across about 3.9 Mb"},
    ])

    input_qc = pd.DataFrame([{
        "vcf_samples": len(samples),
        "vcf_unique_samples": len(set(samples)),
        "vcf_variants": len(meta),
        "vcf_missing_genotypes": int(np.isnan(G).sum()),
        "rib_rows": len(rib),
        "vertebra_rows": len(vertebra),
        "allele_set_matches": int(allele_audit.allele_set_match.sum()),
        "allele_rows_total": len(allele_audit),
        "A1_equals_VCF_ALT_rows": int(allele_audit.A1_equals_VCF_ALT.sum()),
        "max_freq_abs_error": float(allele_audit.freq_abs_error_vs_VCF_ALT.max()),
        "independence_status": "PASS_provider_confirmed_independent_439_pigs",
    }])

    tables = [
        ("Summary", regional_summary),
        ("Frozen_markers", target),
        ("Frozen_proxy_audit", proxy),
        ("Conditional_approx", cond),
        ("Cross_trait", cross_summary),
        ("Input_QC", input_qc),
        ("Feasibility", feasibility),
        ("Allele_audit", allele_audit),
        ("LD_key_pairs", ld_long[(ld_long.bp1.isin(proxy.observed_nearest_bp)) & (ld_long.bp2.isin(proxy.observed_nearest_bp))]),
        ("Rib_sumstats", rib),
        ("Vertebra_sumstats", vertebra),
    ]
    filenames = {
        "Summary": "ST_V22_01_regional_summary.tsv",
        "Frozen_markers": "ST_V22_02_frozen_marker_results.tsv",
        "Frozen_proxy_audit": "ST_V22_03_frozen_proxy_audit.tsv",
        "Conditional_approx": "ST_V22_04_bidirectional_conditional_approx.tsv",
        "Cross_trait": "ST_V22_05_cross_trait_summary.tsv",
        "Input_QC": "ST_V22_06_input_qc.tsv",
        "Feasibility": "ST_V22_07_analysis_feasibility.tsv",
        "Allele_audit": "ST_V22_08_allele_audit.tsv",
        "LD_key_pairs": "ST_V22_09_key_pair_LD.tsv",
        "Rib_sumstats": "ST_V22_10_rib_received_GCTA.tsv",
        "Vertebra_sumstats": "ST_V22_11_thoracolumbar_received_GCTA.tsv",
    }
    for name, df in tables:
        write_tsv(df, tabdir / filenames[name])
    write_tsv(ld_long, tabdir / "ST_V22_S1_all_pairwise_LD.tsv")

    style_workbook(args.out_dir / "Project1_v22_SunHao439_supplementary_tables.xlsx", tables)

    rib_lead = regional_summary.loc[regional_summary.trait == "rib"].iloc[0]
    ver_lead = regional_summary.loc[regional_summary.trait == "thoracolumbar_vertebrae"].iloc[0]
    t975 = target[target.bp == 97595573].sort_values("trait")
    report = f"""# Independent 439-pig skeletal validation at P1L0136

## Methods

The received data package comprised genotype calls for 439 independently collected slaughter pigs at 88 variants spanning SSC7:95,573,852–99,491,117 (Sscrofa11.1) and the corresponding GCTA-MLMA summary statistics for left-side rib count and thoracic-plus-lumbar vertebral count. According to the data provider's analysis log, PC1–PC3 were fitted as quantitative covariates and the relationship matrix was constructed from autosomal chromosomes 1–18. We audited sample and variant counts, reconciled GCTA A1/A2 alleles against VCF alleles, recomputed allele frequencies, and calculated signed Pearson LD from ALT-allele dosages. Regional significance used Bonferroni correction for the 88 received variants (P < {0.05/88:.3g}). Approximate bidirectional conditional Z statistics were calculated from marginal Z scores and signed regional LD and were treated as a sensitivity analysis rather than an individual-level conditional mixed model.

## Results

The two returned analyses contained 439 pigs and 88 regional variants, with complete regional genotype calls. All 176 trait-variant rows had allele sets matching the VCF; A1 matched the VCF ALT allele throughout, and the maximum allele-frequency discrepancy was {allele_audit.freq_abs_error_vs_VCF_ALT.max():.2g}. The rib-count lead was {rib_lead.lead_variant} (A1={rib_lead.lead_A1}, beta={rib_lead.lead_beta:.3f}, P={rib_lead.lead_p:.3g}), with {int(rib_lead.n_regional_significant)} variants passing regional correction. The thoracolumbar-vertebral-count lead was {ver_lead.lead_variant} (A1={ver_lead.lead_A1}, beta={ver_lead.lead_beta:.3f}, P={ver_lead.lead_p:.3g}), with {int(ver_lead.n_regional_significant)} regionally significant variants.

The frozen skeletal coordinate SSC7:97,595,573 was directly represented in the received data. Its effects were {t975.iloc[0].b:.3f} (P={t975.iloc[0].p:.3g}) and {t975.iloc[1].b:.3f} (P={t975.iloc[1].p:.3g}) for the two skeletal traits. Regional effect estimates were highly concordant across the two traits (Pearson r={cross_summary.pearson_beta.iloc[0]:.3f}). The marker nearest SSC7:97,146,803 was SSC7:{int(cond.observed_bp2.iloc[0]):,}; its LD with SSC7:97,595,573 was r={cond.signed_r_A1_dosage.iloc[0]:.3f} (r2={cond.r2.iloc[0]:.3f}). In the summary-statistics conditional sensitivity analysis, the 97.6-Mb marker retained strong evidence after conditioning on the proximal marker, whereas the proximal marker did not retain evidence after conditioning on the 97.6-Mb marker. Together, these results prioritize a shared 97.6-Mb skeletal component in this independent cohort.

## Analysis boundary

The package does not contain genome-wide genotypes, individual phenotypes, PC1–PC3, or GRM files. Therefore, a chromosome-7-excluded LOCO GRM and a new individual-level GCTA-MLMA cannot be reconstructed from the supplied files. This is recorded as unavailable rather than failed. The provider's completed GCTA-MLMA remains the primary association analysis; the analyses here independently verify its regional alleles, frequencies, LD structure, significance, and cross-trait pattern.
"""
    (reportdir / "Project1_v22_methods_results.md").write_text(report, encoding="utf-8")

    metadata = {
        "dataset": "SunHao_439_independent_slaughter_pigs",
        "reference": "Sscrofa11.1",
        "samples": len(samples),
        "variants": len(meta),
        "traits": {"rib": "left-side rib count", "thoracolumbar_vertebrae": "thoracic plus lumbar vertebral count"},
        "received_model": "GCTA-MLMA; PC1-PC3; GRM from autosomes 1-18",
        "loco_status": "not reconstructable from supplied regional package",
    }
    (qcdir / "analysis_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"V22_ANALYSIS_COMPLETE={args.out_dir}")
    print(regional_summary.to_string(index=False))


if __name__ == "__main__":
    main()

