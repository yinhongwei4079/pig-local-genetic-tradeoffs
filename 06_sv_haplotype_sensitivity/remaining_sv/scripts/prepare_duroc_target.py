#!/usr/bin/env python3
"""Build an allele-audited Duroc target VCF for any configured locus.

The publisher did not state whether the HDF5 dosage counts BIM A1 or A2.
We therefore compare thousands of matched SNP allele frequencies with the GVM
reference under both global conventions and accept only a clearly superior
orientation. No effect direction is inferred from an undocumented convention.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def clean_matrix(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    finite = x[np.isfinite(x)]
    if not finite.size:
        raise RuntimeError("Duroc HDF5 contains no finite genotypes")
    if finite.min() >= -1.01 and finite.max() <= 1.01 and finite.min() < -0.1:
        x = x + 1.0
    x[(x < -0.1) | (x > 2.1)] = np.nan
    integer_fraction = np.mean(~np.isfinite(x) | (np.abs(x - np.rint(x)) < 0.05))
    if integer_fraction < 0.99:
        raise RuntimeError(f"Genotypes are not hard calls: integer_fraction={integer_fraction:.6f}")
    return np.where(np.isfinite(x), np.rint(x), np.nan)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--candidate-h5", type=Path, required=True)
    p.add_argument("--candidate-index", type=Path, required=True)
    p.add_argument("--reference-sites", type=Path, required=True)
    p.add_argument("--locus", required=True)
    p.add_argument("--chr", required=True)
    p.add_argument("--out-vcf", type=Path, required=True)
    p.add_argument("--out-qc", type=Path, required=True)
    p.add_argument("--out-map", type=Path, required=True)
    p.add_argument("--min-markers", type=int, default=1000)
    a = p.parse_args()

    meta = pd.read_csv(a.candidate_index, sep="\t", dtype={"chr": str})
    meta = meta.sort_values("row_index").reset_index(drop=True)
    meta["h5_index"] = np.arange(len(meta), dtype=np.int64)
    meta = meta.loc[meta.locus.astype(str).eq(a.locus)].copy()
    if meta.empty:
        raise RuntimeError(f"No Duroc HDF5 variants for {a.locus}")

    ref = pd.read_csv(
        a.reference_sites, sep="\t", header=None,
        names=["chr_ref", "pos", "ref_id", "ref", "alt", "ref_af"],
        dtype={"chr_ref": str, "ref_id": str, "ref": str, "alt": str}
    )
    ref["pos"] = pd.to_numeric(ref.pos, errors="coerce")
    ref["ref_af"] = pd.to_numeric(ref.ref_af, errors="coerce")
    ref["chr_clean"] = ref.chr_ref.astype(str).str.replace("chr", "", regex=False)
    ref = ref.loc[
        ref.chr_clean.eq(str(a.chr).replace("chr", ""))
        &
        ref.pos.notna()
        & ref.ref.str.fullmatch("[ACGT]", na=False)
        & ref.alt.str.fullmatch("[ACGT]", na=False)
        & ~ref.ref_id.str.startswith("pp_", na=False)
    ].copy()
    ref["pos"] = ref.pos.astype("int64")
    ref = ref.drop_duplicates("pos", keep=False)

    meta["a1"] = meta.a1.astype(str).str.upper()
    meta["a2"] = meta.a2.astype(str).str.upper()
    m = meta.merge(ref, on="pos", how="inner", validate="one_to_one")
    m = m.loc[
        ((m.a1 == m.ref) & (m.a2 == m.alt))
        | ((m.a1 == m.alt) & (m.a2 == m.ref))
    ].sort_values("pos").reset_index(drop=True)
    if len(m) < a.min_markers:
        raise RuntimeError(f"Only {len(m)} allele-matched SNPs; require >= {a.min_markers}")

    indices = m.h5_index.astype(int).to_numpy()
    order = np.argsort(indices)
    with h5py.File(a.candidate_h5, "r") as h:
        samples = [x.decode() if isinstance(x, bytes) else str(x) for x in h["sample"][:]]
        g_sorted = np.asarray(h["Genotype"][indices[order], :], dtype=float)
    restore = np.empty_like(order)
    restore[order] = np.arange(len(order))
    g = clean_matrix(g_sorted[restore, :])
    raw_af = np.nanmean(g, axis=1) / 2.0

    a1_is_alt = (m.a1.to_numpy() == m.alt.to_numpy())
    af_if_a1 = np.where(a1_is_alt, raw_af, 1.0 - raw_af)
    af_if_a2 = 1.0 - af_if_a1
    usable = np.isfinite(m.ref_af.to_numpy()) & np.isfinite(raw_af)
    if usable.sum() < a.min_markers:
        raise RuntimeError(f"Only {usable.sum()} SNPs have reference AF; require >= {a.min_markers}")
    raf = m.ref_af.to_numpy(float)[usable]
    mae_a1 = float(np.median(np.abs(af_if_a1[usable] - raf)))
    mae_a2 = float(np.median(np.abs(af_if_a2[usable] - raf)))
    rho_a1 = float(spearmanr(af_if_a1[usable], raf).statistic)
    rho_a2 = float(spearmanr(af_if_a2[usable], raf).statistic)
    if mae_a1 < mae_a2:
        convention, best_mae, other_mae, best_rho = "A1", mae_a1, mae_a2, rho_a1
    else:
        convention, best_mae, other_mae, best_rho = "A2", mae_a2, mae_a1, rho_a2
    if not (best_mae < 0.30 and other_mae - best_mae >= 0.03 and best_rho > 0):
        raise RuntimeError(
            "HDF5 counted allele cannot be resolved safely: "
            f"mae_A1={mae_a1:.5f} mae_A2={mae_a2:.5f} rho_A1={rho_a1:.5f} rho_A2={rho_a2:.5f}"
        )

    if convention == "A1":
        alt_dosage = np.where(a1_is_alt[:, None], g, 2.0 - g)
    else:
        a2_is_alt = (m.a2.to_numpy() == m.alt.to_numpy())
        alt_dosage = np.where(a2_is_alt[:, None], g, 2.0 - g)

    a.out_vcf.parent.mkdir(parents=True, exist_ok=True)
    with a.out_vcf.open("w", encoding="utf-8", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=Project1_v17_allele_audited_Duroc_HDF5\n")
        out.write(f"##contig=<ID={a.chr}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Hard-called genotype; ALT coding aligned to GVM reference">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for i, row in m.iterrows():
            cells = []
            for d in alt_dosage[i]:
                if not np.isfinite(d): cells.append("./.")
                elif int(d) == 0: cells.append("0/0")
                elif int(d) == 1: cells.append("0/1")
                elif int(d) == 2: cells.append("1/1")
                else: cells.append("./.")
            out.write(
                f"{a.chr}\t{int(row.pos)}\t{row.ref_id}\t{row.ref}\t{row.alt}\t.\tPASS\t.\tGT\t"
                + "\t".join(cells) + "\n"
            )

    m.assign(h5_counted_allele=convention).to_csv(a.out_map, sep="\t", index=False)
    qc = pd.DataFrame([{
        "locus": a.locus, "matched_markers": len(m), "af_markers": int(usable.sum()),
        "inferred_h5_counted_bim_allele": convention,
        "median_abs_af_error_A1": mae_a1, "median_abs_af_error_A2": mae_a2,
        "spearman_A1": rho_a1, "spearman_A2": rho_a2,
        "orientation_margin": other_mae - best_mae, "status": "PASS"
    }])
    qc.to_csv(a.out_qc, sep="\t", index=False)
    print(qc.to_string(index=False))
    print(f"DUROC_TARGET_VCF_COMPLETE markers={len(m)} samples={len(samples)} convention={convention}")


if __name__ == "__main__":
    main()
