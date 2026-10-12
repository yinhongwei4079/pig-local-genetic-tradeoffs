#!/usr/bin/env python3
"""Build an allele-audited Duroc target VCF for any configured locus.

The publisher did not state whether the HDF5 dosage counts BIM A1 or A2.
We therefore compare thousands of matched SNP allele frequencies with the GVM
reference under both global conventions and accept only a clearly superior
orientation. No effect direction is inferred from an undocumented convention.
"""
from __future__ import annotations
import argparse
import re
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


def resolve_required_anchor(meta_locus: pd.DataFrame, meta_all: pd.DataFrame, chrom: str, pos: int):
    """Resolve one exact coordinate without substituting a proxy variant."""
    chrom_clean = str(chrom).replace("chr", "")

    def exact_coordinate(frame: pd.DataFrame) -> pd.DataFrame:
        numeric_pos = pd.to_numeric(frame["pos"], errors="coerce")
        keep = numeric_pos.eq(pos)
        if "chr" in frame.columns:
            frame_chr = frame["chr"].astype(str).str.replace("chr", "", regex=False)
            keep &= frame_chr.eq(chrom_clean)
        return frame.loc[keep].drop_duplicates("h5_index")

    hit = exact_coordinate(meta_locus)
    if len(hit) == 1:
        return hit.iloc[0].copy(), "configured_locus_exact_coordinate"
    if len(hit) > 1:
        raise RuntimeError(f"Required anchor {chrom}:{pos} has {len(hit)} locus-level HDF5 rows")

    hit = exact_coordinate(meta_all)
    if len(hit) == 1:
        return hit.iloc[0].copy(), "global_index_exact_coordinate"
    if len(hit) > 1:
        raise RuntimeError(f"Required anchor {chrom}:{pos} has {len(hit)} global exact-coordinate HDF5 rows")

    # Some public index releases encode the exact coordinate only inside a
    # compound marker ID (for example chr2:142887998:SG).  Search string
    # columns using digit boundaries, still requiring a unique HDF5 row and
    # the requested chromosome when a chromosome column is available.
    token = re.compile(rf"(?<!\d){pos}(?!\d)")
    keep = pd.Series(False, index=meta_all.index)
    matched_columns = []
    for column in meta_all.columns:
        if column in {"pos", "row_index", "h5_index"}:
            continue
        if pd.api.types.is_object_dtype(meta_all[column]) or pd.api.types.is_string_dtype(meta_all[column]):
            this = meta_all[column].astype(str).str.contains(token, na=False)
            if this.any():
                keep |= this
                matched_columns.append(column)
    if "chr" in meta_all.columns:
        frame_chr = meta_all["chr"].astype(str).str.replace("chr", "", regex=False)
        keep &= frame_chr.eq(chrom_clean)
    hit = meta_all.loc[keep].drop_duplicates("h5_index")
    if len(hit) == 1:
        return hit.iloc[0].copy(), "global_index_compound_id:" + ",".join(matched_columns)
    raise RuntimeError(
        f"Required anchor {chrom}:{pos} cannot be uniquely resolved in the HDF5 index; "
        f"exact_rows=0 compound_id_rows={len(hit)} matched_columns={matched_columns}"
    )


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
    p.add_argument("--required-positions", default="")
    p.add_argument("--min-markers", type=int, default=1000)
    a = p.parse_args()

    meta_all = pd.read_csv(a.candidate_index, sep="\t", dtype={"chr": str})
    meta_all = meta_all.sort_values("row_index").reset_index(drop=True)
    meta_all["h5_index"] = np.arange(len(meta_all), dtype=np.int64)
    meta_all["a1"] = meta_all.a1.astype(str).str.upper()
    meta_all["a2"] = meta_all.a2.astype(str).str.upper()
    meta = meta_all.loc[meta_all.locus.astype(str).eq(a.locus)].copy()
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

    records = []
    for i, row in m.iterrows():
        records.append({
            "pos": int(row.pos), "id": str(row.ref_id), "ref": str(row.ref),
            "alt": str(row.alt), "dosage": alt_dosage[i],
            "source": "GVM_reference_matched"
        })

    required = sorted({int(x) for x in str(a.required_positions).split(",") if x.strip()})
    present = {int(x) for x in m.pos}
    missing_required = [x for x in required if x not in present]
    extra_meta = []
    reference_only = []
    if missing_required:
        for pos in missing_required:
            try:
                row, resolution = resolve_required_anchor(meta, meta_all, a.chr, pos)
            except RuntimeError as h5_error:
                ref_hit = ref.loc[ref.pos.eq(pos)].drop_duplicates("pos")
                if len(ref_hit) == 1:
                    rr = ref_hit.iloc[0]
                    reference_only.append({
                        "pos": int(pos), "id": str(rr.ref_id), "ref": str(rr.ref),
                        "alt": str(rr.alt), "source": "required_GVM_reference_only_anchor"
                    })
                    continue
                raise RuntimeError(
                    f"{h5_error}; exact GVM reference rows for {a.chr}:{pos}={len(ref_hit)}"
                ) from h5_error
            if not (len(str(row.a1)) == 1 and len(str(row.a2)) == 1 and str(row.a1) in set("ACGT") and str(row.a2) in set("ACGT") and row.a1 != row.a2):
                raise RuntimeError(f"Required anchor {a.locus}:{pos} is not a biallelic SNP")
            extra_meta.append((row, resolution, pos))
        if extra_meta:
            extra_indices = np.asarray([int(x[0].h5_index) for x in extra_meta], dtype=int)
            extra_order = np.argsort(extra_indices)
            with h5py.File(a.candidate_h5, "r") as h:
                extra_sorted = np.asarray(h["Genotype"][extra_indices[extra_order], :], dtype=float)
            extra_restore = np.empty_like(extra_order)
            extra_restore[extra_order] = np.arange(len(extra_order))
            extra_g = clean_matrix(extra_sorted[extra_restore, :])
            for i, (row, resolution, requested_pos) in enumerate(extra_meta):
                if convention == "A1":
                    ref_allele, alt_allele = str(row.a2), str(row.a1)
                else:
                    ref_allele, alt_allele = str(row.a1), str(row.a2)
                records.append({
                    "pos": int(requested_pos),
                    "id": f"{a.chr}_{int(requested_pos)}_{ref_allele}_{alt_allele}",
                    "ref": ref_allele, "alt": alt_allele, "dosage": extra_g[i],
                    "source": "required_Duroc_study_only_anchor:" + resolution
                })
    records.sort(key=lambda x: x["pos"])
    retained_required = (
        {r["pos"] for r in records} | {r["pos"] for r in reference_only}
    ).intersection(required)
    if set(required) != retained_required:
        raise RuntimeError(f"Required anchors not retained: {sorted(set(required)-retained_required)}")

    a.out_vcf.parent.mkdir(parents=True, exist_ok=True)
    with a.out_vcf.open("w", encoding="utf-8", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##source=Project1_v18_allele_audited_Duroc_HDF5_with_required_study_markers\n")
        out.write(f"##contig=<ID={a.chr}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Hard-called genotype; ALT coding aligned to GVM reference">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for row in records:
            cells = []
            for d in row["dosage"]:
                if not np.isfinite(d): cells.append("./.")
                elif int(d) == 0: cells.append("0/0")
                elif int(d) == 1: cells.append("0/1")
                elif int(d) == 2: cells.append("1/1")
                else: cells.append("./.")
            out.write(
                f"{a.chr}\t{row['pos']}\t{row['id']}\t{row['ref']}\t{row['alt']}\t.\tPASS\t.\tGT\t"
                + "\t".join(cells) + "\n"
            )

    map_rows = [{k: r[k] for k in ("pos", "id", "ref", "alt", "source")} for r in records]
    map_rows.extend(reference_only)
    pd.DataFrame(map_rows).sort_values("pos").assign(
        locus=a.locus, h5_counted_allele=convention
    ).to_csv(a.out_map, sep="\t", index=False)
    qc = pd.DataFrame([{
        "locus": a.locus, "matched_markers": len(m), "af_markers": int(usable.sum()),
        "inferred_h5_counted_bim_allele": convention,
        "median_abs_af_error_A1": mae_a1, "median_abs_af_error_A2": mae_a2,
        "spearman_A1": rho_a1, "spearman_A2": rho_a2,
        "orientation_margin": other_mae - best_mae,
        "required_anchor_n": len(required),
        "required_anchor_retained_n": len(retained_required),
        "study_only_required_anchor_n": len(extra_meta),
        "reference_only_required_anchor_n": len(reference_only),
        "status": "PASS"
    }])
    qc.to_csv(a.out_qc, sep="\t", index=False)
    print(qc.to_string(index=False))
    print(
        f"DUROC_TARGET_VCF_COMPLETE markers={len(records)} samples={len(samples)} "
        f"convention={convention} study_only_required={len(extra_meta)} "
        f"reference_only_required={len(reference_only)}"
    )


if __name__ == "__main__":
    main()
