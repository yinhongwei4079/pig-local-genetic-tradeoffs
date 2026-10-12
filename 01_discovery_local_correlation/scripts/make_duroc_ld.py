#!/usr/bin/env python3
"""Build candidate-locus LD matrices from the public 1,940-Duroc HDF5 panel.

The full 11.6M-variant matrix is never expanded.  We scan the BIM once, retain
only variants already present in each PigGTEx locus LD matrix, and read those
HDF5 rows.  Duroc PLINK A1 dosage is oriented to the PigGTEx A1 allele.
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def locate_one(root: Path, name: str) -> Path:
    hits = [p for p in root.rglob(name) if p.is_file()]
    if len(hits) != 1:
        raise RuntimeError(f"Expected exactly one {name} under {root}, found {len(hits)}: {hits[:5]}")
    return hits[0]


def norm_chr(x: object) -> str:
    s = str(x).strip().lower().removeprefix("chr")
    return s[:-2] if s.endswith(".0") else s


def read_h5_rows(ds, rows: np.ndarray, n_samples: int) -> np.ndarray:
    rows = np.asarray(rows, dtype=np.int64)
    if ds.ndim == 2:
        if ds.shape[1] == n_samples:
            return np.asarray(ds[rows, :], dtype=np.float64)
        if ds.shape[0] == n_samples:
            return np.asarray(ds[:, rows], dtype=np.float64).T
    if ds.ndim == 3:
        # Some exporters retain a singleton genotype-feature axis.
        shape = ds.shape
        sample_axes = [i for i, n in enumerate(shape) if n == n_samples]
        singleton_axes = [i for i, n in enumerate(shape) if n == 1]
        if len(sample_axes) == 1 and len(singleton_axes) >= 1:
            sa, fa = sample_axes[0], singleton_axes[0]
            va = ({0, 1, 2} - {sa, fa}).pop()
            index = [slice(None)] * 3
            index[fa] = 0
            if va == 0:
                index[0] = rows
                x = np.asarray(ds[tuple(index)], dtype=np.float64)
            else:
                # h5py supports one fancy-indexed axis; transpose afterwards.
                index[va] = rows
                x = np.asarray(ds[tuple(index)], dtype=np.float64)
            x = np.squeeze(x)
            return x if x.shape == (len(rows), n_samples) else x.T
    raise RuntimeError(f"Unsupported genotype dataset shape {ds.shape}; sample count is {n_samples}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", required=True)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--primary-ld-dir", required=True)
    ap.add_argument("--reference-bim", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--min-variants", type=int, default=100)
    args = ap.parse_args()

    data_root = Path(args.data_root)
    out_root = Path(args.out_dir)
    out_root.mkdir(parents=True, exist_ok=True)
    deep_bim = locate_one(data_root / "10_DeepAnnotation_Duroc", "whole_genome_genotype.bim")
    deep_h5 = locate_one(data_root / "10_DeepAnnotation_Duroc", "whole_genome_genotype.h5")
    sample_file = locate_one(data_root / "10_DeepAnnotation_Duroc", "whole_genome_genotype.sample")
    n_samples = sum(1 for line in sample_file.open(encoding="utf-8", errors="ignore") if line.strip())

    pairs = pd.read_csv(args.pairs, sep="\t", dtype={"chr": str})
    loci = pairs[["locus", "chr", "start", "stop"]].drop_duplicates()
    wanted: dict[str, set[str]] = {}
    all_ids: set[str] = set()
    for locus in loci.itertuples(index=False):
        snpfile = Path(args.primary_ld_dir) / locus.locus / f"{locus.locus}.snplist"
        ids = set(pd.read_csv(snpfile, header=None, dtype=str)[0]) if snpfile.exists() else set()
        wanted[locus.locus] = ids
        all_ids.update(ids)

    ref_parts = []
    for chunk in pd.read_csv(args.reference_bim, sep=r"\s+", header=None,
                             names=["chr", "id", "cm", "bp", "a1", "a2"],
                             dtype={"chr": str, "id": str}, chunksize=500_000):
        hit = chunk[chunk["id"].isin(all_ids)]
        if not hit.empty:
            ref_parts.append(hit.copy())
    ref = pd.concat(ref_parts, ignore_index=True) if ref_parts else pd.DataFrame(
        columns=["chr", "id", "cm", "bp", "a1", "a2"])
    ref["chr"] = ref["chr"].map(norm_chr)
    ref["a1"] = ref["a1"].str.upper(); ref["a2"] = ref["a2"].str.upper()
    key_to_ref = {}
    for r in ref.itertuples(index=False):
        key = (r.chr, int(r.bp), tuple(sorted((r.a1, r.a2))))
        key_to_ref[key] = (r.id, r.a1, r.a2)

    matches = []
    row_offset = 0
    for chunk in pd.read_csv(deep_bim, sep=",", header=None,
                             names=["chr", "deep_id", "cm", "bp", "a1", "a2"],
                             dtype={"chr": str, "a1": str, "a2": str}, chunksize=500_000):
        chunk["row"] = np.arange(row_offset, row_offset + len(chunk), dtype=np.int64)
        row_offset += len(chunk)
        chunk["chr"] = chunk["chr"].map(norm_chr)
        chunk["a1"] = chunk["a1"].str.upper(); chunk["a2"] = chunk["a2"].str.upper()
        for r in chunk.itertuples(index=False):
            key = (r.chr, int(r.bp), tuple(sorted((r.a1, r.a2))))
            hit = key_to_ref.get(key)
            if hit is not None:
                ref_id, ref_a1, ref_a2 = hit
                matches.append((int(r.row), ref_id, ref_a1, ref_a2, r.a1, r.a2))
    match = pd.DataFrame(matches, columns=["row", "id", "ref_a1", "ref_a2", "duroc_a1", "duroc_a2"])
    if match.empty:
        raise RuntimeError("No allele-matched DeepAnnotation/PigGTEx variants were found")
    match = match.drop_duplicates("id", keep="first").set_index("id", drop=False)

    audit = []
    with h5py.File(deep_h5, "r") as h5:
        if "Genotype" not in h5:
            raise RuntimeError(f"Dataset 'Genotype' missing; available keys: {list(h5.keys())}")
        ds = h5["Genotype"]
        for loc in loci.itertuples(index=False):
            primary_order = list(pd.read_csv(Path(args.primary_ld_dir) / loc.locus / f"{loc.locus}.snplist",
                                             header=None, dtype=str)[0])
            keep = [x for x in primary_order if x in match.index]
            locdir = out_root / loc.locus
            locdir.mkdir(parents=True, exist_ok=True)
            status = "ok" if len(keep) >= args.min_variants else "too_few_variants"
            audit.append({"locus": loc.locus, "primary_n": len(primary_order), "duroc_n": len(keep),
                          "match_fraction": len(keep) / max(1, len(primary_order)), "status": status,
                          "h5_shape": "x".join(map(str, ds.shape)), "n_samples": n_samples})
            if status != "ok":
                continue
            m = match.loc[keep].copy().sort_values("row")
            g = read_h5_rows(ds, m["row"].to_numpy(), n_samples)
            # PLINK-style matrices encode A1 dosage. Orient to PigGTEx A1.
            flip = (m["duroc_a1"].to_numpy() != m["ref_a1"].to_numpy())
            g[flip, :] = 2.0 - g[flip, :]
            g[(g < 0) | (g > 2)] = np.nan
            means = np.nanmean(g, axis=1)
            variable = np.isfinite(means) & (np.nanstd(g, axis=1) > 0)
            g = g[variable, :]; m = m.iloc[np.flatnonzero(variable)].copy(); means = means[variable]
            bad = np.isnan(g)
            if bad.any():
                g[bad] = np.take(means, np.where(bad)[0])
            ld = np.corrcoef(g)
            ld = np.nan_to_num(ld, nan=0.0, posinf=0.0, neginf=0.0)
            np.fill_diagonal(ld, 1.0)
            prefix = locdir / loc.locus
            with gzip.open(str(prefix) + ".duroc.ld.gz", "wt") as fh:
                np.savetxt(fh, ld, delimiter="\t", fmt="%.7g")
            pd.Series(m["id"].tolist()).to_csv(str(prefix) + ".duroc.snplist", index=False, header=False)
            m.reset_index(drop=True).to_csv(str(prefix) + ".duroc.variant_alignment.tsv", sep="\t", index=False)

    pd.DataFrame(audit).to_csv(out_root / "duroc_ld_audit.tsv", sep="\t", index=False)
    if not any(x["status"] == "ok" for x in audit):
        raise RuntimeError("No candidate locus retained the minimum number of Duroc LD variants")
    print(f"Duroc LD complete: {sum(x['status']=='ok' for x in audit)}/{len(audit)} loci")


if __name__ == "__main__":
    main()
