#!/usr/bin/env python3
import argparse
from pathlib import Path
import h5py
import numpy as np
import pandas as pd


def orient_dataset(ds, n_variants, n_samples):
    if ds.ndim != 2:
        raise ValueError(f"Expected 2-D whole-genome Genotype dataset, observed {ds.shape}")
    if ds.shape == (n_variants, n_samples):
        return "variant_sample"
    if ds.shape == (n_samples, n_variants):
        return "sample_variant"
    raise ValueError(f"HDF5 shape {ds.shape} is incompatible with BIM={n_variants}, samples={n_samples}")


def extract(ds, indices, orientation, out_path, sample_names, block=23170):
    indices = np.asarray(indices, dtype=np.int64)
    out_path = Path(out_path)
    temporary = out_path.with_name(out_path.name + ".partial")
    with h5py.File(temporary, "w") as fo:
        out = fo.create_dataset("Genotype", (len(indices), len(sample_names)), dtype="f4",
                                chunks=(min(block, max(1, len(indices))), len(sample_names)),
                                compression="gzip", compression_opts=2)
        fo.create_dataset("row_index", data=indices)
        fo.create_dataset("sample", data=np.asarray(sample_names, dtype="S"))
        if ds.chunks:
            source_chunk_rows = ds.chunks[0] if orientation == "variant_sample" else ds.chunks[1]
        else:
            source_chunk_rows = block
        group = indices // source_chunk_rows
        boundaries = np.r_[0, np.flatnonzero(np.diff(group)) + 1, len(indices)]
        for gi, (j, hi) in enumerate(zip(boundaries[:-1], boundaries[1:])):
            ix = indices[j:hi]
            # h5py fancy indices must be increasing; input tables are sorted by BIM row.
            if orientation == "variant_sample":
                x = ds[ix, :]
            else:
                x = ds[:, ix].T
            out[j:hi, :] = np.asarray(x, dtype=np.float32)
            if gi == 0 or hi == len(indices) or gi % 5 == 0:
                print(f"EXTRACT_PROGRESS file={Path(out_path).name} rows={j + len(ix)}/{len(indices)}",
                      flush=True)
    temporary.replace(out_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5", required=True)
    ap.add_argument("--bim", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--candidate-index", required=True)
    ap.add_argument("--background-index", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    n_variants = sum(1 for _ in open(args.bim, "rb"))
    samples = pd.read_csv(args.sample, header=None, dtype=str).iloc[:, 0].tolist()
    cand = pd.read_csv(args.candidate_index, sep="\t").sort_values("row_index")
    bg = pd.read_csv(args.background_index, sep="\t").sort_values("row_index")
    with h5py.File(args.h5, "r") as f:
        if "Genotype" not in f:
            raise KeyError(f"HDF5 keys={list(f.keys())}; required key Genotype")
        ds = f["Genotype"]
        orientation = orient_dataset(ds, n_variants, len(samples))
        extract(ds, cand.row_index, orientation, out / "candidate_genotypes.h5", samples)
        extract(ds, bg.row_index, orientation, out / "background_genotypes.h5", samples)
    pd.DataFrame({"metric": ["h5_orientation", "candidate_rows", "background_rows"],
                  "value": [orientation, len(cand), len(bg)]}).to_csv(
        out / "h5_extraction_qc.tsv", sep="\t", index=False)
    print(f"EXTRACTION_COMPLETE orientation={orientation} candidate={len(cand)} background={len(bg)}")


if __name__ == "__main__":
    main()
