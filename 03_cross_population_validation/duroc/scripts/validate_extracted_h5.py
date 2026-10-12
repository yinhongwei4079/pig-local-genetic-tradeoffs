#!/usr/bin/env python3
import argparse

import h5py
import numpy as np
import pandas as pd


def check(h5_path, index_path, samples):
    idx = pd.read_csv(index_path, sep="\t").sort_values("row_index").row_index.to_numpy(np.int64)
    with h5py.File(h5_path, "r") as h5:
        if not {"Genotype", "row_index", "sample"}.issubset(h5.keys()):
            raise RuntimeError(f"Missing datasets in {h5_path}: {list(h5.keys())}")
        observed = h5["row_index"][:]
        hs = [x.decode() if isinstance(x, bytes) else str(x) for x in h5["sample"][:]]
        if h5["Genotype"].shape != (len(idx), len(samples)):
            raise RuntimeError(f"Shape mismatch for {h5_path}: {h5['Genotype'].shape}")
        if not np.array_equal(observed, idx):
            raise RuntimeError(f"BIM row indices do not match for {h5_path}")
        if hs != samples:
            raise RuntimeError(f"Sample order does not match for {h5_path}")
    print(f"EXTRACTED_H5_PASS file={h5_path} rows={len(idx)} samples={len(samples)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-h5", required=True)
    ap.add_argument("--background-h5", required=True)
    ap.add_argument("--candidate-index", required=True)
    ap.add_argument("--background-index", required=True)
    ap.add_argument("--sample", required=True)
    args = ap.parse_args()
    samples = pd.read_csv(args.sample, header=None, dtype=str).iloc[:, 0].tolist()
    check(args.candidate_h5, args.candidate_index, samples)
    check(args.background_h5, args.background_index, samples)


if __name__ == "__main__":
    main()
