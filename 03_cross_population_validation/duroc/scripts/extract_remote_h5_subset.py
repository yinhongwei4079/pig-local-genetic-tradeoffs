#!/usr/bin/env python3
import argparse
from pathlib import Path

import h5py
import pandas as pd

from extract_h5_genotypes import extract, orient_dataset
from probe_remote_h5 import HTTPRangeReader


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--size", type=int, required=True)
    ap.add_argument("--ip", default="137.138.153.219")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--candidate-index", required=True)
    ap.add_argument("--background-index", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    samples = pd.read_csv(args.sample, header=None, dtype=str).iloc[:, 0].tolist()
    cand = pd.read_csv(args.candidate_index, sep="\t").sort_values("row_index")
    bg = pd.read_csv(args.background_index, sep="\t").sort_values("row_index")
    cand.to_csv(out / "candidate_variant_index.tsv", sep="\t", index=False)
    bg.to_csv(out / "background_variant_index.tsv", sep="\t", index=False)
    reader = HTTPRangeReader(args.url, args.size, args.ip)
    with h5py.File(reader, "r") as h5:
        ds = h5["Genotype"]
        orientation = orient_dataset(ds, 11633164, len(samples))
        extract(ds, cand.row_index, orientation, out / "candidate_genotypes.h5", samples)
        extract(ds, bg.row_index, orientation, out / "background_genotypes.h5", samples)
    qc = pd.DataFrame({
        "metric": ["source_url", "source_ip", "source_bytes", "source_declared_md5", "source_dataset", "source_h5_chunks",
                   "orientation", "candidate_rows", "background_rows", "range_bytes_downloaded"],
        "value": [args.url, args.ip, args.size, "0b9693f8f710e57fb7b43fce39e443c1", "/Genotype", "23170x1940",
                  orientation, len(cand), len(bg), reader.bytes_downloaded]
    })
    qc.to_csv(out / "remote_range_extraction_qc.tsv", sep="\t", index=False)
    print(qc.to_string(index=False))


if __name__ == "__main__":
    main()
