#!/usr/bin/env python3
import argparse
import re
from pathlib import Path
import numpy as np
import pandas as pd


def read_bim(path):
    with open(path, "rb") as fh:
        first = fh.readline()
    # The public DeepAnnotation BIM is comma-delimited; use pandas' C parser
    # instead of a Python regular-expression parser for 11.6 million rows.
    sep = "," if b"," in first else r"\s+"
    x = pd.read_csv(path, sep=sep, engine="c", header=None, comment="#")
    if x.shape[1] < 6:
        raise ValueError(f"BIM requires >=6 columns, observed {x.shape[1]}")
    x = x.iloc[:, :6]
    x.columns = ["chr", "snp", "cm", "pos", "a1", "a2"]
    x["chr"] = x["chr"].astype(str).str.replace("chr", "", regex=False)
    x["pos"] = pd.to_numeric(x["pos"], errors="raise").astype("int64")
    # The DeepAnnotation BIM publishes '.' in column 2.  Construct a stable,
    # allele-aware identifier used by the accompanying annotation resources.
    # Retain the publisher column for provenance rather than silently losing it.
    x["publisher_snp_id"] = x["snp"].astype(str)
    x["snp"] = (x["chr"] + "_" + x["pos"].astype(str) + "_" +
                x["a1"].astype(str) + "_" + x["a2"].astype(str))
    if x["snp"].duplicated().any():
        dup = int(x["snp"].duplicated(keep=False).sum())
        raise RuntimeError(f"Constructed variant IDs are not unique: {dup} rows")
    x["row_index"] = np.arange(len(x), dtype=np.int64)
    return x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deep-dir", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--background-target", type=int, default=100000)
    ap.add_argument("--h5-chunk-rows", type=int, default=23170)
    ap.add_argument("--background-chunks-per-chr", type=int, default=2)
    args = ap.parse_args()
    d, out = Path(args.deep_dir), Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    bim = read_bim(d / "whole_genome_genotype.bim")
    loci = pd.read_csv(args.loci, sep="\t", dtype={"chr": str}, keep_default_na=False)

    gs = pd.read_csv(d / "whole_genome_genotype.sample", header=None, names=["sample"], dtype=str)
    ps = pd.read_csv(d / "Duroc_pork_production_traits.sample", header=None, names=["sample"], dtype=str)
    trait_text = (d / "Duroc_pork_production_traits.txt").read_text(encoding="utf-8").strip()
    trait_names = [x for x in re.split(r"[\s,]+", trait_text) if x]
    if trait_names != ["BF", "LMD", "LMP"]:
        raise RuntimeError(f"Unexpected phenotype labels/order: {trait_names}")
    ph = pd.read_csv(d / "Duroc_pork_production_traits.pheno", header=None,
                     names=trait_names)
    if len(gs) != 1940 or len(ps) != len(ph) or not gs["sample"].equals(ps["sample"]):
        raise RuntimeError("Genotype/phenotype sample order mismatch")
    phe = pd.concat([gs, ph], axis=1)
    phe.insert(0, "FID", phe["sample"])
    phe.rename(columns={"sample": "IID"}, inplace=True)
    phe.to_csv(out / "duroc_phenotypes.tsv", sep="\t", index=False)

    selected = []
    for r in loci.to_dict("records"):
        hit = bim[(bim.chr == str(r["chr"])) & (bim.pos >= int(r["start"])) &
                  (bim.pos <= int(r["stop"]))].copy()
        hit["locus"] = r["locus"]
        hit["duroc_trait1"] = r["duroc_trait1"]
        hit["duroc_trait2"] = r["duroc_trait2"]
        if r["duroc_trait1"] != "NA":
            selected.append(hit)
    selected = pd.concat(selected, ignore_index=True)
    selected.to_csv(out / "candidate_variant_index.tsv", sep="\t", index=False)

    auto = bim[pd.to_numeric(bim.chr, errors="coerce").between(1, 18)].copy()
    auto["h5_chunk"] = auto.row_index // args.h5_chunk_rows
    selected_bg = []
    total_blocks = 18 * args.background_chunks_per_chr
    per_block = max(1000, args.background_target // total_blocks)
    for chrom in map(str, range(1, 19)):
        xc = auto[auto.chr == chrom]
        chunks = np.sort(xc.h5_chunk.unique())
        if len(chunks) < args.background_chunks_per_chr:
            raise RuntimeError(f"Too few HDF5 chunks on chromosome {chrom}")
        positions = np.linspace(0, len(chunks) - 1, args.background_chunks_per_chr + 2)[1:-1]
        for ci in chunks[np.rint(positions).astype(int)]:
            block = xc[xc.h5_chunk == ci]
            take = min(per_block, len(block))
            ii = np.linspace(0, len(block) - 1, take).astype(int)
            selected_bg.append(block.iloc[np.unique(ii)])
    bg = pd.concat(selected_bg, ignore_index=True).sort_values("row_index")
    bg.to_csv(out / "background_variant_index.tsv", sep="\t", index=False)

    summary = pd.DataFrame({
        "metric": ["n_samples", "n_bim_variants", "n_candidate_variants", "n_background_requested"],
        "value": [len(gs), len(bim), len(selected), len(bg)]
    })
    summary.to_csv(out / "duroc_input_qc.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
