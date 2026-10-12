#!/usr/bin/env python3
import argparse
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd


def read_ids(path):
    if not Path(path).is_file(): return set()
    return set(pd.read_csv(path, header=None, dtype=str).iloc[:, 0].str.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--deep-dir", required=True)
    ap.add_argument("--candidate-index", required=True)
    ap.add_argument("--credible-sets", required=True)
    ap.add_argument("--duroc-assoc", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    d = Path(args.deep_dir)
    meta = pd.read_csv(args.candidate_index, sep="\t")
    cs = pd.read_csv(args.credible_sets, sep="\t")
    assoc = pd.read_csv(args.duroc_assoc, sep="\t")
    assoc = assoc[(assoc.scale == "raw") & (assoc.groupby(["locus", "trait"]).p.transform("min") == assoc.p)]
    ids = set(cs.SNP.astype(str)) | set(assoc.snp.astype(str))
    v = meta[meta.snp.astype(str).isin(ids)].copy()
    v["variant_id"] = v.snp.astype(str)
    v["variant_id_reverse"] = (v.chr.astype(str) + "_" + v.pos.astype(str) + "_" +
                               v.a2.astype(str) + "_" + v.a1.astype(str))
    for k in ["I", "II", "III", "IV", "V"]:
        keep = read_ids(d / f"Disjoint_SNP_classes_{k}.keepList")
        v[f"functional_class_{k}"] = v.variant_id.isin(keep) | v.variant_id_reverse.isin(keep)

    beds = []
    bed_root = d / "conserved_regulatory_element" / "conserved_regulatory_element"
    if not bed_root.exists() and (d / "conserved_regulatory_element.zip").exists():
        with zipfile.ZipFile(d / "conserved_regulatory_element.zip") as z:
            z.extractall(d / "conserved_regulatory_element")
    for p in bed_root.glob("*.bed"):
        x = pd.read_csv(p, sep="\t", header=None, names=["chr", "start", "end", "tissues"])
        x["element_class"] = p.stem.replace("All_", "").replace("_PigCoords", "")
        x["chr"] = x.chr.astype(str).str.replace("chr", "", regex=False)
        beds.append(x)
    v["conserved_element"] = ""
    v["conserved_tissues"] = ""
    if beds:
        bed = pd.concat(beds, ignore_index=True)
        for i, r in v.iterrows():
            # BED is 0-based, half-open; BIM positions are 1-based.
            h = bed[(bed.chr == str(r.chr)) & (bed.start < int(r.pos)) & (bed.end >= int(r.pos))]
            v.at[i, "conserved_element"] = ";".join(sorted(set(h.element_class)))
            v.at[i, "conserved_tissues"] = ";".join(sorted(set(h.tissues.astype(str))))

    rf = pd.read_csv(d / "RNAfold_variant.mfe")
    rf["chr"] = rf.chr.astype(str).str.replace("chr", "", regex=False)
    rf["variant_key"] = rf.chr + "_" + rf.pos.astype(str) + "_" + rf.ref + "_" + rf.alt
    rf["rnafold_delta_mfe"] = rf.altEne - rf.refEne
    v = v.merge(rf[["variant_key", "rnafold_delta_mfe"]], left_on="variant_id", right_on="variant_key", how="left")
    v["is_primary_credible_set"] = v.variant_id.isin(set(cs.SNP.astype(str)))
    v["is_duroc_lead"] = v.variant_id.isin(set(assoc.snp.astype(str)))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    v.drop(columns=["variant_key"], errors="ignore").to_csv(args.out, sep="\t", index=False)
    print(f"FUNCTIONAL_VARIANT_ANNOTATION_COMPLETE rows={len(v)}")


if __name__ == "__main__":
    main()
