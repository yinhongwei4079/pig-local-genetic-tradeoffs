#!/usr/bin/env python3
from pathlib import Path
import argparse
import importlib.util
import pandas as pd


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--v15", type=Path, required=True)
    p.add_argument("--v13", type=Path, required=True)
    p.add_argument("--v12", type=Path, required=True)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    required = {
        "gvm_reference": a.v15 / "work/gvm/P1L0055.reference.phased.vcf.gz",
        "gvm_reference_index": a.v15 / "work/gvm/P1L0055.reference.phased.vcf.gz.tbi",
        "sv_cv": a.v15 / "results/tables/ST_V15_03_SV_imputation_CV.tsv",
        "sv_eqtl": a.v15 / "results/tables/ST_V15_02_SV_eQTL_all_locus_hits.tsv",
        "duroc_h5": a.v13 / "work/duroc_prepare/candidate_genotypes.h5",
        "duroc_index": a.v13 / "work/duroc_prepare/candidate_variant_index.tsv",
        "duroc_phenotypes": a.v13 / "work/duroc_prepare/duroc_phenotypes.tsv",
        "duroc_chr2_pcs": a.v13 / "work/duroc_pcs/loco_chr2_pcs.tsv",
        "duroc_chr2_grm": a.v13 / "work/duroc_pcs/loco_chr2_grm.npy",
        "primary_credible_sets": a.v12 / "tables/ST_V12_11_primary_credible_sets.tsv",
        "duroc_credible_sets": a.v12 / "tables/ST_V12_10_Duroc_credible_sets.tsv",
        "conditioning_variants": a.config,
    }
    rows = []
    for name, path in required.items():
        ok = path.is_file() and path.stat().st_size > 0
        rows.append({"item": name, "path": str(path), "status": "PASS" if ok else "FAIL"})
    for mod in ["numpy", "pandas", "scipy", "h5py", "openpyxl"]:
        ok = importlib.util.find_spec(mod) is not None
        rows.append({"item": f"python:{mod}", "path": "environment", "status": "PASS" if ok else "FAIL"})
    out = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    print(out.to_string(index=False))
    if (out.status != "PASS").any():
        raise SystemExit("V16_PREFLIGHT=FAIL")
    print("V16_PREFLIGHT=PASS")


if __name__ == "__main__":
    main()
