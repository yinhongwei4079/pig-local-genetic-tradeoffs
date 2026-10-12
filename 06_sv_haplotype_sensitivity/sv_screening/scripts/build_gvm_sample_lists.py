#!/usr/bin/env python3
from __future__ import annotations
import argparse
import re
from pathlib import Path
import numpy as np
import pandas as pd


def norm(x) -> str:
    return re.sub(r"[^A-Za-z0-9]", "", str(x)).upper()


def vcf_aliases(x) -> set[str]:
    """Return identifiers used by the released GVM SV VCF and MOESM3.

    The GVM001445 SV VCF prefixes all sample names with ``sv`` whereas
    MOESM3 stores the unprefixed identifiers.  One public VCF label, svMS,
    is an abbreviated form of the MOESM3 identifier MSjxau.
    """
    value = norm(x)
    aliases = {value}
    if value.startswith("SV") and len(value) > 2:
        aliases.add(value[2:])
    if value == "SVMS":
        aliases.add("MSJXAU")
    return {x for x in aliases if x and x != "NAN"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", type=Path, required=True)
    ap.add_argument("--vcf-samples", type=Path, required=True)
    ap.add_argument("--target-samples", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20260918)
    a = ap.parse_args()
    meta = pd.read_excel(a.metadata, header=1)
    required = {"ID", "Breed", "Group", "NCBI/CNCB Sample ID"}
    if not required.issubset(meta.columns):
        raise RuntimeError(f"metadata columns changed: {list(meta.columns)}")
    samples = [x.strip() for x in a.vcf_samples.read_text().splitlines() if x.strip()]
    lookup = {}
    for i, row in meta.iterrows():
        for col in ("ID", "NCBI/CNCB Sample ID"):
            key = norm(row[col])
            if key and key != "NAN":
                lookup[key] = i
    rows = []
    for sample in samples:
        hits = {lookup[key] for key in vcf_aliases(sample) if key in lookup}
        if len(hits) > 1:
            raise RuntimeError(f"ambiguous metadata matches for VCF sample {sample}: {sorted(hits)}")
        idx = next(iter(hits), None)
        if idx is None:
            rows.append({"vcf_sample": sample, "metadata_match": False, "ID": "", "Breed": "", "Group": "", "NCBI_ID": ""})
        else:
            row = meta.loc[idx]
            rows.append({"vcf_sample": sample, "metadata_match": True, "ID": row.ID, "Breed": row.Breed, "Group": row.Group, "NCBI_ID": row["NCBI/CNCB Sample ID"]})
    audit = pd.DataFrame(rows)
    audit["outgroup"] = audit.Group.astype(str).str.strip().str.lower().eq("outgroups")
    pure_largewhite = {"LARGEWHITE", "SWISSLARGEWHITE", "FRENCHLARGEWHITE", "USLARGEWHITE", "YORKSHIRE"}
    audit["largewhite"] = audit.Breed.map(norm).isin(pure_largewhite)
    target_norm = set()
    if a.target_samples and a.target_samples.exists():
        for line in a.target_samples.read_text().splitlines():
            if line.strip():
                target_norm.update(vcf_aliases(line.split()[-1]))
    audit["target_id_overlap"] = (
        audit.vcf_sample.map(lambda x: bool(vcf_aliases(x) & target_norm))
        | audit.ID.map(norm).isin(target_norm)
        | audit.NCBI_ID.map(norm).isin(target_norm)
    )
    audit["reference_eligible"] = audit.metadata_match & ~audit.outgroup & ~audit.target_id_overlap
    a.out_dir.mkdir(parents=True, exist_ok=True)
    audit.to_csv(a.out_dir / "gvm_sample_audit.tsv", sep="\t", index=False)
    breed_counts = (
        audit.loc[audit.metadata_match, "Breed"]
        .fillna("<missing>")
        .astype(str)
        .value_counts(dropna=False)
        .rename_axis("Breed")
        .reset_index(name="n_vcf_samples")
    )
    breed_counts.to_csv(a.out_dir / "gvm_vcf_breed_counts.tsv", sep="\t", index=False)
    for name, mask in {
        "pigs.keep": audit.reference_eligible,
        "outgroups.remove": audit.outgroup,
        "largewhite.keep": audit.reference_eligible & audit.largewhite,
        "target_overlap.remove": audit.target_id_overlap,
    }.items():
        (a.out_dir / name).write_text("\n".join(audit.loc[mask, "vcf_sample"]) + ("\n" if mask.any() else ""))
    lw = audit.loc[audit.reference_eligible & audit.largewhite].copy()
    print(
        "GVM_SAMPLE_PREFILTER "
        f"vcf={len(audit)} metadata_matched={int(audit.metadata_match.sum())} "
        f"pure_largewhite_before_overlap={int(audit.largewhite.sum())} "
        f"target_overlap={int(audit.target_id_overlap.sum())} "
        f"eligible_largewhite={len(lw)}"
    )
    if len(lw) < a.folds * 5:
        raise RuntimeError(
            f"only {len(lw)} eligible pure Large White samples; cannot make reliable {a.folds}-fold CV. "
            f"Inspect {a.out_dir / 'gvm_sample_audit.tsv'} and "
            f"{a.out_dir / 'gvm_vcf_breed_counts.tsv'}"
        )
    rng = np.random.default_rng(a.seed)
    lw["fold"] = -1
    for _, idx in lw.groupby("Breed").groups.items():
        shuffled = np.array(list(idx)); rng.shuffle(shuffled)
        lw.loc[shuffled, "fold"] = np.arange(len(shuffled)) % a.folds + 1
    lw[["vcf_sample", "Breed", "fold"]].to_csv(a.out_dir / "largewhite_cv_folds.tsv", sep="\t", index=False)
    for fold in range(1, a.folds + 1):
        ids = lw.loc[lw.fold == fold, "vcf_sample"]
        (a.out_dir / f"largewhite.fold{fold}.keep").write_text("\n".join(ids) + "\n")
    print(f"GVM_SAMPLE_AUDIT_COMPLETE vcf={len(audit)} pigs={audit.reference_eligible.sum()} largewhite={len(lw)} overlaps={audit.target_id_overlap.sum()}")


if __name__ == "__main__":
    main()
