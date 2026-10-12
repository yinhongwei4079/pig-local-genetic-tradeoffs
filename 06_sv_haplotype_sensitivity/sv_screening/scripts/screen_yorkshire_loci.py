#!/usr/bin/env python3
"""Independent Yorkshire regional screening with explicit allele and breeding-orientation handling."""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def align_beta(row_from: pd.Series, row_to: pd.Series) -> float:
    b = row_to.BETA
    if pd.isna(b):
        return np.nan
    if row_from.A1 == row_to.A1 and row_from.A2 == row_to.A2:
        return float(b)
    if row_from.A1 == row_to.A2 and row_from.A2 == row_to.A1:
        return -float(b)
    return np.nan


def at_key(frame: pd.DataFrame, key: str) -> pd.Series | None:
    hit = frame[frame.KEY == key].sort_values("P")
    return None if hit.empty else hit.iloc[0]


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--loci", type=Path, required=True)
    p.add_argument("--sumstats-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--gate", type=Path, required=True)
    a = p.parse_args()
    loci = pd.read_csv(a.loci, sep="\t", keep_default_na=False)
    data = {}
    for trait in ("BF100", "LMA100"):
        data[trait] = pd.read_csv(a.sumstats_dir / f"{trait}.candidate_sumstats.tsv.gz", sep="\t", low_memory=False)
    rows = []
    for loc in loci.itertuples():
        if loc.yorkshire_trait1 == "NA" or loc.yorkshire_trait2 == "NA":
            rows.append({"locus": loc.locus, "status": "NOT_TESTABLE_MISSING_MATCHED_TRAITS"})
            continue
        f1 = data[loc.yorkshire_trait1]
        f2 = data[loc.yorkshire_trait2]
        f1 = f1[(f1.CHR == loc.chr) & f1.POS.between(loc.start, loc.stop)].sort_values("P")
        f2 = f2[(f2.CHR == loc.chr) & f2.POS.between(loc.start, loc.stop)].sort_values("P")
        if f1.empty or f2.empty:
            rows.append({"locus": loc.locus, "status": "NO_VARIANTS_IN_REGION", "n1": len(f1), "n2": len(f2)})
            continue
        l1, l2 = f1.iloc[0], f2.iloc[0]
        l1_in_2, l2_in_1 = at_key(f2, l1.KEY), at_key(f1, l2.KEY)
        b2_at_l1 = np.nan if l1_in_2 is None else align_beta(l1, l1_in_2)
        b1_at_l2 = np.nan if l2_in_1 is None else align_beta(l2, l2_in_1)
        p2_at_l1 = np.nan if l1_in_2 is None else l1_in_2.P
        p1_at_l2 = np.nan if l2_in_1 is None else l2_in_1.P
        joint = f1.merge(f2, on="KEY", suffixes=("_1", "_2"))
        joint["BETA_2_ALIGNED"] = np.where(
            (joint.A1_1 == joint.A1_2) & (joint.A2_1 == joint.A2_2), joint.BETA_2,
            np.where((joint.A1_1 == joint.A2_2) & (joint.A2_1 == joint.A1_2), -joint.BETA_2, np.nan),
        )
        joint["score"] = np.minimum(-np.log10(joint.P_1.clip(lower=1e-300)), -np.log10(joint.P_2.clip(lower=1e-300)))
        shared = joint.sort_values("score", ascending=False).iloc[0] if len(joint) else None
        raw_product = np.nan if shared is None else shared.BETA_1 * shared.BETA_2_ALIGNED
        # BF100 is multiplied by -1 and LMA100 by +1 on the breeding scale.
        breeding_product = -raw_product if np.isfinite(raw_product) else np.nan
        regional_n = int(len(set(f1.KEY) | set(f2.KEY)))
        regional_alpha = 0.05 / max(1, regional_n)
        raw_direction = "same" if raw_product > 0 else "opposite" if raw_product < 0 else "unknown"
        expected_raw = "opposite" if loc.discovery_raw_direction == "antagonistic" else "same"
        direction_concordant = raw_direction == expected_raw
        two_trait_regional = bool(shared is not None and shared.P_1 < regional_alpha and shared.P_2 < regional_alpha)
        two_trait_nominal = bool(shared is not None and shared.P_1 < 0.05 and shared.P_2 < 0.05)
        rows.append({
            "locus": loc.locus, "status": "TESTED", "chr": loc.chr, "start": loc.start, "stop": loc.stop,
            "trait1": loc.yorkshire_trait1, "trait2": loc.yorkshire_trait2,
            "n1": len(f1), "n2": len(f2), "regional_alpha": regional_alpha,
            "lead1": l1.SNP, "lead1_key": l1.KEY, "lead1_beta": l1.BETA, "lead1_p1": l1.P, "lead1_p2": p2_at_l1, "lead1_beta2_aligned": b2_at_l1,
            "lead2": l2.SNP, "lead2_key": l2.KEY, "lead2_beta": l2.BETA, "lead2_p2": l2.P, "lead2_p1": p1_at_l2, "lead2_beta1_aligned": b1_at_l2,
            "shared_key": np.nan if shared is None else shared.KEY,
            "shared_p1": np.nan if shared is None else shared.P_1,
            "shared_p2": np.nan if shared is None else shared.P_2,
            "shared_beta1": np.nan if shared is None else shared.BETA_1,
            "shared_beta2_aligned": np.nan if shared is None else shared.BETA_2_ALIGNED,
            "raw_direction": raw_direction, "expected_raw_direction": expected_raw,
            "direction_concordant": direction_concordant,
            "breeding_direction": "same" if breeding_product > 0 else "opposite" if breeding_product < 0 else "unknown",
            "two_trait_regional_bonf_signal": two_trait_regional,
            "two_trait_nominal_signal": two_trait_nominal,
            "direction_concordant_regional_bonf": bool(two_trait_regional and direction_concordant),
            "direction_concordant_nominal": bool(two_trait_nominal and direction_concordant),
        })
    out = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    tested = out[out.status == "TESTED"]
    strong = int(tested.get("direction_concordant_regional_bonf", pd.Series(dtype=bool)).fillna(False).sum())
    nominal = int(tested.get("direction_concordant_nominal", pd.Series(dtype=bool)).fillna(False).sum())
    heterogeneity = int((tested.get("two_trait_regional_bonf_signal", pd.Series(dtype=bool)).fillna(False) & ~tested.get("direction_concordant", pd.Series(dtype=bool)).fillna(False)).sum())
    decision = "PROCEED" if strong >= 1 or nominal >= 2 else "STOP"
    gate = pd.DataFrame([
        ["decision", decision], ["strong_direction_concordant_loci", strong], ["nominal_direction_concordant_loci", nominal],
        ["strong_direction_discordant_loci_exploratory", heterogeneity],
        ["rule", "PROCEED if >=1 direction-concordant regional-Bonferroni two-trait locus or >=2 direction-concordant nominal two-trait loci"],
    ], columns=["metric", "value"])
    # First two cells are deliberately decision/PROCEED for the shell safety gate.
    gate.to_csv(a.gate, sep="\t", index=False, header=False)
    print(f"YORKSHIRE_SCREEN_COMPLETE tested={len(tested)} strong={strong} nominal={nominal} heterogeneity={heterogeneity} decision={decision}")


if __name__ == "__main__":
    main()
