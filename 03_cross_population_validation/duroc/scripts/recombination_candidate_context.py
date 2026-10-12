#!/usr/bin/env python3
"""Extract candidate-locus recombination and hybrid-effect context from nwag322.

The supplementary tables use different coordinate conventions: Table S1 is
1-based inclusive, whereas Table S4 reports 0-based inclusive windows.  Table
S4 is converted to 1-based inclusive before overlap.  The resulting evidence is
descriptive genomic context and must not be labelled as trait-specific GWAS
replication.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def clean_columns(x: pd.DataFrame) -> pd.DataFrame:
    x.columns = [str(c).replace("\u200b", "").strip() for c in x.columns]
    return x


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--supplementary-table", required=True)
    p.add_argument("--loci", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--n-f2", type=int, default=578)
    a = p.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    loci = pd.read_csv(a.loci, sep="\t")

    recomb = clean_columns(pd.read_excel(a.supplementary_table, sheet_name="Table S1", header=1))
    recomb = recomb.rename(columns={
        "Chromosome": "chr", "Window Start (bp)": "start", "Window End (bp)": "end",
        "Number of recombination events in paternal genome": "paternal_events",
        "Number of recombination events in maternal genome": "maternal_events",
    })
    for c in ["chr", "start", "end", "paternal_events", "maternal_events"]:
        recomb[c] = pd.to_numeric(recomb[c], errors="coerce")
    recomb = recomb.dropna(subset=["chr", "start", "end"]).copy()
    recomb[["chr", "start", "end"]] = recomb[["chr", "start", "end"]].astype(int)
    recomb["total_events"] = recomb["paternal_events"] + recomb["maternal_events"]
    recomb["recombination_rate"] = recomb["total_events"] / (a.n_f2 * 2)

    hybrid = clean_columns(pd.read_excel(a.supplementary_table, sheet_name="Table S4", header=1))
    hybrid = hybrid.rename(columns={
        "Chromosome": "chr", "Window Start (bp)": "start_0based",
        "Window End (bp)": "end_0based", "λ": "lambda", "FST": "fst",
        "Class": "hybrid_class", "Number of SNPs": "n_snps",
    })
    for c in ["chr", "start_0based", "end_0based", "lambda", "fst", "n_snps"]:
        hybrid[c] = pd.to_numeric(hybrid[c], errors="coerce")
    hybrid = hybrid.dropna(subset=["chr", "start_0based", "end_0based"]).copy()
    hybrid["chr"] = hybrid["chr"].astype(int)
    hybrid["start"] = hybrid["start_0based"].astype(int) + 1
    hybrid["end"] = hybrid["end_0based"].astype(int) + 1

    # Genome-wide empirical percentiles avoid assumptions about rate normality.
    genome_rates = recomb["recombination_rate"].dropna().to_numpy()
    detail = []
    summaries = []
    for loc in loci.itertuples(index=False):
        r = recomb.loc[
            (recomb["chr"] == int(loc.chr))
            & (recomb["start"] <= int(loc.stop))
            & (recomb["end"] >= int(loc.start))
        ].copy()
        h = hybrid.loc[
            (hybrid["chr"] == int(loc.chr))
            & (hybrid["start"] <= int(loc.stop))
            & (hybrid["end"] >= int(loc.start))
        ].copy()
        z = r.merge(
            h[["chr", "start", "end", "lambda", "fst", "n_snps", "hybrid_class"]],
            on=["chr", "start", "end"], how="outer", validate="one_to_one",
        )
        z.insert(0, "locus", loc.locus)
        z.insert(1, "phen1", loc.phen1)
        z.insert(2, "phen2", loc.phen2)
        detail.append(z)
        class_counts = h["hybrid_class"].value_counts()
        mean_rate = r["recombination_rate"].mean()
        summaries.append({
            "locus": loc.locus, "chr": loc.chr, "start": loc.start, "stop": loc.stop,
            "phen1": loc.phen1, "phen2": loc.phen2,
            "n_recombination_windows": len(r), "n_hybrid_context_windows": len(h),
            "total_recombination_events": r["total_events"].sum(),
            "mean_recombination_rate": mean_rate,
            "median_recombination_rate": r["recombination_rate"].median(),
            "zero_recombination_window_fraction": r["recombination_rate"].eq(0).mean(),
            "mean_rate_genome_percentile": float((genome_rates <= mean_rate).mean()) if len(genome_rates) else np.nan,
            "mean_fst": h["fst"].mean(), "mean_lambda": h["lambda"].mean(),
            "n_hybrid_vigor": int(class_counts.get("hybrid vigor", 0)),
            "n_hybrid_depression": int(class_counts.get("hybrid depression", 0)),
            "n_inbreeding_depression": int(class_counts.get("inbreeding depression", 0)),
            "dominant_hybrid_class": class_counts.index[0] if len(class_counts) else "unavailable",
            "interpretation_scope": "genomic_context_not_trait_specific_replication",
        })
    detail_df = pd.concat(detail, ignore_index=True)
    summary_df = pd.DataFrame(summaries)
    detail_df.to_csv(out / "recombination_100kb_candidate_windows.tsv", sep="\t", index=False)
    summary_df.to_csv(out / "recombination_candidate_summary.tsv", sep="\t", index=False)
    print(summary_df.to_string(index=False))
    print(f"RECOMBINATION_CONTEXT_COMPLETE={out}")


if __name__ == "__main__":
    main()
