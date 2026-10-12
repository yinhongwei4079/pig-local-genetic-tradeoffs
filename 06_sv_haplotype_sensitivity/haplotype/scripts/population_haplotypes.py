#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd


HAPS = ["0-0", "0-1", "1-0", "1-1"]


def read_keep(path):
    return {z.split()[-1] for z in path.read_text().splitlines() if z.strip()}


def vcf_haps(path, positions):
    opener = gzip.open if str(path).endswith(".gz") else open
    samples, calls = [], {}
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
            elif line.startswith("#"):
                continue
            else:
                fields = line.rstrip().split("\t")
                pos = int(fields[1])
                if pos not in positions:
                    continue
                fmt = fields[8].split(":")
                gt_index = fmt.index("GT")
                genotypes = []
                for cell in fields[9:]:
                    gt = cell.split(":")[gt_index]
                    genotypes.append(
                        tuple(map(int, gt.split("|")))
                        if "|" in gt and "." not in gt else (None, None)
                    )
                if pos in calls:
                    raise RuntimeError(f"Duplicate GVM anchor coordinate: {pos}")
                calls[pos] = genotypes
    if not samples:
        raise RuntimeError(f"No samples in GVM VCF: {path}")
    return samples, calls


def summarize(locus, population, samples, calls, p1, p2, keep=None):
    counts = {h: 0 for h in HAPS}
    n = 0
    for i, sample in enumerate(samples):
        if keep is not None and sample not in keep:
            continue
        x, y = calls[p1][i], calls[p2][i]
        if None in x or None in y:
            continue
        counts[f"{x[0]}-{y[0]}"] += 1
        counts[f"{x[1]}-{y[1]}"] += 1
        n += 1
    total = 2 * n
    frequencies = {h: counts[h] / total if total else np.nan for h in HAPS}
    p_a = frequencies["1-0"] + frequencies["1-1"]
    p_b = frequencies["0-1"] + frequencies["1-1"]
    d_value = frequencies["1-1"] - p_a * p_b
    denominator = p_a * (1 - p_a) * p_b * (1 - p_b)
    r2 = d_value * d_value / denominator if denominator > 0 else np.nan
    dmax = (
        min(p_a * (1 - p_b), (1 - p_a) * p_b)
        if d_value >= 0 else min(p_a * p_b, (1 - p_a) * (1 - p_b))
    )
    d_prime = d_value / dmax if dmax > 0 else np.nan
    rows = [
        dict(
            locus=locus, population=population, haplotype=h,
            copies=counts[h], frequency=frequencies[h], n_individuals=n,
            status="PASS", missing_gvm_anchors=""
        ) for h in HAPS
    ]
    metric = dict(
        locus=locus, population=population, n_individuals=n,
        anchor1_alt_frequency=p_a, anchor2_alt_frequency=p_b,
        ld_r2=r2, ld_D_prime=d_prime,
        all_four_configurations_present=all(
            counts[h] >= 20 and frequencies[h] >= 0.01 for h in HAPS
        ),
        status="PASS", missing_gvm_anchors=""
    )
    return rows, metric, frequencies


def unavailable_gvm_rows(locus, population, n_individuals, missing):
    missing_text = ";".join(str(x) for x in sorted(missing))
    rows = [
        dict(
            locus=locus, population=population, haplotype=h,
            copies=np.nan, frequency=np.nan, n_individuals=n_individuals,
            status="NOT_TESTABLE_MISSING_GVM_ANCHOR",
            missing_gvm_anchors=missing_text
        ) for h in HAPS
    ]
    metric = dict(
        locus=locus, population=population, n_individuals=n_individuals,
        anchor1_alt_frequency=np.nan, anchor2_alt_frequency=np.nan,
        ld_r2=np.nan, ld_D_prime=np.nan,
        all_four_configurations_present=False,
        status="NOT_TESTABLE_MISSING_GVM_ANCHOR",
        missing_gvm_anchors=missing_text,
        JSD_vs_Duroc=np.nan
    )
    return rows, metric


def jsd(p, q):
    p = np.asarray(p, float)
    q = np.asarray(q, float)
    midpoint = (p + q) / 2

    def kl(a, b):
        mask = a > 0
        return float(np.sum(a[mask] * np.log2(a[mask] / b[mask])))

    return 0.5 * kl(p, midpoint) + 0.5 * kl(q, midpoint)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--locus", required=True)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--anchors", type=Path, required=True)
    parser.add_argument("--largewhite-keep", type=Path, required=True)
    parser.add_argument("--duroc-counts", type=Path, required=True)
    parser.add_argument("--out-counts", type=Path, required=True)
    parser.add_argument("--out-metrics", type=Path, required=True)
    args = parser.parse_args()

    anchors = pd.read_csv(args.anchors, sep="\t")
    anchors = anchors.loc[anchors.locus.eq(args.locus)]
    if args.locus == "P1L0055":
        pair = anchors.loc[
            anchors.label.isin(["primary_shared_lead", "duroc_shared_lead"])
        ]
    else:
        pair = anchors.loc[anchors.label.str.startswith("primary_")]
    if len(pair) != 2:
        raise RuntimeError(f"{args.locus}: expected exactly two anchor rows; got {len(pair)}")

    p1, p2 = sorted(pair.pos.astype(int).tolist())
    samples, calls = vcf_haps(args.vcf, {p1, p2})
    missing = {p1, p2}.difference(calls)
    largewhite = read_keep(args.largewhite_keep)

    duroc = pd.read_csv(args.duroc_counts, sep="\t")
    if set(duroc.haplotype) != set(HAPS):
        raise RuntimeError(f"{args.locus}: incomplete Duroc haplotype count table")
    duroc_frequency = {
        row.haplotype: float(row.frequency) for row in duroc.itertuples()
    }
    duroc_n = int(round(duroc.copies.sum() / 2))

    rows, metrics, gvm_frequency = [], [], {}
    for population, keep in [("GVM_all", None), ("GVM_LargeWhite", largewhite)]:
        population_n = len(samples) if keep is None else sum(s in keep for s in samples)
        if missing:
            pop_rows, pop_metric = unavailable_gvm_rows(
                args.locus, population, population_n, missing
            )
        else:
            pop_rows, pop_metric, pop_frequency = summarize(
                args.locus, population, samples, calls, p1, p2, keep
            )
            pop_metric["JSD_vs_Duroc"] = jsd(
                [pop_frequency[h] for h in HAPS],
                [duroc_frequency[h] for h in HAPS]
            )
            gvm_frequency[population] = pop_frequency
        rows.extend(pop_rows)
        metrics.append(pop_metric)

    rows.extend([
        dict(
            locus=args.locus, population="Duroc", haplotype=h,
            copies=int(duroc.loc[duroc.haplotype.eq(h), "copies"].iloc[0]),
            frequency=duroc_frequency[h], n_individuals=duroc_n,
            status="PASS_DUROC", missing_gvm_anchors=""
        ) for h in HAPS
    ])
    metrics.append(dict(
        locus=args.locus, population="Duroc", n_individuals=duroc_n,
        anchor1_alt_frequency=duroc_frequency["1-0"] + duroc_frequency["1-1"],
        anchor2_alt_frequency=duroc_frequency["0-1"] + duroc_frequency["1-1"],
        ld_r2=np.nan, ld_D_prime=np.nan,
        all_four_configurations_present=all(
            (duroc.copies >= 20) & (duroc.frequency >= 0.01)
        ),
        status="PASS_DUROC", missing_gvm_anchors="", JSD_vs_Duroc=0.0
    ))

    for output, table in [
        (args.out_counts, pd.DataFrame(rows)),
        (args.out_metrics, pd.DataFrame(metrics))
    ]:
        output.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(output, sep="\t", index=False)

    print(pd.DataFrame(metrics).to_string(index=False))
    if missing:
        print(
            f"POPULATION_HAPLOTYPES_NOT_TESTABLE locus={args.locus} "
            f"missing_GVM_anchors={';'.join(str(x) for x in sorted(missing))}"
        )
    else:
        print(f"POPULATION_HAPLOTYPES_COMPLETE locus={args.locus}")


if __name__ == "__main__":
    main()
