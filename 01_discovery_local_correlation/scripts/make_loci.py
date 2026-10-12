#!/usr/bin/env python3
"""Create non-overlapping pig autosomal loci directly from the LD-reference BIM."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bim", required=True, type=Path)
    ap.add_argument("--window", required=True, type=int)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--min-snps", type=int, default=50)
    args = ap.parse_args()

    positions: dict[int, list[int]] = defaultdict(list)
    with args.bim.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip().split()
            if len(fields) < 4:
                continue
            try:
                chrom, bp = int(fields[0].removeprefix("chr")), int(fields[3])
            except ValueError:
                continue
            if 1 <= chrom <= 18:
                positions[chrom].append(bp)

    rows = []
    loc = 0
    for chrom in sorted(positions):
        bins: dict[int, int] = defaultdict(int)
        for bp in positions[chrom]:
            bins[(bp - 1) // args.window] += 1
        for index, count in sorted(bins.items()):
            if count < args.min_snps:
                continue
            loc += 1
            start = index * args.window + 1
            stop = (index + 1) * args.window
            rows.append((f"w{args.window}_{loc}", chrom, start, stop, count))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["LOC", "CHR", "START", "STOP", "N_REF_SNPS"])
        writer.writerows(rows)
    print(f"Wrote {len(rows)} loci of {args.window} bp to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

