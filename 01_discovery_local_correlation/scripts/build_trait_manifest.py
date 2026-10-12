#!/usr/bin/env python3
"""Resolve configured traits to the exact uploaded/extracted GWAS files."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--traits", required=True, type=Path)
    ap.add_argument("--alpha-root", required=True, type=Path)
    ap.add_argument("--imf-root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    with args.traits.open(encoding="utf-8") as handle:
        cfg = list(csv.DictReader(handle, delimiter="\t"))

    alpha_files = [p for p in args.alpha_root.rglob("*") if p.is_file()]
    imf_files = [p for p in args.imf_root.rglob("*") if p.is_file()]
    resolved = []
    errors = []

    for row in cfg:
        pool = alpha_files if row["source"] == "alpha" else imf_files
        pattern = re.compile(row["file_regex"], flags=re.IGNORECASE)
        matches = [p.resolve() for p in pool if pattern.search(p.name)]
        if len(matches) != 1:
            errors.append(f"{row['trait']}: expected one match, found {len(matches)}: {matches[:8]}")
            continue
        resolved.append({**row, "file": str(matches[0])})

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        fields = list(cfg[0]) + ["file"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(resolved)

    if errors:
        print("Trait file resolution failed:", file=sys.stderr)
        print("\n".join(errors), file=sys.stderr)
        print(f"Inspect AlphaDB members under {args.alpha_root}", file=sys.stderr)
        return 2
    print(f"Resolved {len(resolved)} traits -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

