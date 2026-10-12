#!/usr/bin/env python3
"""Create a compact SNP-site/AF table without bcftools plugins.

AF is read from INFO/AF when available, otherwise from AC/AN, and finally from
GT fields. This avoids fill-tags failures on public SV records with incomplete
INFO header declarations.
"""
from __future__ import annotations
import argparse
import gzip
from pathlib import Path
import numpy as np


def num_first(value):
    try:
        return float(str(value).split(",")[0])
    except (TypeError, ValueError):
        return np.nan


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--vcf", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    n = af_info = af_acan = af_gt = 0
    opener = gzip.open if str(a.vcf).endswith(".gz") else open
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with opener(a.vcf, "rt") as src, a.out.open("w", encoding="utf-8", newline="\n") as out:
        for line in src:
            if line.startswith("#"): continue
            z = line.rstrip("\n").split("\t")
            if len(z) < 9: continue
            chrom, pos, vid, ref, alt = z[:5]
            if vid.startswith("pp_") or len(ref) != 1 or len(alt) != 1 or "," in alt:
                continue
            info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in z[7].split(";") if x)
            af = num_first(info.get("AF"))
            source = "INFO_AF"
            if not np.isfinite(af):
                ac, an = num_first(info.get("AC")), num_first(info.get("AN"))
                if np.isfinite(ac) and np.isfinite(an) and an > 0:
                    af = ac / an; source = "INFO_AC_AN"
            if not np.isfinite(af):
                fmt = z[8].split(":")
                if "GT" not in fmt: continue
                gi = fmt.index("GT"); ac = an = 0
                for cell in z[9:]:
                    q = cell.split(":")
                    if gi >= len(q) or "." in q[gi]: continue
                    alleles = q[gi].replace("|", "/").split("/")
                    try:
                        ac += sum(int(x) for x in alleles); an += len(alleles)
                    except ValueError:
                        continue
                if an == 0: continue
                af = ac / an; source = "GT_COUNT"
            if not 0 <= af <= 1: continue
            out.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t{af:.10g}\n")
            n += 1
            if source == "INFO_AF": af_info += 1
            elif source == "INFO_AC_AN": af_acan += 1
            else: af_gt += 1
    if n < 1000:
        raise RuntimeError(f"Only {n} usable SNP sites extracted from {a.vcf}")
    print(f"REFERENCE_SITES_COMPLETE n={n} info_af={af_info} info_ac_an={af_acan} gt_count={af_gt}")


if __name__ == "__main__":
    main()

