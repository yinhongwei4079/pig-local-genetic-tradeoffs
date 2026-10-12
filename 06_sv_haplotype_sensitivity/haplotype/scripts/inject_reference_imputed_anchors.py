#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import math
import re
from pathlib import Path


def opener(path: Path, mode: str):
    return gzip.open(path, mode) if str(path).endswith(".gz") else path.open(mode)


def read_target(path: Path):
    headers, samples, records = [], [], []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                headers.append(line)
            elif line.startswith("#CHROM"):
                column_header = line
                samples = line.rstrip("\n").split("\t")[9:]
            elif not line.startswith("#"):
                fields = line.rstrip("\n").split("\t")
                records.append((int(fields[1]), line))
    if not samples:
        raise RuntimeError(f"No #CHROM header in target VCF: {path}")
    return headers, column_header, samples, records


def parse_dr2(info: str) -> float:
    match = re.search(r"(?:^|;)DR2=([^;]+)", info)
    return float(match.group(1)) if match else math.nan


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", type=Path, required=True)
    parser.add_argument("--imputed", type=Path, required=True)
    parser.add_argument("--positions", required=True)
    parser.add_argument("--out-vcf", type=Path, required=True)
    parser.add_argument("--out-audit", type=Path, required=True)
    parser.add_argument("--min-dr2", type=float, default=0.80)
    parser.add_argument("--min-call-rate", type=float, default=0.95)
    parser.add_argument("--min-maf", type=float, default=0.01)
    args = parser.parse_args()

    required = {int(x) for x in args.positions.split(",") if x.strip()}
    if not required:
        raise RuntimeError("No reference-only positions supplied")

    headers, column_header, samples, target_records = read_target(args.target)
    target_positions = {pos for pos, _ in target_records}
    overlap = required.intersection(target_positions)
    if overlap:
        raise RuntimeError(f"Reference-only positions already occur in target VCF: {sorted(overlap)}")

    injected, audits, observed, qc_failures = {}, [], set(), []
    imputed_samples = []
    with opener(args.imputed, "rt") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                imputed_samples = line.rstrip("\n").split("\t")[9:]
                if imputed_samples != samples:
                    raise RuntimeError("Target and reference-assisted VCF sample order differs")
            elif line.startswith("#"):
                continue
            else:
                fields = line.rstrip("\n").split("\t")
                pos = int(fields[1])
                if pos not in required:
                    continue
                if pos in observed:
                    raise RuntimeError(f"Duplicate imputed reference-only coordinate: {pos}")
                observed.add(pos)
                fmt = fields[8].split(":")
                if "GT" not in fmt:
                    raise RuntimeError(f"No GT field for imputed reference-only coordinate: {pos}")
                gt_index = fmt.index("GT")
                gts, alt_count, called_alleles, called_samples = [], 0, 0, 0
                for cell in fields[9:]:
                    parts = cell.split(":")
                    gt = parts[gt_index] if gt_index < len(parts) else ".|."
                    alleles = re.split(r"[|/]", gt)
                    if len(alleles) == 2 and all(x in {"0", "1"} for x in alleles):
                        called_samples += 1
                        called_alleles += 2
                        alt_count += int(alleles[0]) + int(alleles[1])
                        gts.append(f"{alleles[0]}|{alleles[1]}")
                    else:
                        gts.append(".|.")
                dr2 = parse_dr2(fields[7])
                call_rate = called_samples / len(samples)
                af = alt_count / called_alleles if called_alleles else math.nan
                maf = min(af, 1.0 - af) if math.isfinite(af) else math.nan
                passed = (
                    math.isfinite(dr2) and dr2 >= args.min_dr2
                    and call_rate >= args.min_call_rate
                    and math.isfinite(maf) and maf >= args.min_maf
                )
                audits.append({
                    "position": pos, "id": fields[2], "ref": fields[3], "alt": fields[4],
                    "beagle_dr2": dr2, "call_rate": call_rate, "maf": maf,
                    "min_dr2": args.min_dr2, "min_call_rate": args.min_call_rate,
                    "min_maf": args.min_maf, "status": "PASS" if passed else "FAIL"
                })
                if not passed:
                    qc_failures.append(
                        f"Reference-only anchor {pos} failed imputation QC: "
                        f"DR2={dr2} call_rate={call_rate:.6f} MAF={maf}"
                    )
                    continue
                out_fields = fields[:8] + ["GT"] + gts
                out_fields[7] = "."
                injected[pos] = "\t".join(out_fields) + "\n"

    args.out_audit.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "position", "id", "ref", "alt", "beagle_dr2", "call_rate", "maf",
        "min_dr2", "min_call_rate", "min_maf", "status"
    ]
    with args.out_audit.open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(columns) + "\n")
        for row in audits:
            out.write("\t".join(str(row[c]) for c in columns) + "\n")

    missing = required.difference(observed)
    if missing:
        raise RuntimeError(f"Reference-assisted Beagle output lacks required positions: {sorted(missing)}")
    if qc_failures:
        raise RuntimeError("; ".join(qc_failures) + f"; see {args.out_audit}")

    args.out_vcf.parent.mkdir(parents=True, exist_ok=True)
    with args.out_vcf.open("w", encoding="utf-8", newline="\n") as out:
        out.writelines(headers)
        out.write(column_header)
        for _, line in sorted(target_records + list(injected.items()), key=lambda x: x[0]):
            out.write(line)
    print(f"REFERENCE_ONLY_ANCHOR_INJECTION=PASS positions={len(injected)} out={args.out_vcf}")


if __name__ == "__main__":
    main()
