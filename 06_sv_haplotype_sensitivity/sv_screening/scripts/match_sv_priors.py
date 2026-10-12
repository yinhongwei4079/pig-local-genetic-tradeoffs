#!/usr/bin/env python3
from __future__ import annotations
import argparse
import gzip
import re
from pathlib import Path
import pandas as pd


def svtype(vid, alt, info):
    m = re.search(r"(?:^|;)SVTYPE=([^;]+)", info)
    if m: return m.group(1).upper()
    m = re.search(r"<(DEL|INS|DUP|INV)", alt.upper())
    if m: return m.group(1)
    m = re.search(r"_(DEL|INS|DUP|INV)(?:_|$)", vid.upper())
    return m.group(1) if m else "UNK"


def genotype_qc(fields):
    if len(fields) < 10:
        return {"n_called": 0, "call_rate": None, "missing_fraction": None, "alt_af": None, "maf": None, "carriers": 0}
    fmt = fields[8].split(":")
    if "GT" not in fmt:
        return {"n_called": 0, "call_rate": None, "missing_fraction": None, "alt_af": None, "maf": None, "carriers": 0}
    gi = fmt.index("GT")
    dosage = []
    for cell in fields[9:]:
        items = cell.split(":")
        gt = items[gi] if gi < len(items) else "."
        if "." in gt:
            continue
        try:
            dosage.append(sum(int(x) for x in gt.replace("|", "/").split("/")))
        except ValueError:
            continue
    total = len(fields) - 9
    called = len(dosage)
    af = (sum(dosage) / (2 * called)) if called else None
    return {
        "n_called": called,
        "call_rate": called / total if total else None,
        "missing_fraction": 1 - called / total if total else None,
        "alt_af": af,
        "maf": min(af, 1 - af) if af is not None else None,
        "carriers": sum(x > 0 for x in dosage),
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--prior", type=Path, required=True)
    p.add_argument("--vcf-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--id-dir", type=Path, required=True)
    p.add_argument("--max-distance", type=int, default=100)
    a = p.parse_args()
    variants = []
    for path in sorted(a.vcf_dir.glob("*.sv.vcf.gz")):
        locus = path.name.split(".")[0]
        with gzip.open(path, "rt") as h:
            for line in h:
                if line.startswith("#"): continue
                f = line.rstrip().split("\t")
                variants.append({"locus": locus, "vcf_id": f[2], "chr": str(f[0]).removeprefix("chr"), "vcf_pos": int(f[1]), "ref": f[3], "alt": f[4], "vcf_svtype": svtype(f[2], f[4], f[7]), **genotype_qc(f)})
    v = pd.DataFrame(variants)
    prior = pd.read_csv(a.prior, sep="\t")
    rows = []
    a.id_dir.mkdir(parents=True, exist_ok=True)
    for r in prior.itertuples(index=False):
        z = v[(v.locus == r.locus) & (v.chr.astype(str) == str(r.chr)) & (v.vcf_svtype == r.svtype)] if len(v) else v
        if len(z):
            z = z.assign(distance=(z.vcf_pos - int(r.pos)).abs()).sort_values(["distance", "vcf_id"])
            hit = z.iloc[0]
            matched = bool(hit.distance <= a.max_distance or hit.vcf_id == r.sv_id)
        else:
            matched, hit = False, None
        row = r._asdict()
        row.update({
            "matched": matched,
            "vcf_id": None if hit is None else hit.vcf_id,
            "vcf_pos": None if hit is None else hit.vcf_pos,
            "distance_bp": None if hit is None else hit.distance,
            "n_called": None if hit is None else hit.n_called,
            "call_rate": None if hit is None else hit.call_rate,
            "missing_fraction": None if hit is None else hit.missing_fraction,
            "alt_af": None if hit is None else hit.alt_af,
            "maf": None if hit is None else hit.maf,
            "carriers": None if hit is None else hit.carriers,
        })
        rows.append(row)
    out = pd.DataFrame(rows)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    for path in a.id_dir.glob("*.candidate_sv.ids"):
        path.unlink()
    for locus, g in out[out.matched].groupby("locus"):
        (a.id_dir / f"{locus}.candidate_sv.ids").write_text("\n".join(g.vcf_id.astype(str).drop_duplicates()) + "\n")
    print(f"SV_PRIOR_MATCHING_COMPLETE matched={out.matched.sum()}/{len(out)}")


if __name__ == "__main__":
    main()
