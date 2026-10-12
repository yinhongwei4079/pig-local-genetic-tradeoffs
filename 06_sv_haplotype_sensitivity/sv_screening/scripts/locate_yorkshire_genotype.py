#!/usr/bin/env python3
from __future__ import annotations
import argparse, shlex
from pathlib import Path


def main() -> None:
    p = argparse.ArgumentParser(); p.add_argument("--root", type=Path, required=True); p.add_argument("--out", type=Path, required=True); a = p.parse_args()
    candidates = []
    for ext, kind, mates in [("*.pgen", "pfile", (".pvar", ".psam")), ("*.bed", "bfile", (".bim", ".fam"))]:
        for f in a.root.rglob(ext):
            prefix = f.with_suffix("")
            if all(prefix.with_suffix(x).exists() for x in mates):
                candidates.append((f.stat().st_size, kind, prefix))
    if not candidates:
        for f in a.root.rglob("*.vcf.gz"):
            candidates.append((f.stat().st_size, "vcf", f))
    if not candidates:
        raise RuntimeError(f"No PLINK1, PLINK2, or VCF genotype dataset found under {a.root}")
    _, kind, path = max(candidates)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(f"YORKSHIRE_GENOTYPE_KIND={shlex.quote(kind)}\nYORKSHIRE_GENOTYPE_PATH={shlex.quote(str(path))}\n")
    print(f"YORKSHIRE_GENOTYPE_FOUND kind={kind} path={path}")


if __name__ == "__main__": main()
