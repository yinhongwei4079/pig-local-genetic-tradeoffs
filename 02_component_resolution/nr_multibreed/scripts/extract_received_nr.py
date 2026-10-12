#!/usr/bin/env python3
"""Extract small received files with canonical ASCII cohort names."""
from __future__ import annotations
import argparse, shutil, zipfile
from pathlib import Path

def breed(name: str) -> str | None:
    low=name.lower()
    for x in ("Duroc","Landrace","Yorkshire"):
        if x.lower() in low: return x
    return "Pietrain" if "train" in low else None

def main() -> int:
    ap=argparse.ArgumentParser(); ap.add_argument("--zip",required=True,type=Path); ap.add_argument("--out",required=True,type=Path); ap.add_argument("--include-r2",action="store_true"); a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True); manifest=[]
    with zipfile.ZipFile(a.zip) as zf:
        for info in zf.infolist():
            if info.is_dir(): continue
            n=info.filename; b=breed(n); target=None
            if "meta_GWAS_summary" in n: target="META_NR.tsv"
            elif n.endswith(".jma.cojo"): target="META_NR.received.jma.cojo.tsv"
            elif b and n.endswith("GWAS_summary.txt"): target=f"{b}_NR.tsv"
            elif b and n.endswith(".vcor2.vars"): target=f"{b}.unphased.vcor2.vars"
            elif b and n.endswith(".vcor2") and a.include_r2: target=f"{b}.unphased.vcor2"
            if not target: continue
            out=a.out/target
            with zf.open(info) as src, out.open("wb") as dst: shutil.copyfileobj(src,dst,length=16*1024*1024)
            manifest.append((target,info.file_size,info.CRC,n))
    with (a.out/"extraction_manifest.tsv").open("w",encoding="utf-8") as fh:
        fh.write("canonical_name\tuncompressed_bytes\tzip_crc32\toriginal_member\n")
        for row in manifest: fh.write("\t".join(map(str,row))+"\n")
    print(f"EXTRACTION_COMPLETE={a.out.resolve()} files={len(manifest)}"); return 0
if __name__=="__main__": raise SystemExit(main())
