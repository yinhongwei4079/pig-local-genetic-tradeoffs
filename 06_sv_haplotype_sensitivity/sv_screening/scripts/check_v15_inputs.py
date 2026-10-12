#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib
from pathlib import Path
import pandas as pd


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(8*1024*1024), b""): h.update(b)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(); p.add_argument("--manifest",type=Path,required=True); p.add_argument("--root",type=Path,required=True); p.add_argument("--out",type=Path,required=True); a=p.parse_args()
    m=pd.read_csv(a.manifest,sep="\t"); rows=[]
    for r in m[m.required_now==True].itertuples():
        path=a.root/r.name; exists=path.is_file(); size=path.stat().st_size if exists else 0
        digest=md5(path) if exists and size==r.bytes else ""
        status="PASS" if exists and size==r.bytes and digest.lower()==r.md5.lower() else "FAIL"
        rows.append({"name":r.name,"path":path,"expected_bytes":r.bytes,"observed_bytes":size,"expected_md5":r.md5,"observed_md5":digest,"status":status})
    out=pd.DataFrame(rows); a.out.parent.mkdir(parents=True,exist_ok=True); out.to_csv(a.out,sep="\t",index=False)
    if (out.status!="PASS").any(): raise RuntimeError(f"v15 input audit failed; see {a.out}")
    print(f"V15_INPUT_AUDIT=PASS files={len(out)}")
if __name__=="__main__": main()
