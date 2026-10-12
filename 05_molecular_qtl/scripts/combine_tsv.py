#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--out",type=Path,required=True);ap.add_argument("inputs",nargs="+");a=ap.parse_args()
    frames=[]
    for value in a.inputs:
        p=Path(value)
        if not p.is_file() or p.stat().st_size==0:continue
        try:x=pd.read_csv(p,sep="\t")
        except pd.errors.EmptyDataError:continue
        if len(x):frames.append(x)
    out=pd.concat(frames,ignore_index=True,sort=False) if frames else pd.DataFrame()
    a.out.parent.mkdir(parents=True,exist_ok=True);out.to_csv(a.out,sep="\t",index=False)
    print(f"COMBINED_TSV={a.out} rows={len(out)}")


if __name__=="__main__":main()

