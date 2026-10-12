#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--inputs',nargs='+',required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();tabs=[pd.read_csv(x,sep='\t') for x in a.inputs];out=pd.concat(tabs,ignore_index=True,sort=False);a.out.parent.mkdir(parents=True,exist_ok=True);out.to_csv(a.out,sep='\t',index=False);print(f'COMBINED={a.out} rows={len(out)}')
