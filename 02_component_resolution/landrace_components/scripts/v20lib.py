#!/usr/bin/env python3
from pathlib import Path
import gzip, re
import pandas as pd

COMP=str.maketrans('ACGT','TGCA')
def read_table(p,**kw):
    p=str(p); return pd.read_csv(p,sep=kw.pop('sep','\t'),compression='infer',**kw)
def write_table(d,p):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True); d.to_csv(p,sep='\t',index=False,na_rep='NA')
def norm_chr(x):
    s=str(x).strip(); s=re.sub(r'^(?i:chr)','',s); return s[:-2] if s.endswith('.0') else s
def comp(a): return str(a).upper().translate(COMP)
def ambiguous(a,b): return {str(a).upper(),str(b).upper()} in ({'A','T'},{'C','G'})
def parse_id(s):
    m=re.match(r'^(?:chr)?([^:_]+)[:_]([0-9]+)(?:[:_]([^:_]+)[:_]([^:_]+))?$',str(s))
    return (m.group(1),int(m.group(2)),m.group(3),m.group(4)) if m else None
def truth(x): return str(x).strip().lower() in {'1','true','t','yes','y'}
def canonical_variant(s):
    q=parse_id(s)
    if not q: return str(s)
    c,b,a1,a2=q
    if a1 and a2: return f'{norm_chr(c)}:{b}:{min(a1.upper(),a2.upper())}:{max(a1.upper(),a2.upper())}'
    return f'{norm_chr(c)}:{b}'

