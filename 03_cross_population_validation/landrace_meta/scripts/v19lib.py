#!/usr/bin/env python3
from __future__ import annotations
import csv, gzip, hashlib, json, math, os, re
from pathlib import Path
import pandas as pd
import numpy as np

COMPLEMENT = str.maketrans("ACGT", "TGCA")

def read_table(path, **kw):
    p = str(path)
    sep = kw.pop("sep", "\t" if not p.lower().endswith(".csv") else ",")
    return pd.read_csv(p, sep=sep, compression="infer", **kw)

def write_table(df, path):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, na_rep="NA")

def md5(path, chunk=8 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b: break
            h.update(b)
    return h.hexdigest()

def norm_chr(x):
    s = str(x).strip().replace("chr", "").replace("CHR", "")
    return s[:-2] if s.endswith(".0") else s

def complement(a):
    return str(a).upper().translate(COMPLEMENT)

def ambiguous(a, b):
    return {str(a).upper(), str(b).upper()} in ({"A","T"}, {"C","G"})

def parse_snp(s):
    m = re.match(r"^(?:chr)?([^_:]+)[:_]([0-9]+)(?:[:_]([ACGT]+)[:_]([ACGT]+))?$", str(s))
    if not m: return None
    return m.group(1), int(m.group(2)), m.group(3), m.group(4)

def allele_harmonize(df, reference, drop_ambiguous=True):
    """Align df BETA/A1/A2 to reference A1/A2 by CHR/BP; returns rows plus audit."""
    x=df.copy(); r=reference.copy()
    for z in (x,r):
        z["CHR"]=z["CHR"].map(norm_chr); z["BP"]=pd.to_numeric(z["BP"],errors="coerce")
        z["A1"]=z["A1"].astype(str).str.upper(); z["A2"]=z["A2"].astype(str).str.upper()
    r=r[["CHR","BP","A1","A2"]].drop_duplicates(["CHR","BP"])
    r=r.rename(columns={"A1":"REF_A1","A2":"REF_A2"})
    m=x.merge(r,on=["CHR","BP"],how="inner")
    direct=(m.A1==m.REF_A1)&(m.A2==m.REF_A2)
    swap=(m.A1==m.REF_A2)&(m.A2==m.REF_A1)
    strand=(m.A1.map(complement)==m.REF_A1)&(m.A2.map(complement)==m.REF_A2)
    strand_swap=(m.A1.map(complement)==m.REF_A2)&(m.A2.map(complement)==m.REF_A1)
    m["alignment"]=np.select([direct,swap,strand,strand_swap],["direct","swap","strand","strand_swap"],default="unresolved")
    if drop_ambiguous:
        m.loc[[ambiguous(a,b) for a,b in zip(m.A1,m.A2)],"alignment"]="ambiguous_removed"
    flip=m.alignment.isin(["swap","strand_swap"])
    m.loc[flip,"BETA"]=-pd.to_numeric(m.loc[flip,"BETA"],errors="coerce")
    if "EAF" in m: m.loc[flip,"EAF"]=1-pd.to_numeric(m.loc[flip,"EAF"],errors="coerce")
    m["A1"],m["A2"]=m.REF_A1,m.REF_A2
    kept=m[m.alignment.isin(["direct","swap","strand","strand_swap"])].copy()
    audit=pd.DataFrame({"metric":["input","coordinate_match","kept","ambiguous_removed","unresolved"],
                        "value":[len(x),len(m),len(kept),(m.alignment=="ambiguous_removed").sum(),(m.alignment=="unresolved").sum()]})
    return kept.drop(columns=["REF_A1","REF_A2"]),audit

def ivw_meta(beta, se):
    beta=np.asarray(beta,float); se=np.asarray(se,float)
    ok=np.isfinite(beta)&np.isfinite(se)&(se>0); beta=beta[ok]; se=se[ok]
    k=len(beta)
    if not k: return dict(k=0,beta_fe=np.nan,se_fe=np.nan,p_fe=np.nan,Q=np.nan,Q_df=np.nan,Q_p=np.nan,I2=np.nan,tau2=np.nan,beta_re=np.nan,se_re=np.nan,p_re=np.nan)
    w=1/se**2; b=(w*beta).sum()/w.sum(); sb=math.sqrt(1/w.sum()); z=b/sb
    p=math.erfc(abs(z)/math.sqrt(2)); Q=float((w*(beta-b)**2).sum()); df=max(k-1,0)
    q_p=float('nan')
    try:
        from scipy.stats import chi2
        q_p=float(chi2.sf(Q,df)) if df else np.nan
    except Exception: pass
    I2=max(0.0,(Q-df)/Q*100) if Q>0 and df else 0.0
    c=w.sum()-(w*w).sum()/w.sum(); tau2=max(0.0,(Q-df)/c) if c>0 and df else 0.0
    wr=1/(se**2+tau2); br=(wr*beta).sum()/wr.sum(); sr=math.sqrt(1/wr.sum())
    pr=math.erfc(abs(br/sr)/math.sqrt(2))
    return dict(k=k,beta_fe=b,se_fe=sb,p_fe=p,Q=Q,Q_df=df,Q_p=q_p,I2=I2,tau2=tau2,beta_re=br,se_re=sr,p_re=pr)

