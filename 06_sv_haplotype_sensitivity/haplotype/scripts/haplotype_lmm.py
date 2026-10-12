#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm,rankdata,t as tdist,chi2

def invnorm(y): return norm.ppf((rankdata(y,method='average')-.5)/len(y))
def fit_null(y,X,K):
    s,U=np.linalg.eigh((K+K.T)/2); s=np.maximum(s,0); yt,Xt=U.T@y,U.T@X; n,p=X.shape
    def obj(ld):
        w=1/(s+np.exp(ld)); M=Xt.T@(w[:,None]*Xt); b=np.linalg.pinv(M)@(Xt.T@(w*yt)); e=yt-Xt@b; rss=float(np.sum(w*e*e)); sign,lm=np.linalg.slogdet(M)
        return np.inf if sign<=0 or rss<=0 else .5*(np.log(s+np.exp(ld)).sum()+lm+(n-p)*np.log(rss/(n-p)))
    o=minimize_scalar(obj,bounds=(-12,12),method='bounded'); return U,s,float(np.exp(o.x))
def gls(y,X0,Z,U,s,delta):
    X=np.column_stack([X0,Z]); Xt,yt=U.T@X,U.T@y; w=1/(s+delta); V=np.linalg.pinv(Xt.T@(w[:,None]*Xt)); b=V@(Xt.T@(w*yt)); e=yt-Xt@b; df=len(y)-X.shape[1]; sig=float(np.sum(w*e*e)/df); cov=V*sig; return b[-Z.shape[1]:],cov[-Z.shape[1]:,-Z.shape[1]:],df
def main():
    p=argparse.ArgumentParser(); p.add_argument('--locus',required=True); p.add_argument('--trait1',required=True); p.add_argument('--trait2',required=True); p.add_argument('--dosage',type=Path,required=True); p.add_argument('--counts',type=Path,required=True); p.add_argument('--phenotypes',type=Path,required=True); p.add_argument('--pcs',type=Path,required=True); p.add_argument('--grm',type=Path,required=True); p.add_argument('--out-effects',type=Path,required=True); p.add_argument('--out-omnibus',type=Path,required=True); p.add_argument('--out-interaction',type=Path,required=True); p.add_argument('--out-architecture',type=Path,required=True); a=p.parse_args()
    d=pd.read_csv(a.dosage,sep='\t'); phe=pd.read_csv(a.phenotypes,sep='\t'); pcs=pd.read_csv(a.pcs,sep='\t'); dat=d.merge(phe,on='IID',validate='one_to_one').merge(pcs,on='IID',validate='one_to_one')
    if dat.IID.astype(str).tolist()!=phe.IID.astype(str).tolist(): raise RuntimeError('VCF/haplotype order differs from phenotype/GRM order')
    pc=[f'PC{i}' for i in range(1,11)]; need=[a.trait1,a.trait2]+pc
    if dat[need].isna().any().any(): raise RuntimeError(f'missing phenotype/PC values for {a.locus}')
    K=np.load(a.grm); n=len(dat)
    if K.shape!=(n,n): raise RuntimeError(f'GRM shape mismatch {K.shape} vs {n}')
    X0=np.column_stack([np.ones(n),dat[pc].to_numpy(float)])
    c=pd.read_csv(a.counts,sep='\t'); test=c.loc[c.testable.astype(str).str.lower().isin(['true','1'])].sort_values('copies',ascending=False)
    if len(test)<2: raise RuntimeError(f'{a.locus}: fewer than two testable haplotypes')
    ref=str(test.iloc[0].haplotype); modeled=[str(x) for x in test.haplotype if str(x)!=ref]; cols=[f'H_{h.replace("-","_")}' for h in modeled]; Z=dat[cols].to_numpy(float)
    effects=[]; omni=[]; inter=[]; arch=[]
    g1=dat['H_1_0'].to_numpy(float)+dat['H_1_1'].to_numpy(float); g2=dat['H_0_1'].to_numpy(float)+dat['H_1_1'].to_numpy(float)
    for trait in (a.trait1,a.trait2):
      yraw=dat[trait].to_numpy(float)
      for scale,y in [('raw',yraw),('INT',invnorm(yraw))]:
        U,s,delta=fit_null(y,X0,K); b,cov,df=gls(y,X0,Z,U,s,delta); W=float(b@np.linalg.pinv(cov)@b); op=float(chi2.sf(W,len(b)))
        omni.append(dict(locus=a.locus,trait=trait,scale=scale,n=n,reference_haplotype=ref,tested_haplotypes=';'.join(modeled),df_test=len(b),wald_chisq=W,p=op,primary_family=(scale=='raw'),bonferroni_alpha=.00625,passes_primary_bonf=(scale=='raw' and op<.00625)))
        se=np.sqrt(np.maximum(np.diag(cov),0))
        for h,bb,ss in zip(modeled,b,se): effects.append(dict(locus=a.locus,trait=trait,scale=scale,haplotype=h,reference_haplotype=ref,beta=bb,se=ss,p=2*tdist.sf(abs(bb/ss),df),n=n))
        Zi=np.column_stack([g1,g2,g1*g2]); bi,ci,dfi=gls(y,X0,Zi,U,s,delta); sei=np.sqrt(np.maximum(np.diag(ci),0))
        for term,bb,ss in zip(['anchor1_additive','anchor2_additive','anchor1_x_anchor2'],bi,sei): inter.append(dict(locus=a.locus,trait=trait,scale=scale,term=term,beta=bb,se=ss,p=2*tdist.sf(abs(bb/ss),dfi),n=n))
        if scale=='raw':
          # Orientation is explicitly within-Duroc and exploratory: lower BF, higher muscle trait.
          fav1=1 if (bi[0]<0 if trait=='BF' else bi[0]>0) else 0; fav2=1 if (bi[1]<0 if trait=='BF' else bi[1]>0) else 0
          arch.append(dict(locus=a.locus,trait=trait,anchor1_alt_beta=bi[0],anchor2_alt_beta=bi[1],anchor1_favorable_allele=fav1,anchor2_favorable_allele=fav2,orientation_scope='within_Duroc_exploratory'))
    for out,tab in [(a.out_effects,pd.DataFrame(effects)),(a.out_omnibus,pd.DataFrame(omni)),(a.out_interaction,pd.DataFrame(inter)),(a.out_architecture,pd.DataFrame(arch))]: out.parent.mkdir(parents=True,exist_ok=True); tab.to_csv(out,sep='\t',index=False)
    print(pd.DataFrame(omni).to_string(index=False)); print(f'HAPLOTYPE_LMM_COMPLETE locus={a.locus}')
if __name__=='__main__': main()
