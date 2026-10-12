#!/usr/bin/env python3
import gzip,os,re
from pathlib import Path
import numpy as np,pandas as pd
from v20lib import canonical_variant,parse_id,read_table,truth,write_table

def find_col(d,names):
    lut={str(c).lower():c for c in d.columns}
    for n in names:
        if n.lower() in lut:return lut[n.lower()]
    return None

def discovery_long(path,loci):
    d=read_table(path)
    # The Part1 table contains credible sets for several traits.  This v20
    # analysis is BFT-only and its primary shrinkage setting is lambda=0.01;
    # mixing traits or sensitivity lambdas would inflate overlap.
    tc=find_col(d,['trait','phenotype']); lamc=find_col(d,['lambda','shrinkage_lambda'])
    if tc is not None:d=d[d[tc].astype(str).str.upper().eq('BFT')].copy()
    if lamc is not None:
        lam=pd.to_numeric(d[lamc],errors='coerce'); d=d[np.isclose(lam,0.01,rtol=0,atol=1e-12)].copy()
    lc=find_col(d,['locus','locus_id']); cc=find_col(d,['credible_set','cs_id','cs','component','component_index'])
    vc=find_col(d,['SNP','snp','variant','variant_id','credible_variant']); vl=find_col(d,['variants','credible_set_variants','snps'])
    if vc is None and vl is not None:
        d=d.assign(_variant=d[vl].astype(str).str.split(';')).explode('_variant'); vc='_variant'
    if vc is None:return pd.DataFrame(columns=['locus','discovery_cs','variant','canon'])
    out=pd.DataFrame({'variant':d[vc].astype(str),'discovery_cs':d[cc].astype(str) if cc else 'CS_UNSPECIFIED'})
    if lc:out['locus']=d[lc].astype(str).values
    else:
        def infer(v):
            q=parse_id(v)
            if not q:return 'UNKNOWN'
            hit=loci[(loci.chr.astype(str)==str(q[0]))&(loci.start<=q[1])&(loci.end>=q[1])]
            return str(hit.iloc[0].locus) if len(hit)==1 else 'UNKNOWN'
        out['locus']=out.variant.map(infer)
    out['canon']=out.variant.map(canonical_variant); return out.drop_duplicates()

def read_ld(p,n):
    p=Path(p)
    if p.suffix=='.bin':
        x=np.fromfile(p,dtype='<f4')
        if x.size!=n*n:raise RuntimeError(f'{p}: binary LD values={x.size}; expected={n*n}')
        return x.reshape((n,n)).astype(float,copy=False)
    if p.suffix=='.gz':
        with gzip.open(p,'rt') as fh:return np.loadtxt(fh,dtype=float)
    return np.loadtxt(p,dtype=float)

def main():
    root=Path(os.environ['ANALYSIS_ROOT']); code=Path(os.environ['CODE_ROOT'])
    loci=read_table(code/'config/frozen_bft_loci.tsv'); disc=discovery_long(os.environ['DISCOVERY_CS'],loci)
    landpath=root/'results/tables/ST_V20_07_Landrace_finemap_variants.tsv'
    land=read_table(landpath) if landpath.exists() and landpath.stat().st_size else pd.DataFrame()
    if len(land):land=land[land.in_credible_set.map(truth)].copy(); land['canon']=land.SNP.map(canonical_variant)
    comps=read_table(root/'work/finemap/component_manifest.tsv'); rows=[]
    for _,c in comps.iterrows():
        dl=disc[disc.locus.astype(str)==str(c.locus)]; ll=land[land.component_id.astype(str)==str(c.component_id)] if len(land) else pd.DataFrame()
        if not len(dl) or not len(ll):
            rows.append({'component_id':c.component_id,'locus':c.locus,'status':'NO_DISCOVERY_CS' if not len(dl) else 'NO_LANDRACE_CS','classification':'not_testable'})
            continue
        fdir=root/f'work/finemap/{c.component_id}'
        ld_candidates=list(fdir.glob('ld*.vcor1.bin'))+list(fdir.glob('ld*.vcor1.gz'))
        var_candidates=list(fdir.glob('ld*.vcor1*.vars'))
        if var_candidates:
            ids=pd.read_csv(var_candidates[0],header=None)[0].astype(str).tolist()
        else:
            bim=fdir/'ref.bim';ids=pd.read_csv(bim,sep=r'\s+',header=None,usecols=[1])[1].astype(str).tolist() if bim.exists() else []
        cmap={canonical_variant(v):i for i,v in enumerate(ids)};R=read_ld(ld_candidates[0],len(ids)) if ids and ld_candidates else None
        # Compare every discovery credible set with every Landrace SuSiE credible
        # set.  Taking the union of all Landrace sets would falsely imply that
        # variants assigned to different causal components belong together.
        for dcsid,g in dl.groupby('discovery_cs'):
          for lcsid,h in ll.groupby('cs_id'):
            A=set(g.canon); B=set(h.canon); inter=A&B; union=A|B
            ai=[cmap[x] for x in A if x in cmap]; bi=[cmap[x] for x in B if x in cmap]
            maxr2=np.nan
            if R is not None and ai and bi:maxr2=float(np.nanmax(np.square(R[np.ix_(ai,bi)])))
            if inter:cls='exact_credible_set_overlap'
            elif np.isfinite(maxr2) and maxr2>=.8:cls='high_ld_same_component_possible'
            elif np.isfinite(maxr2) and maxr2>=.2:cls='partial_ld_component_uncertain'
            elif np.isfinite(maxr2):cls='low_ld_distinct_component'
            else:cls='not_testable_missing_ld_or_variant_match'
            rows.append({'component_id':c.component_id,'locus':c.locus,'discovery_cs':dcsid,'landrace_cs':lcsid,
                'discovery_cs_n':len(A),'landrace_cs_n':len(B),'exact_overlap_n':len(inter),
                'jaccard':len(inter)/len(union) if union else np.nan,'discovery_variants_in_landrace_ld':len(ai),
                'landrace_variants_in_ld':len(bi),'max_cross_set_r2':maxr2,'classification':cls,'status':'PASS'})
    out=pd.DataFrame(rows); write_table(out,root/'results/tables/ST_V20_08_cross_population_CS_comparison.tsv')
    print(out.to_string(index=False)); print('CS_COMPARISON_COMPLETE='+str(len(out)))
if __name__=='__main__':main()
