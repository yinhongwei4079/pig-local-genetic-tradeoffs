#!/usr/bin/env python3
import argparse, csv, os, zipfile
from pathlib import Path
import pandas as pd
from v19lib import norm_chr, write_table

def safe_extract(zpath,out):
    out=out.resolve(); inventory=[]
    with zipfile.ZipFile(zpath) as z:
        for i in z.infolist():
            target=(out/i.filename).resolve()
            if out not in target.parents and target!=out: raise RuntimeError('unsafe zip member: '+i.filename)
            inventory.append({'member':i.filename,'bytes':i.file_size})
        z.extractall(out)
    return pd.DataFrame(inventory)

def read_duroc(path,trait):
    d=pd.read_csv(path,sep=r'\s+',engine='python')
    rename={'Marker':'SNP','Chr':'CHR','Pos':'BP','add_effect':'BETA','add_p':'P'}
    d=d.rename(columns=rename); d['trait']=trait; d['CHR']=d.CHR.map(norm_chr)
    d['BP']=pd.to_numeric(d.BP,errors='coerce'); d['SE']=abs(pd.to_numeric(d.BETA,errors='coerce'))
    # add_F is a 1-df statistic: SE=|beta|/sqrt(F); undefined when F=0.
    f=pd.to_numeric(d.get('add_F'),errors='coerce'); d['SE']=d.SE/(f**0.5); d.loc[(f<=0)|~f.notna(),'SE']=float('nan')
    d['N']=982; d['source_p_definition']='add_p'; return d

def main():
    p=argparse.ArgumentParser(); p.add_argument('--code-root',required=True); p.add_argument('--public-root',required=True)
    p.add_argument('--analysis-root',required=True); p.add_argument('--v15-root',required=True); a=p.parse_args()
    code=Path(a.code_root); pub=Path(a.public_root); root=Path(a.analysis_root); work=root/'work/public'; res=root/'results'
    work.mkdir(parents=True,exist_ok=True); (res/'tables').mkdir(parents=True,exist_ok=True); (res/'qc').mkdir(parents=True,exist_ok=True)
    loci=pd.read_csv(code/'config/locked_loci.tsv',sep='\t')
    inv=safe_extract(pub/'Landrace_BF5923/ll_bft_genotype.zip',work/'Landrace_BF5923/extracted')
    write_table(inv,res/'qc/landrace_archive_inventory.tsv')
    all_d=[]
    for trait,fn in [('RFI','RFIGWAS.txt'),('FCR','FCR_GWAS.txt')]:
        d=read_duroc(pub/'Duroc_FE982'/fn,trait); all_d.append(d)
    d=pd.concat(all_d,ignore_index=True); keep=[]
    for _,l in loci.iterrows():
        x=d[(d.CHR==str(l.chr))&(d.BP.between(l.start,l.end))]
        if len(x): keep.append(x.assign(locus=l.locus,locked_trait1=l.trait1,locked_trait2=l.trait2))
    dr=pd.concat(keep,ignore_index=True) if keep else pd.DataFrame()
    write_table(dr,res/'tables/ST_V19_01_Duroc_FE_locked_regions.tsv')
    summ=[]
    for (loc,tr),x in dr.groupby(['locus','trait']):
        n=len(x); y=x[pd.to_numeric(x.P,errors='coerce').notna()].copy(); y['P']=pd.to_numeric(y.P)
        best=y.sort_values('P').iloc[0] if len(y) else None
        summ.append({'cohort':'Duroc_FE982','locus':loc,'trait':tr,'n_variants':n,'regional_alpha':0.05/max(n,1),
                     'lead_snp':best.SNP if best is not None else 'NA','lead_bp':best.BP if best is not None else 'NA',
                     'lead_beta':best.BETA if best is not None else 'NA','lead_se':best.SE if best is not None else 'NA',
                     'lead_p':best.P if best is not None else 'NA','regional_significant':bool(best is not None and best.P<0.05/max(n,1)),
                     'status':'SCREEN_ONLY_BUILD_ALLELE_AUDIT_PENDING'})
    write_table(pd.DataFrame(summ),res/'tables/ST_V19_02_Duroc_FE_region_summary.tsv')
    lw=pub/'LargeWhite_BF3727'; map_candidates=list(lw.glob('*map*.tsv'))+list(lw.glob('*map*.txt'))
    lw_status='READY' if map_candidates else 'NOT_TESTABLE_MISSING_MARKER_MAP'
    status=pd.DataFrame([
        {'dataset':'Yorkshire_Figshare_30985417','status':'ALREADY_USED_V15_NO_REDOWLOAD','detail':str(Path(a.v15_root)/'results/tables/ST_V15_01_Yorkshire_screen.tsv')},
        {'dataset':'Landrace_5923','status':'READY_FOR_GENOTYPE_QC','detail':f'{len(inv)} archive members'},
        {'dataset':'LargeWhite_3727','status':lw_status,'detail':str(map_candidates[0]) if map_candidates else 'SNP1... columns have no auditable chr/bp/alleles'},
        {'dataset':'Duroc_FE982','status':'REGIONAL_SUMMARY_EXTRACTED','detail':f'{len(dr)} rows'}])
    write_table(status,res/'qc/public_dataset_status.tsv')
    print(status.to_string(index=False)); print('PUBLIC_PREPARATION_COMPLETE='+str(work))

if __name__=='__main__': main()
