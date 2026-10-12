#!/usr/bin/env python3
import argparse,csv,gzip,shutil,zipfile
from pathlib import Path

def find_member(names,suffix):
    m=[x for x in names if x.endswith(suffix)]
    if len(m)!=1: raise RuntimeError(f'Expected one {suffix}; found {len(m)}')
    return m[0]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--zip',type=Path,required=True);ap.add_argument('--out-dir',type=Path,required=True);a=ap.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    prefix=a.out_dir/'SHZ_impute_513_QC'
    with zipfile.ZipFile(a.zip) as z:
        names=z.namelist()
        for ext in ['bed','bim','fam']:
            n=find_member(names,f'/SHZ_impute_513_QC.{ext}.gz')
            with z.open(n) as src,gzip.GzipFile(fileobj=src) as dec,open(str(prefix)+'.'+ext,'wb') as dst:shutil.copyfileobj(dec,dst)
        phe=find_member(names,'/0_GWAS/phe.txt')
        lines=z.read(phe).decode().strip().splitlines()
    data=[]
    for line in lines:
        x=line.split()
        if len(x)!=10: raise RuntimeError(f'Suhai 0_GWAS phenotype must have 10 columns; observed {len(x)}')
        data.append(dict(FID=x[0],IID=x[1],PC1=x[2],PC2=x[3],Sex=x[4],Batch=x[5],CT=x[6],NR=x[7],CL=x[8],NR_c=x[9]))
    fam_ids=set()
    for line in open(str(prefix)+'.fam'):
        x=line.split();fam_ids.add((x[0],x[1]))
    overlap=[r for r in data if (r['FID'],r['IID']) in fam_ids]
    if len(overlap)<500: raise RuntimeError(f'Only {len(overlap)} phenotype/genotype overlaps')
    batches=sorted({r['Batch'] for r in overlap}); sexes=sorted({r['Sex'] for r in overlap})
    covars=['PC1','PC2','CT']+[f'Sex_{s}' for s in sexes[1:]]+[f'Batch_{b}' for b in batches[1:]]
    combined=[]
    for r in overlap:
        o={'FID':r['FID'],'IID':r['IID'],'NR':r['NR'],'CL':r['CL'],'PC1':r['PC1'],'PC2':r['PC2'],'CT':r['CT']}
        for s in sexes[1:]:o[f'Sex_{s}']=int(r['Sex']==s)
        for b in batches[1:]:o[f'Batch_{b}']=int(r['Batch']==b)
        combined.append(o)
    def write(path,cols,rows=combined):
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
    write(a.out_dir/'Suhai_combined.tsv',['FID','IID','NR','CL']+covars)
    write(a.out_dir/'NR.pheno.tsv',['FID','IID','NR']);write(a.out_dir/'CL.pheno.tsv',['FID','IID','CL'])
    write(a.out_dir/'NR.covar.tsv',['FID','IID','PC1','PC2']+[x for x in covars if x.startswith('Sex_') or x.startswith('Batch_')])
    write(a.out_dir/'CL.covar.tsv',['FID','IID','PC1','PC2','CT'])
    with (a.out_dir/'Suhai_input_audit.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['metric','value']);w.writerow(['phenotype_rows',len(data)]);w.writerow(['genotype_fam_rows',len(fam_ids)]);w.writerow(['overlap_rows',len(overlap)]);w.writerow(['phenotype_schema','FID,IID,PC1,PC2,Sex,Batch,CT,NR,CL,NR_c'])
    print(f'SUHAI_PREPARE=PASS overlaps={len(overlap)} prefix={prefix}')
if __name__=='__main__':main()

