#!/usr/bin/env python3
import argparse, csv, gzip, io, re, tarfile
from pathlib import Path

GENES={'ENSSSCG00000038231':'ABCD4','ENSSSCG00000002357':'ALDH6A1'}
PRIMARY={'ABCD4':{'Adipose','Muscle'},'ALDH6A1':{'Muscle','Liver'}}

def tissue_from(name):
    b=Path(name).name
    return b.split('.cis_qtl')[0]

def read_member(tf,m):
    raw=tf.extractfile(m).read()
    if m.name.endswith('.gz'): raw=gzip.decompress(raw)
    return raw.decode('utf-8','replace')

def variant_bp(v):
    m=re.match(r'(?:chr)?(\d+)[_:](\d+)',str(v)); return int(m.group(2)) if m else None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--permutation-archive',type=Path,required=True)
    ap.add_argument('--gtf',type=Path,required=True)
    ap.add_argument('--out-dir',type=Path,required=True)
    ap.add_argument('--start',type=int,default=95500001);ap.add_argument('--end',type=int,default=99500000)
    a=ap.parse_args(); a.out_dir.mkdir(parents=True,exist_ok=True)
    annotations=[]
    op=gzip.open if a.gtf.suffix=='.gz' else open
    with op(a.gtf,'rt',encoding='utf-8') as f:
        for line in f:
            if line.startswith('#'): continue
            x=line.rstrip().split('\t')
            if len(x)<9 or x[2]!='gene': continue
            gid=re.search(r'gene_id "([^"]+)',x[8]); name=re.search(r'gene_name "([^"]+)',x[8])
            if gid and gid.group(1) in GENES:
                annotations.append({'gene_id':gid.group(1),'gene_symbol':name.group(1) if name else GENES[gid.group(1)],'chr':x[0],'start':x[3],'end':x[4],'strand':x[6]})
    rows=[]
    with tarfile.open(a.permutation_archive) as tf:
        for m in tf.getmembers():
            if not m.isfile() or 'cis_qtl' not in m.name: continue
            tissue=tissue_from(m.name)
            data=io.StringIO(read_member(tf,m)); rd=csv.DictReader(data,delimiter='\t')
            for r in rd:
                gid=r.get('group_id','')
                if gid not in GENES: continue
                bp=variant_bp(r.get('variant_id',''))
                out={'tissue':tissue,'gene_id':gid,'gene_symbol':GENES[gid],'event_id':r.get('phenotype_id',''),'variant_id':r.get('variant_id',''),'variant_bp':bp,'slope':r.get('slope',''),'slope_se':r.get('slope_se',''),'pval_nominal':r.get('pval_nominal',''),'pval_beta':r.get('pval_beta',''),'qval':r.get('qval',''),'is_eGene':r.get('is_eGene',''),'analysis_class':'PRIMARY' if tissue in PRIMARY[GENES[gid]] else 'DESCRIPTIVE_OTHER_TISSUE'}
                try: out['in_P1L0136']=a.start<=bp<=a.end
                except TypeError: out['in_P1L0136']=False
                try: out['preregistered_pass']=float(out['qval'])<0.05 and str(out['is_eGene']).upper()=='TRUE' and out['analysis_class']=='PRIMARY'
                except Exception: out['preregistered_pass']=False
                rows.append(out)
    cols=['tissue','gene_id','gene_symbol','event_id','variant_id','variant_bp','slope','slope_se','pval_nominal','pval_beta','qval','is_eGene','analysis_class','in_P1L0136','preregistered_pass']
    with (a.out_dir/'PigGTEx_candidate_sQTL.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter='\t');w.writeheader();w.writerows(rows)
    with (a.out_dir/'candidate_gene_annotation.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=['gene_id','gene_symbol','chr','start','end','strand'],delimiter='\t');w.writeheader();w.writerows(annotations)
    primary=[r for r in rows if r['analysis_class']=='PRIMARY']
    passed=[r for r in primary if r['preregistered_pass']]
    summary=[]
    for gene in ['ABCD4','ALDH6A1']:
        for tissue in sorted(PRIMARY[gene]):
            subset=[r for r in rows if r['gene_symbol']==gene and r['tissue']==tissue]
            good=[r for r in subset if r['preregistered_pass']]
            summary.append({'gene_symbol':gene,'tissue':tissue,'tested':len(subset),'passed':len(good),'best_qval':min([float(r['qval']) for r in subset],default=''),'best_event':min(subset,key=lambda r:float(r['qval']))['event_id'] if subset else '','status':'PASS' if good else ('FAIL' if subset else 'NOT_TESTABLE')})
    with (a.out_dir/'PigGTEx_preregistered_summary.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=summary[0].keys(),delimiter='\t');w.writeheader();w.writerows(summary)
    print(f'PIGGTEX_CANDIDATE_EXTRACTION=PASS rows={len(rows)} primary={len(primary)} passed={len(passed)}')
if __name__=='__main__': main()

