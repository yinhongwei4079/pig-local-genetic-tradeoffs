#!/usr/bin/env python3
"""Integrate four-breed SuSiE credible sets and conditional results."""
import argparse,itertools,json
from pathlib import Path
import numpy as np,pandas as pd
BREEDS=("Duroc","Landrace","Yorkshire","Pietrain")
FROZEN={"primary_BFT":97600601,"primary_LMD":97570736,"published_NR_NTLV":97595573}
ap=argparse.ArgumentParser();ap.add_argument('--analysis-root',type=Path,required=True);a=ap.parse_args();res=a.analysis_root/'results';work=a.analysis_root/'work'/'susie';out=res/'integration';out.mkdir(parents=True,exist_ok=True)
cs_rows=[];member_rows=[];top_rows=[];frozen_rows=[];cond_rows=[];cs_sets={}
for b in BREEDS:
    v=pd.read_csv(work/f'{b}.variants.tsv',sep='\t');pip=pd.read_csv(res/'susie'/f'{b}.pip.tsv',sep='\t');cs=pd.read_csv(res/'susie'/f'{b}.credible_sets.tsv',sep='\t')
    vm=v[['variant_ID','BP']].merge(pip,on='variant_ID',how='left',validate='one_to_one');top=vm.nlargest(20,'PIP').copy();top.insert(0,'breed',b);top_rows.append(top)
    membership={}
    for _,r in cs.iterrows():
        idx=[int(x)-1 for x in str(r['variable']).split(',') if str(x).strip()]
        if any(i<0 or i>=len(v) for i in idx):raise RuntimeError(f'{b} CS index outside variant table')
        m=vm.iloc[idx].copy();csid=int(r['cs']);membership[csid]=set(m.variant_ID);cs_sets[(b,csid)]=set(m.variant_ID)
        lead=m.loc[m.PIP.idxmax()];flags={k:int((m.BP==bp).any()) for k,bp in FROZEN.items()}
        cs_rows.append({'breed':b,'cs':csid,'cs_size':len(m),'cs_log10bf':r['cs_log10bf'],'cs_avg_r2':r['cs_avg_r2'],'cs_min_r2':r['cs_min_r2'],'lead_variant':lead.variant_ID,'lead_bp':int(lead.BP),'lead_pip':float(lead.PIP),'min_bp':int(m.BP.min()),'max_bp':int(m.BP.max()),'span_bp':int(m.BP.max()-m.BP.min()),**flags})
        for rank,(_,q) in enumerate(m.sort_values('PIP',ascending=False).iterrows(),1):member_rows.append({'breed':b,'cs':csid,'rank_within_cs':rank,'variant_ID':q.variant_ID,'BP':int(q.BP),'PIP':float(q.PIP)})
    for label,bp in FROZEN.items():
        hit=vm[vm.BP==bp];row={'breed':b,'target':label,'BP':bp,'present':len(hit)==1,'PIP':np.nan,'credible_sets':''}
        if len(hit)==1:
            h=hit.iloc[0];row['variant_ID']=h.variant_ID;row['PIP']=float(h.PIP);row['credible_sets']=','.join(str(c) for c,s in membership.items() if h.variant_ID in s)
        frozen_rows.append(row)
    c=pd.read_csv(res/'conditional'/f'{b}.condition_breed_lead.tsv',sep='\t');alpha=.05/max(len(c)-1,1);c2=c[np.isfinite(c.p_conditional)].sort_values('p_conditional');lead=c2.iloc[0]
    cond_rows.append({'breed':b,'n_variants':len(c),'bonferroni_alpha':alpha,'min_p_conditional':float(lead.p_conditional),'top_residual_variant':lead.variant_ID,'top_residual_bp':int(lead.BP),'top_residual_z':float(lead.z_conditional),'n_bonferroni_significant':int((c.p_conditional<alpha).sum()),'residual_signal_after_lead':bool(lead.p_conditional<alpha)})
pair_rows=[]
for b1,b2 in itertools.combinations(BREEDS,2):
    keys1=[k for k in cs_sets if k[0]==b1];keys2=[k for k in cs_sets if k[0]==b2]
    for k1 in keys1:
        for k2 in keys2:
            s1,s2=cs_sets[k1],cs_sets[k2];inter=s1&s2;union=s1|s2
            m1=[x for x in member_rows if x['breed']==b1 and x['cs']==k1[1]];m2=[x for x in member_rows if x['breed']==b2 and x['cs']==k2[1]]
            bp1={x['variant_ID']:x['BP'] for x in m1};bp2={x['variant_ID']:x['BP'] for x in m2}
            pair_rows.append({'breed1':b1,'cs1':k1[1],'breed2':b2,'cs2':k2[1],'n1':len(s1),'n2':len(s2),'intersection_n':len(inter),'union_n':len(union),'jaccard':len(inter)/len(union) if union else np.nan,'shared_variants':','.join(sorted(inter)),'lead_distance_bp':abs(next(x['lead_bp'] for x in cs_rows if x['breed']==b1 and x['cs']==k1[1])-next(x['lead_bp'] for x in cs_rows if x['breed']==b2 and x['cs']==k2[1])),'interval_overlap_bp':max(0,min(max(bp1.values()),max(bp2.values()))-max(min(bp1.values()),min(bp2.values()))+1)})
pd.DataFrame(cs_rows).sort_values(['breed','cs']).to_csv(out/'ST_V20_01_credible_set_summary.tsv',sep='\t',index=False)
pd.DataFrame(member_rows).sort_values(['breed','cs','rank_within_cs']).to_csv(out/'ST_V20_02_credible_set_members.tsv',sep='\t',index=False)
pd.concat(top_rows).to_csv(out/'ST_V20_03_top_PIP.tsv',sep='\t',index=False)
pd.DataFrame(frozen_rows).to_csv(out/'ST_V20_04_frozen_variants.tsv',sep='\t',index=False)
pd.DataFrame(pair_rows).sort_values(['breed1','breed2','jaccard'],ascending=[True,True,False]).to_csv(out/'ST_V20_05_cross_breed_CS_overlap.tsv',sep='\t',index=False)
pd.DataFrame(cond_rows).to_csv(out/'ST_V20_06_conditional_residual.tsv',sep='\t',index=False)
diag_rows=[]
for b in BREEDS:
    p=res/'diagnostics'/f'{b}.diagnostic_summary.tsv'
    if p.exists():diag_rows.append(pd.read_csv(p,sep='\t'))
diag=pd.concat(diag_rows,ignore_index=True) if diag_rows else pd.DataFrame(columns=['breed','status'])
diag.to_csv(out/'ST_V20_07_z_LD_diagnostics.tsv',sep='\t',index=False)
ncs={b:sum(x['breed']==b for x in cs_rows) for b in BREEDS};all_single=all(v==1 for v in ncs.values());any_overlap=any(x['intersection_n']>0 for x in pair_rows);all_residual=all(x['residual_signal_after_lead'] for x in cond_rows)
pair_best=pd.DataFrame(pair_rows).groupby(['breed1','breed2'],as_index=False).intersection_n.max()
all_six_pairs_overlap=len(pair_best)==6 and bool((pair_best.intersection_n>0).all())
diag_complete=set(diag.get('breed',[]))==set(BREEDS)
diag_pass=diag_complete and bool((diag.status=='PASS').all())
if not diag_pass:
    decision='REVIEW_Z_LD_INCONSISTENCY'
elif max(ncs.values())>1:
    decision='MULTI_COMPONENT_WITH_CROSS_BREED_HETEROGENEITY'
elif all_single and all_six_pairs_overlap and not all_residual:
    decision='SHARED_SINGLE_COMPONENT_SUPPORTED'
else:
    decision='CROSS_BREED_COMPONENT_HETEROGENEITY'
json.dump({'credible_set_counts':ncs,'any_exact_cross_breed_cs_overlap':any_overlap,'all_six_breed_pairs_have_exact_overlap':all_six_pairs_overlap,'all_breeds_residual_after_lead':all_residual,'z_LD_diagnostics_complete':diag_complete,'z_LD_diagnostics_pass':diag_pass,'decision':decision,'caution':'Approximate conditional results are supporting evidence; final interpretation requires PASS z-LD diagnostics and biological review.'},(out/'integration_decision.json').open('w'),indent=2)
print(pd.DataFrame(cs_rows).to_string(index=False));print(pd.DataFrame(cond_rows).to_string(index=False));print(f'INTEGRATION_DECISION={decision}');print(f'INTEGRATION_COMPLETE={out}')
