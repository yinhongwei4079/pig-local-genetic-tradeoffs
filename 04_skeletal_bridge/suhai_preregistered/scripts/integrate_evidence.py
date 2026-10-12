#!/usr/bin/env python3
import argparse,csv,json
from pathlib import Path

def read(path):
    if not path.exists() or path.stat().st_size==0:return []
    with path.open(encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))
def truth(v):return str(v).strip().lower() in {'true','1','yes','pass'}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--result-dir',type=Path,required=True);ap.add_argument('--out-dir',type=Path,required=True);ap.add_argument('--v20-integration',type=Path);a=ap.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
    pig=read(a.result_dir/'piggtex/PigGTEx_preregistered_summary.tsv')
    suh=read(a.result_dir/'suhai/Suhai_preregistered_summary.tsv')
    piet=read(a.result_dir/'pietrain/Pietrain_preregistered_summary.tsv')
    carc=read(a.result_dir/'four_population/FourPopulation_preregistered_summary.tsv')
    pig_pass=sum(r.get('status')=='PASS' for r in pig)
    suh_pass=sum(r.get('status')=='PASS' for r in suh)
    piet_pass=sum(r.get('status')=='PASS' for r in piet)
    carc_pass=sum(r.get('status')=='PASS' for r in carc)
    v20_required=['ST_V20_01_credible_set_summary.tsv','ST_V20_05_cross_breed_CS_overlap.tsv','ST_V20_06_conditional_residual.tsv']
    v20_decision='NOT_AVAILABLE'
    v20_complete=False
    if a.v20_integration and a.v20_integration.exists():
        decision_path=a.v20_integration/'integration_decision.json'
        if not decision_path.exists():decision_path=a.v20_integration/'P1L0136_integration_decision.json'
        if decision_path.exists():
            try:v20_decision=json.loads(decision_path.read_text(encoding='utf-8')).get('decision','UNKNOWN')
            except Exception:v20_decision='UNREADABLE_DECISION'
        v20_complete=all((a.v20_integration/x).exists() and (a.v20_integration/x).stat().st_size>0 for x in v20_required)
    axes={'PigGTEx_splicing':pig_pass>0,'Suhai_skeletal_carcass':suh_pass>0,'Pietrain_BFT_LMD':piet_pass>0,'FourPopulation_2012_bridge':carc_pass>0,'FourBreed_NR_component_existing':v20_complete}
    n=sum(axes.values())
    skeletal_axis=axes['Suhai_skeletal_carcass'] or axes['FourPopulation_2012_bridge'] or axes['FourBreed_NR_component_existing']
    if axes['Pietrain_BFT_LMD'] and skeletal_axis and axes['PigGTEx_splicing']: tier='Tier A'
    elif n>=2:tier='Tier B'
    elif n==1:tier='Tier C'
    else:tier='Tier D'
    ledger=[]
    for k,v in axes.items():ledger.append({'evidence_axis':k,'passed':v,'status':'PASS' if v else 'FAIL_OR_NOT_TESTABLE'})
    with (a.out_dir/'P1L0136_evidence_ledger.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=ledger[0].keys(),delimiter='\t');w.writeheader();w.writerows(ledger)
    v20_row={'evidence_source':'Four-breed NR study already analysed in v20','status':'PASS' if v20_complete else 'NOT_AVAILABLE','decision':v20_decision,'integration_directory':str(a.v20_integration or '')}
    with (a.out_dir/'V20_existing_four_breed_NR_evidence.tsv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=v20_row.keys(),delimiter='\t');w.writeheader();w.writerow(v20_row)
    decision={'tier':tier,'axes_passed':n,'axes':axes,'v20_existing_NR_decision':v20_decision,'interpretation_rule':'Triangulation across cohorts; individual-level mediation is allowed only within a cohort containing genotype, mediator and outcome in the same animals.','post_hoc_candidates_added':False}
    (a.out_dir/'P1L0136_integration_decision.json').write_text(json.dumps(decision,indent=2),encoding='utf-8')
    print(f'V21_INTEGRATION_COMPLETE tier={tier} axes={n}')
if __name__=='__main__':main()
