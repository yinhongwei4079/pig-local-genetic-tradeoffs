#!/usr/bin/env python3
import argparse,csv,json
from pathlib import Path
def read(p):
    if not p.exists() or not p.stat().st_size:return []
    with p.open(encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))
def table(rows):
    if not rows:return '_Not available at this stage._\n'
    cols=list(rows[0]);return '| '+' | '.join(cols)+' |\n|'+'|'.join(['---']*len(cols))+'|\n'+''.join('| '+' | '.join(str(r.get(c,'')) for c in cols)+' |\n' for r in rows)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--result-dir',type=Path,required=True);a=ap.parse_args()
    integ=json.loads((a.result_dir/'integration/P1L0136_integration_decision.json').read_text())
    sections=[('# P1L0136 unified preregistered validation report\n',None),('## Locked interpretation\n',None),(f"Overall evidence tier: **{integ['tier']}**. Evidence is triangulated across cohorts; only same-animal analyses are described as individual-level paths.\n",None)]
    sections.append(('## Existing four-breed NR evidence (imported from v20; not rerun)\n',None));sections.append((table(read(a.result_dir/'integration/V20_existing_four_breed_NR_evidence.tsv')),None))
    for title,path in [('Suhai skeletal/carcass validation',a.result_dir/'suhai/Suhai_preregistered_summary.tsv'),('PigGTEx splicing',a.result_dir/'piggtex/PigGTEx_preregistered_summary.tsv'),('Pietrain BFT/LMD replication',a.result_dir/'pietrain/Pietrain_preregistered_summary.tsv'),('Four-population carcass bridge',a.result_dir/'four_population/FourPopulation_preregistered_summary.tsv')]:sections.append((f'## {title}\n',None));sections.append((table(read(path)),None))
    sections.append(('## Interpretation boundary\n',None));sections.append(('Passing evidence supports a multi-component regional model connecting skeletal geometry, adipose/muscle regulation and carcass allocation. The already completed four-breed NR analysis is imported as frozen external evidence and is not counted as newly generated v21 data. The 2023 four-population rib-proportion/carcass study is a separate cohort; rib proportion is not rib number or thoracolumbar vertebral count. Separate cohorts are not merged into an individual-level mediation estimate. All prespecified null and not-testable outcomes remain in the tables.\n',None))
    out='\n'.join(x[0] for x in sections);p=a.result_dir/'P1L0136_v21_preregistered_report.md';p.write_text(out,encoding='utf-8');print(f'V21_REPORT={p}')
if __name__=='__main__':main()

