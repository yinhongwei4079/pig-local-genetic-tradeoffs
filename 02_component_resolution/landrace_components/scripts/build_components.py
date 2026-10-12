#!/usr/bin/env python3
import os
from pathlib import Path
import pandas as pd
from v20lib import read_table, write_table


def main():
    root=Path(os.environ["ANALYSIS_ROOT"])
    loci=read_table(Path(os.environ["CODE_ROOT"])/"config"/"frozen_bft_loci.tsv")
    cojo_path=root/"results"/"tables"/"ST_V20_04_COJO_independent_signals.tsv"
    cojo=read_table(cojo_path) if cojo_path.exists() and cojo_path.stat().st_size else pd.DataFrame()
    rows=[]
    for r in loci.itertuples(index=False):
        centers=[(int(r.primary_bp),"discovery_primary"),(int(r.landrace_lead_bp),"landrace_lead")]
        if len(cojo) and "locus" in cojo and "bp" in cojo:
            for bp in pd.to_numeric(cojo.loc[cojo.locus.eq(r.locus),"bp"],errors="coerce").dropna().astype(int):
                centers.append((bp,"cojo_signal"))
        centers=sorted(set(centers))
        intervals=[]
        for bp,role in centers:
            lo=max(int(r.start),bp-500_000); hi=min(int(r.end),bp+500_000)
            if intervals and lo <= intervals[-1][1]:
                intervals[-1][1]=max(intervals[-1][1],hi); intervals[-1][2].append(bp); intervals[-1][3].append(role)
            else:
                intervals.append([lo,hi,[bp],[role]])
        for i,(lo,hi,bps,roles) in enumerate(intervals,1):
            rows.append({"component_id":f"{r.locus}_C{i}","locus":r.locus,"chr":int(r.chr),"start":lo,"end":hi,"center_bp":";".join(map(str,bps)),"center_role":";".join(roles),"window_rule":"merged +/-500kb around frozen/COJO centers"})
    out=pd.DataFrame(rows)
    write_table(out,root/"results"/"tables"/"ST_V20_06_finemap_components.tsv")
    write_table(out,root/"work"/"finemap"/"component_manifest.tsv")
    print(f"FINEMAP_COMPONENTS={len(out)}")


if __name__=="__main__": main()
