#!/usr/bin/env python3
import os
from pathlib import Path
import pandas as pd
from v20lib import read_table, write_table


def read_optional(paths):
    for p in paths:
        if p.exists() and p.stat().st_size:
            try:
                return pd.read_csv(p, sep=r"\s+", low_memory=False), str(p)
            except pd.errors.EmptyDataError:
                pass
    return pd.DataFrame(), ""


def col(df, *names):
    lut = {str(c).lower(): c for c in df.columns}
    for n in names:
        if n.lower() in lut:
            return lut[n.lower()]
    return None


def main():
    root = Path(os.environ["ANALYSIS_ROOT"])
    work = root / "work" / "cojo"
    loci = read_table(Path(os.environ["CODE_ROOT"]) / "config" / "frozen_bft_loci.tsv")
    selected, conditional = [], []
    for r in loci.itertuples(index=False):
        jma, src = read_optional([work/f"{r.locus}.stepwise.jma.cojo", work/f"{r.locus}.stepwise.jma"])
        if len(jma):
            snpc = col(jma, "SNP"); bpc = col(jma, "bp"); pc = col(jma, "pJ", "p")
            bc = col(jma, "bJ", "b"); sec = col(jma, "bJ_se", "se")
            for _, x in jma.iterrows():
                selected.append({"locus":r.locus,"snp":x.get(snpc),"bp":x.get(bpc),"beta_joint":x.get(bc),"se_joint":x.get(sec),"p_joint":x.get(pc),"source":src})
        for label, stem in [("primary", "cond_primary"),("landrace_lead","cond_landlead"),("both","cond_both")]:
            cma, csrc = read_optional([work/f"{r.locus}.{stem}.cma.cojo", work/f"{r.locus}.{stem}.cma"])
            if not len(cma):
                conditional.append({"locus":r.locus,"conditioned_on":label,"status":"NO_CMA_OUTPUT","n_tested":0})
                continue
            snpc=col(cma,"SNP"); bpc=col(cma,"bp"); pc=col(cma,"pC","p"); bc=col(cma,"bC","b"); sec=col(cma,"bC_se","se")
            pnum=pd.to_numeric(cma[pc],errors="coerce") if pc else pd.Series(dtype=float)
            idx=pnum.idxmin() if pnum.notna().any() else None
            best=cma.loc[idx] if idx is not None else pd.Series(dtype=object)
            conditional.append({"locus":r.locus,"conditioned_on":label,"status":"PASS","n_tested":len(cma),"min_conditional_p":pnum.min() if len(pnum) else None,"top_conditional_snp":best.get(snpc),"top_conditional_bp":best.get(bpc),"top_conditional_beta":best.get(bc),"top_conditional_se":best.get(sec),"source":csrc})
    sel = pd.DataFrame(selected, columns=["locus","snp","bp","beta_joint","se_joint","p_joint","source"])
    con = pd.DataFrame(conditional)
    write_table(sel, root/"results"/"tables"/"ST_V20_04_COJO_independent_signals.tsv")
    write_table(con, root/"results"/"tables"/"ST_V20_05_COJO_conditional.tsv")
    print(f"COJO_SUMMARY_COMPLETE selected={len(sel)} conditional={len(con)}")


if __name__ == "__main__":
    main()
