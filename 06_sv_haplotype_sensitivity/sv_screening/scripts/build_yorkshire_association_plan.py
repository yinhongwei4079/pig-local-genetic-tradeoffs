#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def read_pvar(path: Path) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t", comment="##", dtype=str)
    x.columns = [c.lstrip("#") for c in x.columns]
    x["POS"] = pd.to_numeric(x.POS)
    x["CHROM"] = x.CHROM.str.replace("chr", "", case=False, regex=False)
    return x


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--screen", type=Path, required=True); p.add_argument("--cv", type=Path, required=True)
    p.add_argument("--match", type=Path, required=True); p.add_argument("--pgen-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True); a = p.parse_args()
    screen = pd.read_csv(a.screen, sep="\t"); cv = pd.read_csv(a.cv, sep="\t"); match = pd.read_csv(a.match, sep="\t")
    cv = cv[cv.imputation_pass == True]
    match = match[match.matched == True]
    rows = []
    for loc in screen[screen.status == "TESTED"].itertuples():
        pvar_path = a.pgen_dir / f"{loc.locus}.imputed.pvar"
        if not pvar_path.exists(): continue
        pvar = read_pvar(pvar_path)
        lead_pos = int(str(loc.shared_key).split(":")[1])
        leads = pvar[(pvar.CHROM == str(int(loc.chr))) & (pvar.POS == lead_pos)]
        if leads.empty: continue
        lead_id = leads.iloc[0].ID
        svs = match[match.locus == loc.locus].merge(cv[["locus", "sv_id"]].drop_duplicates(), left_on=["locus", "vcf_id"], right_on=["locus", "sv_id"])
        for sv in svs.itertuples():
            if not (pvar.ID == sv.vcf_id).any(): continue
            for trait in (loc.trait1, loc.trait2):
                for scale in ("raw", "INT"):
                    rows.append({"locus": loc.locus, "chr": int(loc.chr), "trait": trait, "scale": scale,
                                 "pheno": trait if scale == "raw" else trait + "_INT", "lead_snp": lead_id,
                                 "sv_id": sv.vcf_id, "prior_gene": sv.gene, "prior_tissue": sv.tissue, "prior_pph4": sv.pph4})
    out = pd.DataFrame(rows); a.out.parent.mkdir(parents=True, exist_ok=True); out.to_csv(a.out, sep="\t", index=False)
    print(f"YORKSHIRE_ASSOCIATION_PLAN={a.out} rows={len(out)}")


if __name__ == "__main__": main()
