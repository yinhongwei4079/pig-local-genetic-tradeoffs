#!/usr/bin/env python3
from __future__ import annotations
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd


def glm(path_prefix: Path) -> pd.DataFrame:
    files = list(path_prefix.parent.glob(path_prefix.name + "*.glm.linear"))
    if not files: return pd.DataFrame()
    x = pd.read_csv(files[0], sep=r"\s+")
    return x[x.TEST.eq("ADD")] if "TEST" in x else x


def get(x, vid, col):
    if x.empty or "ID" not in x or col not in x: return np.nan
    y = x[x.ID.astype(str) == str(vid)]
    return np.nan if y.empty else pd.to_numeric(y.iloc[0][col], errors="coerce")


def bh(p):
    p = np.asarray(p, float); out = np.full(len(p), np.nan); ok = np.isfinite(p); pv = p[ok]
    if not len(pv): return out
    order = np.argsort(pv); ranked = pv[order] * len(pv) / np.arange(1, len(pv)+1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]; z = np.empty(len(pv)); z[order] = np.minimum(ranked, 1); out[ok] = z; return out


def main() -> None:
    p = argparse.ArgumentParser(); p.add_argument("--plan", type=Path, required=True); p.add_argument("--assoc-dir", type=Path, required=True)
    p.add_argument("--cv", type=Path, required=True); p.add_argument("--out", type=Path, required=True); a = p.parse_args()
    plan = pd.read_csv(a.plan, sep="\t"); cv = pd.read_csv(a.cv, sep="\t")
    rows = []
    for r in plan.itertuples():
        tag = f"{r.locus}.{r.trait}.{r.scale}"
        un = glm(a.assoc_dir / f"{tag}.unconditional")
        cl = glm(a.assoc_dir / f"{tag}.condition_lead")
        safe = re.sub(r"[:*/<>|]", "_", str(r.sv_id))
        cs = glm(a.assoc_dir / f"{tag}.condition_sv.{safe}")
        bsv, psv = get(un, r.sv_id, "BETA"), get(un, r.sv_id, "P")
        bsvc, psvc = get(cl, r.sv_id, "BETA"), get(cl, r.sv_id, "P")
        blead, plead = get(un, r.lead_snp, "BETA"), get(un, r.lead_snp, "P")
        bleadc, pleadc = get(cs, r.lead_snp, "BETA"), get(cs, r.lead_snp, "P")
        rows.append({**r._asdict(), "sv_beta": bsv, "sv_p": psv, "sv_beta_condition_lead": bsvc, "sv_p_condition_lead": psvc,
                     "lead_beta": blead, "lead_p": plead, "lead_beta_condition_sv": bleadc, "lead_p_condition_sv": pleadc,
                     "lead_attenuation": np.nan if not np.isfinite(blead) or blead == 0 else 1-abs(bleadc/blead)})
    out = pd.DataFrame(rows)
    if len(out):
        out["sv_q"] = bh(out.sv_p)
        out = out.merge(cv[["locus", "sv_id", "imputation_pass", "imputation_r2_min", "imputation_r2_median", "truth_carriers"]], on=["locus", "sv_id"], how="left")
        out["association_pass"] = out.sv_q < .05
        out["sv_independent_of_lead"] = out.sv_p_condition_lead < .05
        out["lead_explained_by_sv"] = (out.lead_attenuation >= .5) | ((out.lead_p < .05) & (out.lead_p_condition_sv >= .05))
        out["regulatory_support"] = pd.to_numeric(out.prior_pph4, errors="coerce") >= .8
        out["evidence_tier"] = "D: imputation only/exploratory"
        b = out.imputation_pass.fillna(False) & out.association_pass & out.regulatory_support
        out.loc[b, "evidence_tier"] = "B: validated association plus regulatory support"
        a_mask = b & out.sv_independent_of_lead & out.lead_explained_by_sv
        out.loc[a_mask, "evidence_tier"] = "A: reciprocal conditional SV mechanism"
        c = out.imputation_pass.fillna(False) & ~b
        out.loc[c, "evidence_tier"] = "C: accurately imputable but association incomplete"
    a.out.parent.mkdir(parents=True, exist_ok=True); out.to_csv(a.out, sep="\t", index=False)
    print(f"SV_MECHANISM_INTEGRATION={a.out} rows={len(out)} tierA={(out.evidence_tier.str.startswith('A').sum() if len(out) else 0)}")


if __name__ == "__main__": main()
