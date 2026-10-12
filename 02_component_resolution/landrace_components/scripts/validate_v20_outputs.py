#!/usr/bin/env python3
import os
from pathlib import Path

import pandas as pd

from v20lib import read_table, write_table


def load(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return pd.DataFrame()
    return read_table(path)


def add(gates, gate, passed, detail):
    gates.append({"gate": gate, "status": "PASS" if passed else "FAIL", "detail": str(detail)})


def main():
    root = Path(os.environ["ANALYSIS_ROOT"])
    tab = root / "results" / "tables"
    qc = root / "results" / "qc"
    gates = []

    ld = load(tab / "ST_V20_02_Landrace_pairwise_LD.tsv")
    add(gates, "four_pairwise_LD_results", len(ld) == 4 and "r2" in ld and ld.r2.notna().all(), f"rows={len(ld)}")

    al = load(tab / "ST_V20_03_Discovery_Landrace_allele_alignment.tsv")
    frozen = al[al.site_role.eq("frozen_primary")] if "site_role" in al else pd.DataFrame()
    landlead = al[al.site_role.eq("landrace_lead")] if "site_role" in al else pd.DataFrame()
    ok_frozen = len(frozen) == 4 and "status" in frozen and frozen.status.eq("PASS").all()
    add(gates, "four_frozen_primary_sites_aligned", ok_frozen, f"rows={len(frozen)}; pass={int(frozen.status.eq('PASS').sum()) if 'status' in frozen else 0}")
    # A Landrace-discovered lead can be absent from the discovery LD-intersection
    # panel.  That is cross-panel missingness, not failed alignment.  These rows
    # are retained as an explicit limitation; only a missing Landrace lead or an
    # unrecognised status is a computational failure.
    allowed = {"PASS", "MISSING_DISCOVERY", "BLOCKED_ALLELE_AMBIGUITY"}
    ok_landlead = len(landlead) == 4 and "status" in landlead and landlead.status.isin(allowed).all()
    counts = landlead.status.value_counts(dropna=False).to_dict() if "status" in landlead else {}
    add(gates, "four_landrace_leads_availability_audited", ok_landlead, counts)
    if ok_landlead and not landlead.status.eq("PASS").all():
        gates.append({"gate": "landrace_lead_cross_panel_alignment", "status": "PASS_WITH_LIMITATION", "detail": str(counts)})

    cojo_run = load(qc / "cojo_run_status.tsv")
    ok_cojo = len(cojo_run) == 16 and "status" in cojo_run and cojo_run.status.eq("PASS").all()
    add(gates, "sixteen_COJO_runs", ok_cojo, f"rows={len(cojo_run)}; pass={int(cojo_run.status.eq('PASS').sum()) if 'status' in cojo_run else 0}")

    fm = load(qc / "finemap_run_status.tsv")
    ok_fm = len(fm) > 0 and "status" in fm and fm.status.eq("PASS").all()
    add(gates, "all_predefined_components_finemapped", ok_fm, f"rows={len(fm)}; pass={int(fm.status.eq('PASS').sum()) if 'status' in fm else 0}")

    cs = load(tab / "ST_V20_08_cross_population_CS_comparison.tsv")
    add(gates, "cross_population_CS_reported", len(cs) > 0, f"rows={len(cs)}")

    ev = load(tab / "ST_V20_09_integrated_evidence.tsv")
    add(gates, "four_integrated_locus_decisions", len(ev) == 4, f"rows={len(ev)}")

    out = pd.DataFrame(gates)
    write_table(out, qc / "v20_strict_validation.tsv")
    print(out.to_string(index=False))
    if out.status.eq("FAIL").any():
        raise RuntimeError("V20 strict validation failed; inspect v20_strict_validation.tsv before interpretation")
    print("V20_STRICT_VALIDATION=PASS")


if __name__ == "__main__":
    main()
