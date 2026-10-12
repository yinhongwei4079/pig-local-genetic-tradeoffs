#!/usr/bin/env python3
import argparse
import re
from pathlib import Path
import pandas as pd


def clean(s): return re.sub(r"[^a-z0-9]", "", str(s).lower())


def choose(cols, terms):
    lut = {clean(c): c for c in cols}
    for t in terms:
        if clean(t) in lut: return lut[clean(t)]
    for c in cols:
        if any(clean(t) in clean(c) for t in terms): return c
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", required=True)
    ap.add_argument("--loci", required=True)
    ap.add_argument("--credible-sets", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--flank", type=int, default=10000)
    args = ap.parse_args()
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    book = pd.ExcelFile(args.xlsx)
    audit, catalogs = [], []
    preferred_sheet = "Tab.S3" if "Tab.S3" in book.sheet_names else None
    for sheet in book.sheet_names:
        preview = pd.read_excel(book, sheet_name=sheet, header=None, nrows=12)
        header_row = 0
        for i in range(len(preview)):
            vals = {clean(v) for v in preview.iloc[i].dropna().tolist()}
            if ("chr" in vals or "chromosome" in vals) and ("start" in vals or "position" in vals):
                header_row = i
                break
        # Read only headers for non-target sheets.  The supplementary workbook
        # contains large unrelated tables and repeatedly loading every sheet
        # adds substantial runtime without adding SV coordinates.
        use_full = sheet == preferred_sheet or preferred_sheet is None
        x = pd.read_excel(book, sheet_name=sheet, header=header_row,
                          nrows=None if use_full else 0)
        cc = choose(x.columns, ["chr", "chromosome"])
        sc = choose(x.columns, ["start", "pos", "position"])
        ec = choose(x.columns, ["end", "stop"])
        tc = choose(x.columns, ["svtype", "type"])
        usable = cc is not None and sc is not None
        audit.append({"sheet": sheet, "header_row_zero_based": header_row,
                      "rows_loaded": len(x), "fully_loaded": use_full,
                      "chr_col": cc, "start_col": sc,
                      "end_col": ec, "type_col": tc, "usable": usable})
        if usable and use_full:
            z = pd.DataFrame({"chr": x[cc].astype(str).str.replace("chr", "", regex=False),
                              "start": pd.to_numeric(x[sc], errors="coerce")})
            z["end"] = pd.to_numeric(x[ec], errors="coerce") if ec else z.start
            z["svtype"] = x[tc].astype(str) if tc else "NA"
            z["source_sheet"] = sheet
            z["source_row"] = range(header_row + 2, header_row + len(z) + 2)
            catalogs.append(z.dropna(subset=["start", "end"]))
            if preferred_sheet is None:
                # Fall back to the first usable sheet only when Tab.S3 is absent.
                preferred_sheet = sheet
    pd.DataFrame(audit).to_csv(out / "sv_workbook_audit.tsv", sep="\t", index=False)
    if not catalogs: raise RuntimeError("No SV-coordinate sheet could be recognized; inspect sv_workbook_audit.tsv")
    sv = pd.concat(catalogs, ignore_index=True).drop_duplicates(["chr", "start", "end", "svtype"])
    loci = pd.read_csv(args.loci, sep="\t", dtype={"chr": str}, keep_default_na=False)
    hits = []
    for r in loci.to_dict("records"):
        h = sv[(sv.chr == str(r["chr"])) & (sv.end >= int(r["start"])) & (sv.start <= int(r["stop"]))].copy()
        h["locus"] = r["locus"]; h["overlap_class"] = "inside_candidate_region"; hits.append(h)
    pd.concat(hits, ignore_index=True).to_csv(out / "sv_region_overlaps.tsv", sep="\t", index=False)

    cs = pd.read_csv(args.credible_sets, sep="\t")
    p = cs.SNP.astype(str).str.split("_", expand=True)
    cs["chr"] = p[0]; cs["pos"] = pd.to_numeric(p[1], errors="coerce")
    near = []
    for r in cs.dropna(subset=["pos"]).to_dict("records"):
        h = sv[(sv.chr == str(r["chr"])) & (sv.end >= r["pos"]-args.flank) &
               (sv.start <= r["pos"]+args.flank)].copy()
        if len(h):
            h["locus"] = r["locus"]; h["trait"] = r["trait"]; h["credible_snp"] = r["SNP"]
            h["pip"] = r["pip"]; h["distance_to_snp"] = ((h.start+h.end)/2-r["pos"]).abs()
            near.append(h)
    pd.concat(near, ignore_index=True).to_csv(out / "sv_credible_set_nearby.tsv", sep="\t", index=False) if near else \
        pd.DataFrame(columns=["locus","trait","credible_snp"]).to_csv(out / "sv_credible_set_nearby.tsv", sep="\t", index=False)
    print(f"SV_OVERLAP_COMPLETE catalog={len(sv)} region_hits={sum(map(len,hits))}")


if __name__ == "__main__":
    main()
