#!/usr/bin/env python3
import argparse, csv, gzip, re
from pathlib import Path


GENE_RE = re.compile(r"ENSSSCG\d+")
VAR_RE = re.compile(r"^(?:chr)?(\d+)[_:](\d+)[_:]([ACGTN]+)[_:]([ACGTN]+)$", re.I)


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_gtf(path):
    genes = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)"', parts[8]))
            gid = attrs.get("gene_id", "").split(".")[0]
            if gid:
                genes[gid] = (attrs.get("gene_name", gid), attrs.get("gene_biotype", attrs.get("gene_type", "")))
    return genes


def parse_variant(value):
    match = VAR_RE.match(str(value).strip())
    if not match:
        return None
    return int(match.group(1)), int(match.group(2)), match.group(3).upper(), match.group(4).upper()


def fnum(value):
    try:
        return float(value)
    except Exception:
        return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--loci", type=Path, required=True)
    ap.add_argument("--candidates", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    loci = read_tsv(args.loci)
    for row in loci:
        row["chr"] = int(row["chr"]); row["start"] = int(row["start"]); row["end"] = int(row["end"])
    by_chr = {}
    for row in loci:
        by_chr.setdefault(row["chr"], []).append(row)
    genes = parse_gtf(args.gtf)
    candidates = read_tsv(args.candidates)
    candidate_ids = {(r["locus"], r["gene_id"].split(".")[0], q.strip()) for r in candidates if r["gene_id"] for q in r["qtl_type"].split(",")}
    candidate_symbols = {(r["locus"], r["gene_symbol"].upper(), q.strip()) for r in candidates if r["gene_symbol"] for q in r["qtl_type"].split(",")}

    columns = ["qtl_type", "tissue", "locus", "chr", "bp", "ref", "alt", "variant_id",
               "phenotype_id", "gene_id", "gene_symbol", "gene_biotype", "tss_distance", "af",
               "ma_samples", "ma_count", "pval_nominal", "slope", "slope_se", "candidate_class"]
    outputs, writers, handles = {}, {}, {}
    for qtl_type in ("eQTL", "sQTL"):
        path = args.out_dir / f"full_{qtl_type}_locked_loci.tsv.gz"
        handle = gzip.open(path, "wt", encoding="utf-8", newline="")
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader(); outputs[qtl_type] = path; writers[qtl_type] = writer; handles[qtl_type] = handle

    qc = []
    try:
        for item in read_tsv(args.manifest):
            path = args.root / item["relative_path"]
            expected = int(item["expected_size"])
            if not path.is_file() or path.stat().st_size != expected:
                qc.append({"qtl_type": item["qtl_type"], "tissue": item["tissue"], "input": str(path),
                           "rows_scanned": 0, "rows_retained": 0, "status": "SKIPPED_SIZE_OR_MISSING"})
                continue
            scanned = retained = 0
            with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as inp:
                reader = csv.DictReader(inp, delimiter="\t")
                needed = {"phenotype_id", "variant_id", "pval_nominal", "slope", "slope_se"}
                if not needed.issubset(set(reader.fieldnames or [])):
                    raise RuntimeError(f"{path}: missing columns {sorted(needed - set(reader.fieldnames or []))}")
                for row in reader:
                    scanned += 1
                    variant = parse_variant(row.get("variant_id", ""))
                    if not variant:
                        continue
                    chrom, bp, ref, alt = variant
                    hit = next((loc for loc in by_chr.get(chrom, []) if loc["start"] <= bp <= loc["end"]), None)
                    if not hit:
                        continue
                    phenotype = row.get("phenotype_id", "")
                    match = GENE_RE.search(phenotype)
                    gid = (match.group(0) if match else phenotype if item["qtl_type"] == "eQTL" else "").split(".")[0]
                    symbol, biotype = genes.get(gid, (gid, ""))
                    is_candidate = ((hit["locus"], gid, item["qtl_type"]) in candidate_ids or
                                    (hit["locus"], symbol.upper(), item["qtl_type"]) in candidate_symbols)
                    out = {"qtl_type": item["qtl_type"], "tissue": item["tissue"], "locus": hit["locus"],
                           "chr": chrom, "bp": bp, "ref": ref, "alt": alt, "variant_id": row["variant_id"],
                           "phenotype_id": phenotype, "gene_id": gid, "gene_symbol": symbol,
                           "gene_biotype": biotype, "tss_distance": row.get("tss_distance", ""),
                           "af": row.get("af", ""), "ma_samples": row.get("ma_samples", ""),
                           "ma_count": row.get("ma_count", ""), "pval_nominal": row["pval_nominal"],
                           "slope": row["slope"], "slope_se": row["slope_se"],
                           "candidate_class": "PREREGISTERED" if is_candidate else "REGIONAL_DISCOVERY"}
                    if not all(fnum(out[k]) == fnum(out[k]) for k in ("pval_nominal", "slope", "slope_se")):
                        continue
                    writers[item["qtl_type"]].writerow(out); retained += 1
            qc.append({"qtl_type": item["qtl_type"], "tissue": item["tissue"], "input": str(path),
                       "rows_scanned": scanned, "rows_retained": retained, "status": "PASS"})
            print(f'MOLQTL_EXTRACTION type={item["qtl_type"]} tissue={item["tissue"]} retained={retained}')
    finally:
        for handle in handles.values():
            handle.close()

    qc_path = args.out_dir / "ST_V23_02_extraction_qc.tsv"
    with qc_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["qtl_type", "tissue", "input", "rows_scanned", "rows_retained", "status"], delimiter="\t")
        writer.writeheader(); writer.writerows(qc)
    if not any(r["qtl_type"] == "eQTL" and r["status"] == "PASS" and r["rows_retained"] > 0 for r in qc):
        raise RuntimeError("No full eQTL rows were extracted")
    print(f"V23_EXTRACTION_COMPLETE={args.out_dir}")


if __name__ == "__main__":
    main()

