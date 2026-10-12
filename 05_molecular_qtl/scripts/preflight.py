#!/usr/bin/env python3
import argparse, csv, gzip, hashlib, importlib.util
from pathlib import Path


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def md5sum(path, chunk=8 * 1024 * 1024):
    h = hashlib.md5()
    with Path(path).open("rb") as handle:
        while True:
            block = handle.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def gzip_header(path):
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            return handle.readline().strip()
    except Exception as exc:
        return f"ERROR:{exc}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--loci", type=Path, required=True)
    ap.add_argument("--gwas-dir", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    audit, failures = [], []
    for row in read_tsv(args.manifest):
        path = args.root / row["relative_path"]
        required = row["required"] == "1"
        observed = path.stat().st_size if path.is_file() else 0
        expected = int(row["expected_size"])
        size_ok = observed == expected
        observed_md5 = md5sum(path) if size_ok else ""
        md5_ok = observed_md5.lower() == row["md5"].lower() if size_ok else False
        header = gzip_header(path) if md5_ok else ""
        schema_ok = all(x in header.split("\t") for x in ("phenotype_id", "variant_id", "pval_nominal", "slope", "slope_se"))
        status = "PASS" if size_ok and md5_ok and schema_ok else ("FAIL_REQUIRED" if required else "WAITING_OPTIONAL")
        if status == "FAIL_REQUIRED":
            failures.append(f'{row["qtl_type"]}_{row["tissue"]}')
        audit.append({"resource": f'{row["qtl_type"]}_{row["tissue"]}', "path": str(path),
                      "required": int(required), "expected_size": expected, "observed_size": observed,
                      "expected_md5": row["md5"], "observed_md5": observed_md5,
                      "schema_ok": int(schema_ok), "status": status, "detail": header[:240]})

    loci = read_tsv(args.loci)
    traits = sorted({r[k] for r in loci for k in ("trait1", "trait2")})
    for trait in traits:
        path = args.gwas_dir / f"{trait}.lava.tsv.gz"
        present = path.is_file() and path.stat().st_size > 0
        status = "PASS" if present else "FAIL_REQUIRED"
        if not present:
            failures.append(f"GWAS_{trait}")
        audit.append({"resource": f"GWAS_{trait}", "path": str(path), "required": 1,
                      "expected_size": ">0", "observed_size": path.stat().st_size if path.is_file() else 0,
                      "expected_md5": "NA", "observed_md5": "NA", "schema_ok": int(present),
                      "status": status, "detail": "part1 harmonized summary"})

    gtf_ok = args.gtf.is_file() and args.gtf.stat().st_size > 0 and not gzip_header(args.gtf).startswith("ERROR:")
    if not gtf_ok:
        failures.append("Sscrofa11.1_GTF")
    audit.append({"resource": "Sscrofa11.1_GTF", "path": str(args.gtf), "required": 1,
                  "expected_size": ">0", "observed_size": args.gtf.stat().st_size if args.gtf.is_file() else 0,
                  "expected_md5": "f541368c13a6b5badc4f1045191124ee", "observed_md5": md5sum(args.gtf) if gtf_ok else "",
                  "schema_ok": int(gtf_ok), "status": "PASS" if gtf_ok else "FAIL_REQUIRED",
                  "detail": "Ensembl release 100 gene annotation"})

    packages = ["numpy", "pandas", "openpyxl"]
    missing = [p for p in packages if importlib.util.find_spec(p) is None]
    if missing:
        failures.append("python_packages:" + ",".join(missing))
    audit.append({"resource": "python_packages", "path": "active environment", "required": 1,
                  "expected_size": "NA", "observed_size": "NA", "expected_md5": "NA", "observed_md5": "NA",
                  "schema_ok": int(not missing), "status": "PASS" if not missing else "FAIL_REQUIRED",
                  "detail": ",".join(packages) if not missing else "missing=" + ",".join(missing)})

    fields = ["resource", "path", "required", "expected_size", "observed_size", "expected_md5",
              "observed_md5", "schema_ok", "status", "detail"]
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader(); writer.writerows(audit)
    if failures:
        raise SystemExit("V23_PREFLIGHT_FAIL=" + ",".join(failures))
    optional_pass = sum(x["status"] == "PASS" and x["resource"].startswith("sQTL_") for x in audit)
    print(f"V23_PREFLIGHT=PASS required_eQTL=3 optional_sQTL_ready={optional_pass}")


if __name__ == "__main__":
    main()

