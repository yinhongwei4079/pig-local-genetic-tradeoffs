#!/usr/bin/env python3
"""Read-only inventory and integrity gates for the uploaded project data."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import os
import sys
import zipfile
from pathlib import Path


REQUIRED = {
    "01_PigBiobank_GWAS/M_ADG.txt.gz": 193_877_977,
    "01_PigBiobank_GWAS/S_IMF.txt.gz": 97_116_327,
    "02_AlphaDB_FeedEfficiency/GWASsummary.tar.gz": 26_928_308_549,
    "02_AlphaDB_FeedEfficiency/SupplementaryTables.xlsx": 1_710_653,
    "03_PigGTEx_core/PigGTEx_v0.ALL_Tissues_Genotype.tar.xz": 868_890_500,
    "03_PigGTEx_core/PigGTEx_v0.finemapped_eQTL.tar": 5_067_548_160,
    "03_PigGTEx_core/PigGTEx_v0.finemapped_sQTL.tar": 4_241_169_408,
    "03_PigGTEx_core/PigGTEx_v0.significant_eQTL.tar": 945_848_320,
    "03_PigGTEx_core/PigGTEx_v0.significant_sQTL.tar": 698_019_840,
    "04_PigGTEx_fullQTL/eQTL__Muscle.cis_qtl_pairs.1_18.txt.gz": 2_152_106_578,
    "04_PigGTEx_fullQTL/sQTL__Muscle.cis_qtl_pairs.1_18.txt.gz": 6_264_771_469,
    "05_reference/Sus_scrofa.Sscrofa11.1.100.gtf.gz": 17_610_466,
    "07_F2_muscle_molQTL/F2.582id.cis-eqtl.fdr0.05.txt": 3_142_296,
    "07_F2_muscle_molQTL/F2.582id.cis-sqtl.fdr0.05.txt": 2_951_381,
    "10_DeepAnnotation_Duroc/whole_genome_genotype.h5": 3_656_050_344,
    "10_DeepAnnotation_Duroc/whole_genome_genotype.bim": 227_732_050,
    "12_GWASAtlas_IMF/pig_IMF_summary_imputation.txt": 1_066_762_545,
    "12_GWASAtlas_IMF/pig_IMF_summary_array.txt": 4_062_726,
}

DEEP_MD5 = {
    "DeepAnnotation-main.zip": "5b9e8ed21fe86b6971b867e6d76d7025",
    "Duroc_pork_production_traits.pheno": "b0edcdd03196563b805b95caffa23363",
    "Duroc_pork_production_traits.sample": "466e6b06a1ca6e657f34e664899c7645",
    "readme.txt": "360fb0112e4184c66402eaf1606f3565",
    "whole_genome_genotype.bim": "e333c61d16af9cfbceb77dbc915a24ce",
    "whole_genome_genotype.h5": "0b9693f8f710e57fb7b43fce39e443c1",
    "whole_genome_genotype.sample": "466e6b06a1ca6e657f34e664899c7645",
}

CATEGORY_DIR = {
    "reference": "05_reference", "gwas": "01_PigBiobank_GWAS",
    "alpha": "02_AlphaDB_FeedEfficiency", "core": "03_PigGTEx_core",
    "qtl": "04_PigGTEx_fullQTL", "sv": "06_TPGP2_SV", "svsupp": "06_TPGP2_SV/supplementary",
    "f2qtl": "07_F2_muscle_molQTL", "singlecell": "08_PigGTEx_single_cell",
    "fcr": "09_FCR_ATAC_RNA", "deep": "10_DeepAnnotation_Duroc",
    "imfgwas": "12_GWASAtlas_IMF",
}


def md5(path: Path, block: int = 8 * 1024 * 1024) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        while chunk := handle.read(block):
            h.update(chunk)
    return h.hexdigest()


def find_one(root: Path, patterns: tuple[str, ...]) -> Path | None:
    for pattern in patterns:
        matches = sorted(root.glob(pattern))
        if matches:
            return matches[0]
    return None


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--skip-large-md5", action="store_true")
    args = parser.parse_args()

    root = args.data_root.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    failed = False

    if not root.is_dir():
        print(f"ERROR data root does not exist: {root}", file=sys.stderr)
        return 2

    for rel, expected in REQUIRED.items():
        path = root / rel
        observed = path.stat().st_size if path.is_file() else 0
        status = "PASS" if observed == expected else "FAIL"
        failed |= status == "FAIL"
        rows.append({"check": "required_size", "path": rel, "expected": expected,
                     "observed": observed, "status": status, "detail": ""})

    # The two download manifests are themselves uploaded with the project and
    # provide exact expected byte counts for every regular phase-1/phase-2 file.
    # The two manually renamed meat-quality archives are checked separately below.
    for manifest_name in ("project1_download_manifest.tsv", "project1_phase2_manifest.tsv"):
        manifest = root / "00_manifest" / manifest_name
        if not manifest.is_file():
            failed = True
            rows.append({"check": "manifest", "path": str(manifest.relative_to(root)),
                         "expected": "present", "observed": "missing", "status": "FAIL", "detail": ""})
            continue
        with manifest.open(encoding="utf-8-sig", newline="") as handle:
            for item in csv.DictReader(handle, delimiter="\t"):
                category = item.get("Category", "")
                if category == "meat" or category not in CATEGORY_DIR:
                    continue
                expected = int(item.get("ExpectedBytes") or 0)
                if expected <= 0:
                    continue
                rel = Path(CATEGORY_DIR[category]) / item["FileName"]
                path = root / rel
                observed = path.stat().st_size if path.is_file() else 0
                status = "PASS" if observed == expected else "FAIL"
                failed |= status == "FAIL"
                rows.append({"check": "manifest_size", "path": rel.as_posix(), "expected": expected,
                             "observed": observed, "status": status, "detail": manifest_name})

    public_dir = root / "11_Public_meatquality_individual"
    dryad = find_one(public_dir, ("*dryad*7kn7r*.zip", "*v20130604*.zip"))
    figshare = find_one(public_dir, ("*genotype_and_phenotype*.rar",))
    for label, path, minimum in (
        ("Dryad F2/Sutai", dryad, 47_000_000),
        ("Figshare Duroc IMF", figshare, 18_000_000),
    ):
        observed = path.stat().st_size if path else 0
        status = "PASS" if path and observed >= minimum else "FAIL"
        failed |= status == "FAIL"
        rows.append({"check": "external_archive", "path": str(path.relative_to(root)) if path else label,
                     "expected": f">={minimum}", "observed": observed, "status": status, "detail": ""})

    if dryad:
        try:
            with zipfile.ZipFile(dryad) as archive:
                bad = archive.testzip()
                names = archive.namelist()
                nested_names = []
                if names and names[0].lower().endswith(".zip"):
                    with zipfile.ZipFile(io.BytesIO(archive.read(names[0]))) as nested:
                        nested_bad = nested.testzip()
                        nested_names = nested.namelist()
                else:
                    nested_bad = "missing inner ZIP"
            status = "PASS" if bad is None and nested_bad is None and nested_names else "FAIL"
            detail = (f"outer entries={len(names)}; inner entries={len(nested_names)}; "
                      f"inner first={nested_names[0] if nested_names else 'none'}")
        except Exception as exc:  # noqa: BLE001 - integrity report must retain the exception text
            status, detail = "FAIL", repr(exc)
        failed |= status == "FAIL"
        rows.append({"check": "archive_test", "path": str(dryad.relative_to(root)),
                     "expected": "readable ZIP", "observed": "", "status": status, "detail": detail})

    deep = root / "10_DeepAnnotation_Duroc"
    for name, expected in DEEP_MD5.items():
        path = deep / name
        if not path.is_file():
            actual, status = "MISSING", "FAIL"
        elif args.skip_large_md5 and path.stat().st_size > 1_000_000_000:
            actual, status = "SKIPPED", "PASS"
        else:
            actual = md5(path)
            status = "PASS" if actual == expected else "FAIL"
        failed |= status == "FAIL"
        rows.append({"check": "md5", "path": str(path.relative_to(root)), "expected": expected,
                     "observed": actual, "status": status, "detail": ""})

    all_files = [p for p in root.rglob("*") if p.is_file() and "analysis" not in p.parts]
    total_bytes = sum(p.stat().st_size for p in all_files)
    rows.append({"check": "raw_inventory", "path": ".", "expected": ">=101 files",
                 "observed": f"{len(all_files)} files; {total_bytes} bytes",
                 "status": "PASS" if len(all_files) >= 101 else "FAIL", "detail": ""})
    failed |= len(all_files) < 101

    report = out / "upload_integrity.tsv"
    with report.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    for row in rows:
        print(f"{row['status']}\t{row['check']}\t{row['path']}\t{row['observed']}")
    print(f"REPORT={report}")
    print(f"UPLOAD_CHECK={'FAIL' if failed else 'PASS'}")
    return 2 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
