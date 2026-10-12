#!/usr/bin/env python3
import argparse
import csv
import hashlib
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--root", type=Path, required=True)
a = ap.parse_args()
manifest = a.root / "MANIFEST_SHA256.tsv"
failed = []
with manifest.open(encoding="utf-8-sig", newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        p = a.root / row["path"]
        if not p.is_file() or p.stat().st_size != int(row["bytes"]):
            failed.append(f"missing_or_size:{row['path']}")
            continue
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if h != row["sha256"]:
            failed.append(f"sha256:{row['path']}")
if failed:
    raise SystemExit("MANIFEST_FAIL=" + ",".join(failed))
print("MANIFEST_VERIFY=PASS")
