#!/usr/bin/env python3
from __future__ import annotations
import argparse
import csv
import gzip
import io
import zipfile
from pathlib import Path


def head_text(zf: zipfile.ZipFile, info: zipfile.ZipInfo, limit: int = 131072) -> str:
    with zf.open(info) as raw:
        stream = gzip.GzipFile(fileobj=raw) if info.filename.lower().endswith(".gz") else raw
        return stream.read(limit).decode("utf-8", errors="replace")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    rows = []
    with zipfile.ZipFile(a.archive) as zf:
        bad = zf.testzip()
        if bad:
            raise RuntimeError(f"CRC failure in {bad}")
        for info in zf.infolist():
            suffix = Path(info.filename).suffix.lower()
            header = ""
            delimiter = ""
            if not info.is_dir() and (suffix in {".txt", ".tsv", ".csv", ".gz", ".assoc", ".ma"}):
                text = head_text(zf, info)
                first = next((x for x in text.splitlines() if x.strip()), "")
                delimiter = "tab" if "\t" in first else "comma" if "," in first else "whitespace"
                header = first[:4000]
            rows.append([info.filename, info.file_size, info.compress_size, info.CRC, delimiter, header])
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["member", "uncompressed_bytes", "compressed_bytes", "crc32", "delimiter", "header"])
        writer.writerows(rows)
    print(f"YORKSHIRE_ARCHIVE_VALID=PASS members={len(rows)} inventory={a.out}")


if __name__ == "__main__":
    main()
