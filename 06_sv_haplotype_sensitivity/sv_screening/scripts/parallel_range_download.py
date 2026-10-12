#!/usr/bin/env python3
"""Resumable HTTP range downloader using only the Python standard library."""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import os
import shutil
import sys
import time
import urllib.request
from pathlib import Path


def fetch(url: str, part: Path, start: int, end: int, retries: int) -> tuple[int, int]:
    expected = end - start + 1
    if part.exists() and part.stat().st_size == expected:
        return start, expected
    tmp = part.with_suffix(part.suffix + ".tmp")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={"Range": f"bytes={start}-{end}", "User-Agent": "Project1-v15/1.0"},
            )
            with urllib.request.urlopen(req, timeout=120) as response, tmp.open("wb") as handle:
                if response.status != 206:
                    raise RuntimeError(f"range {start}-{end}: HTTP {response.status}, expected 206")
                remaining = expected
                while remaining:
                    block = response.read(min(1024 * 1024, remaining))
                    if not block:
                        raise RuntimeError(f"range {start}-{end}: premature EOF with {remaining} bytes missing")
                    handle.write(block)
                    remaining -= len(block)
            observed = tmp.stat().st_size
            if observed != expected:
                raise RuntimeError(f"range {start}-{end}: {observed} bytes, expected {expected}")
            os.replace(tmp, part)
            return start, observed
        except Exception as exc:
            if tmp.exists():
                tmp.unlink()
            if attempt == retries:
                raise RuntimeError(f"range {start}-{end} failed after {retries} attempts: {exc}") from exc
            time.sleep(min(30, 2**attempt))
    raise AssertionError("unreachable")


def md5sum(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--url", required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--size", required=True, type=int)
    parser.add_argument("--md5", default="")
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("--chunk-mib", type=int, default=8)
    parser.add_argument("--retries", type=int, default=8)
    parser.add_argument("--keep-parts", action="store_true")
    args = parser.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    parts = args.out.with_name(args.out.name + ".parts")
    parts.mkdir(parents=True, exist_ok=True)
    chunk = args.chunk_mib * 1024 * 1024
    jobs = []
    for start in range(0, args.size, chunk):
        end = min(args.size - 1, start + chunk - 1)
        jobs.append((start, end, parts / f"{start:012d}-{end:012d}.part"))

    completed = 0
    started = time.time()
    with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(fetch, args.url, path, start, end, args.retries) for start, end, path in jobs]
        for future in cf.as_completed(futures):
            _, nbytes = future.result()
            completed += nbytes
            elapsed = max(time.time() - started, 0.001)
            print(
                f"downloaded={completed}/{args.size} ({100*completed/args.size:.1f}%) "
                f"aggregate_MiB_s={completed/elapsed/1024/1024:.2f}",
                flush=True,
            )

    tmp_out = args.out.with_suffix(args.out.suffix + ".assembling")
    with tmp_out.open("wb") as target:
        for _, _, part in jobs:
            with part.open("rb") as source:
                shutil.copyfileobj(source, target, length=8 * 1024 * 1024)
    if tmp_out.stat().st_size != args.size:
        raise RuntimeError(f"assembled size {tmp_out.stat().st_size}, expected {args.size}")
    observed_md5 = md5sum(tmp_out)
    if args.md5 and observed_md5.lower() != args.md5.lower():
        raise RuntimeError(f"MD5 mismatch: {observed_md5} != {args.md5}")
    os.replace(tmp_out, args.out)
    if not args.keep_parts:
        shutil.rmtree(parts)
    print(f"DOWNLOAD_COMPLETE={args.out}")
    print(f"SIZE={args.out.stat().st_size}")
    print(f"MD5={observed_md5}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
