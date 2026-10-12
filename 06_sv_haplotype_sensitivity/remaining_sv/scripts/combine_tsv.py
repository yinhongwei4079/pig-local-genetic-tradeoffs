#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", nargs="+", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    frames = []
    for path in a.inputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"Missing or empty input: {path}")
        frames.append(pd.read_csv(path, sep="\t"))
    out = pd.concat(frames, ignore_index=True, sort=False)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    print(f"COMBINED_TSV={a.out} rows={len(out)} files={len(frames)}")


if __name__ == "__main__":
    main()

