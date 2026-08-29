#!/usr/bin/env python3
"""Pair up paired-end fastq.gz files in a directory into a simple CSV.

Handles common Illumina naming conventions: *_R1_001.fastq.gz / *_R2_001.fastq.gz,
*_R1.fastq.gz / *_R2.fastq.gz, *_1.fastq.gz / *_2.fastq.gz.

Output columns: sample,fastq_1,fastq_2
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

R1_PATTERNS = [
    re.compile(r"(?P<sample>.+?)_R1(_\d+)?\.(fastq|fq)\.gz$", re.IGNORECASE),
    re.compile(r"(?P<sample>.+?)[._]1\.(fastq|fq)\.gz$", re.IGNORECASE),
]


def find_r2(r1_path: Path, r1_match_text: str) -> Path | None:
    for suffix_from, suffix_to in [("_R1", "_R2"), ("_1.", "_2."), (".1.", ".2.")]:
        candidate_name = r1_path.name.replace(suffix_from, suffix_to)
        if candidate_name != r1_path.name:
            candidate = r1_path.with_name(candidate_name)
            if candidate.exists():
                return candidate
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--indir", required=True, help="Directory containing paired fastq.gz files")
    ap.add_argument("--out", required=True, help="Output CSV path (sample,fastq_1,fastq_2)")
    args = ap.parse_args()

    indir = Path(args.indir)
    if not indir.is_dir():
        print(f"ERROR: not a directory: {indir}", file=sys.stderr)
        return 1

    rows = []
    seen_samples = set()
    for fq in sorted(indir.glob("*.f*q.gz")):
        for pattern in R1_PATTERNS:
            m = pattern.search(fq.name)
            if not m:
                continue
            sample = m.group("sample")
            if sample in seen_samples:
                break
            r2 = find_r2(fq, fq.name)
            if r2 is None:
                print(f"WARNING: no R2 mate found for {fq.name}, skipping", file=sys.stderr)
                break
            rows.append((sample, str(fq.resolve()), str(r2.resolve())))
            seen_samples.add(sample)
            break

    if not rows:
        print(f"ERROR: no paired fastq files found in {indir}", file=sys.stderr)
        return 1

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["sample", "fastq_1", "fastq_2"])
        writer.writerows(rows)

    print(f"Wrote {len(rows)} sample(s) to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
