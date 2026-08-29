#!/usr/bin/env python3
"""Merge per-sample deacon `-s/--summary` JSON files into one TSV.

Schema-agnostic: unions whatever keys deacon's JSON summary happens to expose
(this has changed across deacon versions), rather than assuming fixed field names.
"""
import argparse
import csv
import json
import sys
from pathlib import Path


def flatten(d, prefix=""):
    out = {}
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            out.update(flatten(v, prefix=f"{key}."))
        else:
            out[key] = v
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--indir", required=True, help="Directory containing *.deacon_summary.json files")
    ap.add_argument("--out", required=True, help="Output TSV path")
    args = ap.parse_args()

    indir = Path(args.indir)
    files = sorted(indir.glob("*.deacon_summary.json"))
    if not files:
        print(f"WARNING: no *.deacon_summary.json files found in {indir}", file=sys.stderr)
        return 0

    rows = []
    all_keys = set()
    for f in files:
        sample = f.name.removesuffix(".deacon_summary.json")
        try:
            data = flatten(json.loads(f.read_text()))
        except json.JSONDecodeError as e:
            print(f"WARNING: could not parse {f}: {e}", file=sys.stderr)
            continue
        data["sample"] = sample
        rows.append(data)
        all_keys.update(data.keys())

    fieldnames = ["sample"] + sorted(k for k in all_keys if k != "sample")
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote deacon summary for {len(rows)} sample(s) to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
