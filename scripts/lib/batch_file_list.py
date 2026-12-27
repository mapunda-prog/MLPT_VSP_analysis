#!/usr/bin/env python3
"""List the files under a taxprofiler results directory that belong to the
samples in a run manifest, one path per line - a MultiQC `--file-list` input.

taxprofiler publishes every run into the same --outdir, so a directory reused
across batches holds older samples' QC files too, and `multiqc <outdir>` would
report them all as one batch. Restricting MultiQC to this batch's files keeps
the report matched to the detection tables.

Files are matched by the "<sample>_" filename prefix (taxprofiler names
per-sample outputs "<sample>_<run_accession>_<db>.*"). Files that belong to no
sample in particular - MultiQC's own data directories, and any run-level
summary - are left out, which is why this is a restriction and not a complete
mirror of the directory.

Usage:
  python3 scripts/lib/batch_file_list.py \\
    --results-dir data/results --run-manifest data/run_manifest.tsv \\
    --out logs/multiqc_file_list.txt
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--run-manifest", required=True)
    ap.add_argument("--out", required=True, help="Output path for the newline-separated file list")
    args = ap.parse_args()

    with open(args.run_manifest) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "sample" not in (reader.fieldnames or []):
            print(f"ERROR: {args.run_manifest} has no 'sample' column.", file=sys.stderr)
            return 1
        samples = {row["sample"] for row in reader}
    if not samples:
        print(f"ERROR: {args.run_manifest} lists no samples.", file=sys.stderr)
        return 1

    # Longest first, so a sample name that is a prefix of another (e.g. "NTC"
    # and "NTC-02") attributes each file to the most specific match.
    prefixes = sorted((f"{s}_" for s in samples), key=len, reverse=True)

    results_dir = Path(args.results_dir)
    matched = [
        p for p in sorted(results_dir.rglob("*"))
        if p.is_file() and any(p.name.startswith(pref) for pref in prefixes)
    ]
    if not matched:
        print(f"ERROR: no file under {results_dir} matches a sample in {args.run_manifest}.",
              file=sys.stderr)
        return 1

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("".join(f"{p}\n" for p in matched))
    print(f"{len(matched)} file(s) for {len(samples)} sample(s) -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
