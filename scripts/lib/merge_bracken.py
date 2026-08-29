#!/usr/bin/env python3
"""Merge per-sample Bracken abundance tables under a taxprofiler results dir
into one wide matrix (taxon name x sample, values = fraction_total_reads).

Bracken's native output columns are stable:
name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads,
new_est_reads, fraction_total_reads
"""
import argparse
import csv
import sys
from pathlib import Path


def sample_name_from_path(p: Path) -> str:
    # e.g. <sample>.bracken.tsv or <sample>_bracken.tsv
    name = p.name
    for suffix in (".bracken.tsv", "_bracken.tsv", ".bracken", "_bracken"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return p.stem


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", required=True, help="taxprofiler --outdir to search recursively")
    ap.add_argument("--out", required=True, help="Output merged TSV path")
    args = ap.parse_args()

    results_dir = Path(args.results_dir)
    bracken_files = sorted(results_dir.rglob("*bracken*.tsv"))
    if not bracken_files:
        print(f"WARNING: no *bracken*.tsv files found under {results_dir}", file=sys.stderr)
        return 0

    abundance = {}  # taxon_name -> {sample: fraction}
    samples = []
    for f in bracken_files:
        sample = sample_name_from_path(f)
        samples.append(sample)
        with f.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if "name" not in reader.fieldnames or "fraction_total_reads" not in reader.fieldnames:
                print(f"WARNING: unexpected columns in {f}, skipping", file=sys.stderr)
                continue
            for row in reader:
                taxon = row["name"]
                abundance.setdefault(taxon, {})[sample] = row["fraction_total_reads"]

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["taxon"] + samples)
        for taxon, sample_vals in sorted(abundance.items()):
            writer.writerow([taxon] + [sample_vals.get(s, "0") for s in samples])

    print(f"Merged {len(bracken_files)} bracken file(s) -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
