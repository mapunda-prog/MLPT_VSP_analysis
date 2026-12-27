#!/usr/bin/env python3
"""Compile per-sample Bracken and Kaiju results under a taxprofiler results dir
into one long-format detections table: sample, tool, organism, taxon_id, reads,
abundance_pct.

Bracken per-sample files: <sample>_<sample>_<db>.bracken.tsv, columns
    name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads,
    new_est_reads, fraction_total_reads
-> reads = new_est_reads, abundance_pct = fraction_total_reads * 100

Kaiju per-sample files: <sample>_<sample>_<db>.kaijutable.txt, columns
    file, percent, reads, taxon_id, taxon_name
-> reads = reads, abundance_pct = percent
   Rows with taxon_id "NA" (the "unclassified" / "cannot be assigned to a
   (non-viral) species" placeholder rows) are not organism detections and
   are skipped.

Sample name is recovered from the repeated "<sample>_<sample>_" filename
prefix that nf-core/taxprofiler produces (run_accession == sample in this
project's samplesheet).
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

SAMPLE_PREFIX_RE = re.compile(r"^(.+?)_\1_")


def sample_name_from_path(p: Path) -> str:
    m = SAMPLE_PREFIX_RE.match(p.name)
    if m:
        return m.group(1)
    return p.stem


def load_run_manifest(path: Path) -> dict[str, str]:
    """sample -> run, from the staging manifest written by link_run_fastqs.py."""
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not {"sample", "run"}.issubset(reader.fieldnames or []):
            raise SystemExit(f"ERROR: {path} has no 'sample'/'run' columns - "
                             f"is it the manifest from link_run_fastqs.py?")
        return {row["sample"]: row["run"] for row in reader}


def read_bracken(path: Path, rows: list) -> None:
    sample = sample_name_from_path(path)
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        needed = {"name", "taxonomy_id", "new_est_reads", "fraction_total_reads"}
        if not needed.issubset(reader.fieldnames or []):
            print(f"WARNING: unexpected columns in {path}, skipping", file=sys.stderr)
            return
        for row in reader:
            rows.append({
                "sample": sample,
                "tool": "bracken",
                "organism": row["name"],
                "taxon_id": row["taxonomy_id"],
                "reads": row["new_est_reads"],
                "abundance_pct": f"{float(row['fraction_total_reads']) * 100:.6f}",
            })


def read_kaiju(path: Path, rows: list) -> None:
    sample = sample_name_from_path(path)
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        needed = {"percent", "reads", "taxon_id", "taxon_name"}
        if not needed.issubset(reader.fieldnames or []):
            print(f"WARNING: unexpected columns in {path}, skipping", file=sys.stderr)
            return
        for row in reader:
            if row["taxon_id"] == "NA":
                continue  # "unclassified" / "cannot be assigned" placeholder rows
            rows.append({
                "sample": sample,
                "tool": "kaiju",
                "organism": row["taxon_name"],
                "taxon_id": row["taxon_id"],
                "reads": row["reads"],
                "abundance_pct": f"{float(row['percent']):.6f}",
            })


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", required=True, help="taxprofiler --outdir to search recursively")
    ap.add_argument("--out", required=True, help="Output compiled TSV path")
    ap.add_argument("--tools", default="bracken,kaiju",
                     help="Comma-separated subset to compile: bracken, kaiju, or both (default: both)")
    ap.add_argument("--run-manifest", default=None,
                     help="Optional run manifest TSV from scripts/lib/link_run_fastqs.py "
                          "(columns sample, run, ...). When given, a `run` column is added "
                          "to the output so one combined batch still records which "
                          "sequencing run each detection came from.")
    ap.add_argument("--only-manifest-samples", action="store_true",
                     help="Keep only samples listed in --run-manifest. Use this when the "
                          "results directory also holds OTHER batches' output: without it, "
                          "every sample ever processed into that directory lands in the "
                          "table (with an empty run), silently mixing batches.")
    args = ap.parse_args()
    tools = {t.strip() for t in args.tools.split(",") if t.strip()}

    if args.only_manifest_samples and not args.run_manifest:
        ap.error("--only-manifest-samples requires --run-manifest")

    sample_run = load_run_manifest(Path(args.run_manifest)) if args.run_manifest else None

    results_dir = Path(args.results_dir)
    rows: list = []

    bracken_files = sorted(results_dir.rglob("*.bracken.tsv")) if "bracken" in tools else []
    for f in bracken_files:
        read_bracken(f, rows)

    kaiju_files = sorted(results_dir.rglob("*.kaijutable.txt")) if "kaiju" in tools else []
    for f in kaiju_files:
        read_kaiju(f, rows)

    if not rows:
        print(f"WARNING: no bracken/kaiju result files found under {results_dir}", file=sys.stderr)
        return 0

    fieldnames = ["sample", "tool", "organism", "taxon_id", "reads", "abundance_pct"]
    if sample_run is not None:
        missing = sorted({r["sample"] for r in rows} - sample_run.keys())
        if missing and args.only_manifest_samples:
            before = len(rows)
            rows = [r for r in rows if r["sample"] in sample_run]
            print(f"Dropped {before - len(rows)} row(s) from {len(missing)} sample(s) absent "
                  f"from the run manifest (other batches' results under the same directory): "
                  f"{', '.join(missing)}")
            if not rows:
                print(f"ERROR: no rows left - no result file under {results_dir} belongs to "
                      f"any sample in {args.run_manifest}.", file=sys.stderr)
                return 1
        elif missing:
            print(f"WARNING: {len(missing)} sample(s) in the results have no run recorded in "
                  f"the manifest and get an empty `run` value: {', '.join(missing)}. "
                  f"If these belong to another batch, re-run with --only-manifest-samples.",
                  file=sys.stderr)
        for row in rows:
            row["run"] = sample_run.get(row["sample"], "")
        fieldnames.insert(1, "run")

    rows.sort(key=lambda r: (r["sample"], r["tool"], -float(r["abundance_pct"])))

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=fieldnames,
            delimiter="\t", lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Compiled {len(bracken_files)} bracken + {len(kaiju_files)} kaiju file(s) "
          f"-> {len(rows)} detection rows -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
