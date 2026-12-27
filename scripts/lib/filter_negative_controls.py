#!/usr/bin/env python3
"""Flag/exclude organism calls in a compiled detections table (see
compile_detections.py) that don't clear the read-count baseline set by this
run's negative control samples (e.g. extraction/no-template controls).

For each (tool, organism) pair, the baseline is the max `reads` value seen
for that pair among samples matching --control-pattern. A non-control row
"clears" the baseline if its reads > baseline * --factor (default factor=1,
i.e. it must strictly exceed whatever the dirtiest control showed for that
organism). Organisms never seen in any control get baseline 0, so any read
count clears them.

Writes two outputs:
  --out-annotated: every input row, plus is_control/control_baseline_reads/
                   cleared_control columns (nothing dropped).
  --out-confident: only non-control rows that cleared_control - the working
                   set of detections defensible against background/carryover
                   contamination.
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

REQUIRED_COLS = {"sample", "tool", "organism", "taxon_id", "reads", "abundance_pct"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="in_path", required=True, help="Input compiled detections TSV")
    ap.add_argument("--out-annotated", required=True, help="Output TSV: all rows + control-baseline columns")
    ap.add_argument("--out-confident", required=True,
                     help="Output TSV: non-control rows that cleared the control baseline")
    ap.add_argument("--control-pattern", required=True,
                     help="Regex (re.search, case-insensitive) matched against `sample` to identify "
                          "negative control samples, e.g. '^EXT' or '^(EXT|NTC|BLANK)'")
    ap.add_argument("--factor", type=float, default=1.0,
                     help="A call must have reads > control_baseline_reads * factor to clear (default 1.0)")
    ap.add_argument("--min-reads", type=int, default=0,
                     help="Additional absolute floor: a call must also have at least this many "
                          "reads to be confident (default 0, i.e. no floor). Organisms absent "
                          "from every control have a baseline of 0, so without a floor a "
                          "single stray read counts as a detection.")
    ap.add_argument("--cross-tool-baseline", action="store_true",
                     help="Also hold each call against the baseline its TAXON reached in any "
                          "tool, not just the same tool under the same organism name. Bracken "
                          "and Kaiju name the same taxon differently (e.g. 'Lymphocryptovirus "
                          "humangamma4' vs 'human gammaherpesvirus 4', both taxon 10376), so "
                          "without this a contaminant seen by one tool in a control does not "
                          "constrain the other tool's calls for it.")
    args = ap.parse_args()

    control_re = re.compile(args.control_pattern, re.IGNORECASE)

    in_path = Path(args.in_path)
    with in_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not REQUIRED_COLS.issubset(reader.fieldnames or []):
            print(f"ERROR: {in_path} is missing expected columns {REQUIRED_COLS}", file=sys.stderr)
            return 1
        # Any extra input columns (e.g. `run` from compile_detections.py
        # --run-manifest) are carried through to both outputs unchanged.
        input_fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    for row in rows:
        row["is_control"] = "true" if control_re.search(row["sample"]) else "false"
        row["reads"] = int(row["reads"])

    baseline: dict[tuple[str, str], int] = {}
    taxon_baseline: dict[str, int] = {}
    for row in rows:
        if row["is_control"] == "true":
            key = (row["tool"], row["organism"])
            baseline[key] = max(baseline.get(key, 0), row["reads"])
            taxon = row.get("taxon_id", "")
            if taxon and taxon != "NA":
                taxon_baseline[taxon] = max(taxon_baseline.get(taxon, 0), row["reads"])

    for row in rows:
        key = (row["tool"], row["organism"])
        value = baseline.get(key, 0)
        if args.cross_tool_baseline:
            taxon = row.get("taxon_id", "")
            if taxon and taxon != "NA":
                value = max(value, taxon_baseline.get(taxon, 0))
        row["control_baseline_reads"] = value
        above_control = row["reads"] > row["control_baseline_reads"] * args.factor
        row["meets_min_reads"] = "true" if row["reads"] >= args.min_reads else "false"
        row["cleared_control"] = "true" if above_control and row["meets_min_reads"] == "true" else "false"

    added = ["is_control", "control_baseline_reads", "meets_min_reads", "cleared_control"]
    fieldnames = input_fieldnames + [c for c in added if c not in input_fieldnames]

    annotated_path = Path(args.out_annotated)
    annotated_path.parent.mkdir(parents=True, exist_ok=True)
    with annotated_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    confident_rows = [r for r in rows if r["is_control"] == "false" and r["cleared_control"] == "true"]
    confident_path = Path(args.out_confident)
    confident_path.parent.mkdir(parents=True, exist_ok=True)
    with confident_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(confident_rows)

    n_controls = sum(1 for r in rows if r["is_control"] == "true")
    n_noncontrol = len(rows) - n_controls
    n_excluded = n_noncontrol - len(confident_rows)
    n_below_floor = sum(1 for r in rows
                        if r["is_control"] == "false" and r["meets_min_reads"] == "false")
    print(f"{n_controls} control row(s) across samples matching /{args.control_pattern}/i "
          f"defined baselines for {len(baseline)} (tool, organism) pair(s)"
          + (f" and {len(taxon_baseline)} taxon(s) across tools." if args.cross_tool_baseline
             else "."))
    if args.min_reads:
        print(f"Read floor: {n_below_floor} non-control call(s) have fewer than "
              f"{args.min_reads} reads and are excluded regardless of control baseline.")
    print(f"{n_noncontrol} non-control call(s): {len(confident_rows)} cleared the control baseline, "
          f"{n_excluded} did not (flagged in {annotated_path}, excluded from {confident_path}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
