#!/usr/bin/env python3
"""Resolve each sample's dengue serotype call from a compiled detections table,
reporting secondary serotypes as a proportion of the dominant one.

Why this is needed: a high-titre dengue infection routinely produces reads
assigned to the OTHER serotypes as well. The four serotypes share enough
sequence for a fraction of reads to be misassigned between them, and index
hopping on a patterned flow cell spreads a dominant sample's reads across the
others in the same run. In this project's first batch, one sample carried
DENV-1 at 622,984 reads alongside DENV-3 at 14,740 (2.4% of the dominant),
DENV-2 at 2,124 (0.34%) and DENV-4 at 278 (0.04%) - reported naively, that
reads as a quadruple infection.

So the dominant serotype is the sample's call, and a secondary serotype counts
as co-infection only if it reaches --threshold of the dominant's reads
(default 0.10). Both the ratio and the flag are in the output, so a reader can
apply their own cut-off instead of trusting this one.

Reads at ranks above serotype ("Dengue virus", "Orthoflavivirus") are the SAME
reads rolled up, not additional evidence; they are reported separately as
rollup_reads and never counted toward a serotype.

Input is normally taxonimies/compiled_detections.confident.tsv, i.e. calls that
already passed negative-control and read-floor filtering.

Usage:
  python3 scripts/lib/resolve_dengue_serotypes.py \\
    --in taxonimies/compiled_detections.confident.tsv \\
    --out taxonimies/dengue_serotypes.tsv \\
    --threshold 0.10 --run-manifest data/run_manifest.tsv
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

# Serotype by NCBI taxon id, for databases that use them.
SEROTYPE_BY_TAXON = {
    "11053": "DENV-1",
    "11060": "DENV-2",
    "11069": "DENV-3",
    "11070": "DENV-4",
}
# Fallback by name: databases built against different NCBI releases disagree on
# ids, and Kaiju and Kraken2 name these taxa differently.
SEROTYPE_BY_NAME = re.compile(r"\bdengue\s+virus\s+(?:type\s+)?([1-4])\b|\bDENV[-_ ]?([1-4])\b",
                              re.IGNORECASE)
# Dengue/flavivirus taxa above serotype level: the same reads, rolled up.
ROLLUP_RE = re.compile(r"^(dengue\s+virus|orthoflavivirus|flavivirus|"
                       r"dengue\s+virus\s+group)$", re.IGNORECASE)

SEROTYPES = ["DENV-1", "DENV-2", "DENV-3", "DENV-4"]


def serotype_of(organism: str, taxon_id: str) -> str | None:
    if taxon_id in SEROTYPE_BY_TAXON:
        return SEROTYPE_BY_TAXON[taxon_id]
    m = SEROTYPE_BY_NAME.search(organism)
    if m:
        return f"DENV-{m.group(1) or m.group(2)}"
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="in_path", required=True,
                    help="Compiled detections TSV (normally compiled_detections.confident.tsv)")
    ap.add_argument("--out", required=True, help="Output per-sample serotype TSV")
    ap.add_argument("--tool", default="kaiju",
                    help="Which tool's calls to resolve (default: kaiju, the viral-protein "
                         "classifier; Bracken's nucleotide calls can be summarized the same "
                         "way with --tool bracken for comparison)")
    ap.add_argument("--threshold", type=float, default=0.10,
                    help="A secondary serotype counts as co-infection at or above this "
                         "fraction of the dominant serotype's reads (default 0.10)")
    ap.add_argument("--run-manifest", default=None,
                    help="Optional manifest (scripts/lib/link_run_fastqs.py): lists every "
                         "staged sample, so dengue-negative samples appear as explicit "
                         "negative rows rather than being absent from the table")
    args = ap.parse_args()

    if not 0 < args.threshold <= 1:
        ap.error("--threshold must be a fraction above 0 and at most 1, e.g. 0.10")

    in_path = Path(args.in_path)
    with in_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        needed = {"sample", "tool", "organism", "taxon_id", "reads"}
        if not needed.issubset(reader.fieldnames or []):
            print(f"ERROR: {in_path} is missing expected columns {needed}", file=sys.stderr)
            return 1
        has_run = "run" in (reader.fieldnames or [])
        rows = [r for r in reader if r["tool"] == args.tool]

    if not rows:
        print(f"ERROR: no rows for tool '{args.tool}' in {in_path}. Tools present: "
              f"check the table's `tool` column.", file=sys.stderr)
        return 1

    # sample -> {serotype: reads}, sample -> rollup reads, sample -> run
    per_sample: dict[str, dict[str, int]] = {}
    rollup: dict[str, int] = {}
    runs: dict[str, str] = {}

    for row in rows:
        sample = row["sample"]
        if has_run and row.get("run"):
            runs.setdefault(sample, row["run"])
        reads = int(row["reads"])
        serotype = serotype_of(row["organism"], row["taxon_id"])
        if serotype:
            counts = per_sample.setdefault(sample, {})
            counts[serotype] = counts.get(serotype, 0) + reads
        elif ROLLUP_RE.match(row["organism"].strip()):
            rollup[sample] = rollup.get(sample, 0) + reads

    all_samples = set(per_sample) | set(rollup)
    if args.run_manifest:
        with open(args.run_manifest) as fh:
            man = csv.DictReader(fh, delimiter="\t")
            for row in man:
                all_samples.add(row["sample"])
                runs.setdefault(row["sample"], row.get("run", ""))

    fieldnames = (["sample", "run", "tool", "dengue_status", "dominant_serotype",
                   "dominant_reads", "serotypes_detected", "serotypes_above_threshold",
                   "co_infection"]
                  + [f"{s}_reads" for s in SEROTYPES]
                  + [f"{s}_pct_of_dominant" for s in SEROTYPES]
                  + ["rollup_reads", "interpretation"])

    out_rows = []
    for sample in sorted(all_samples):
        counts = per_sample.get(sample, {})
        present = {s: n for s, n in counts.items() if n > 0}
        row = {
            "sample": sample,
            "run": runs.get(sample, ""),
            "tool": args.tool,
            "rollup_reads": rollup.get(sample, 0),
        }
        for s in SEROTYPES:
            row[f"{s}_reads"] = counts.get(s, 0)

        if not present:
            row.update({
                "dengue_status": "negative",
                "dominant_serotype": "", "dominant_reads": 0,
                "serotypes_detected": 0, "serotypes_above_threshold": 0,
                "co_infection": "false",
                "interpretation": "no dengue reads passing filters",
            })
            for s in SEROTYPES:
                row[f"{s}_pct_of_dominant"] = ""
            out_rows.append(row)
            continue

        dominant = max(present, key=lambda s: (present[s], s))
        dominant_reads = present[dominant]
        above = [s for s, n in present.items()
                 if s != dominant and n / dominant_reads >= args.threshold]
        for s in SEROTYPES:
            n = counts.get(s, 0)
            row[f"{s}_pct_of_dominant"] = f"{100.0 * n / dominant_reads:.3f}" if n else ""

        secondary_desc = ", ".join(
            f"{s} {present[s]} reads ({100.0 * present[s] / dominant_reads:.2f}% of dominant)"
            for s in sorted(present, key=lambda s: -present[s]) if s != dominant
        )
        if above:
            interpretation = (f"{dominant} dominant; co-infection with "
                              f"{', '.join(sorted(above))} at or above "
                              f"{args.threshold:.0%} of dominant")
        elif secondary_desc:
            interpretation = (f"{dominant}; other serotypes present below "
                              f"{args.threshold:.0%} of dominant and treated as "
                              f"cross-assignment/index hopping - {secondary_desc}")
        else:
            interpretation = f"{dominant}, single serotype"

        row.update({
            "dengue_status": "positive",
            "dominant_serotype": dominant,
            "dominant_reads": dominant_reads,
            "serotypes_detected": len(present),
            "serotypes_above_threshold": 1 + len(above),
            "co_infection": "true" if above else "false",
            "interpretation": interpretation,
        })
        out_rows.append(row)

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    positives = [r for r in out_rows if r["dengue_status"] == "positive"]
    coinf = [r for r in positives if r["co_infection"] == "true"]
    multi = [r for r in positives if r["serotypes_detected"] > 1]
    by_serotype: dict[str, int] = {}
    for r in positives:
        by_serotype[r["dominant_serotype"]] = by_serotype.get(r["dominant_serotype"], 0) + 1

    print(f"{len(out_rows)} sample(s) -> {out_path}")
    print(f"{len(positives)} dengue-positive by {args.tool}; dominant serotype: "
          + ", ".join(f"{s}: {n}" for s, n in sorted(by_serotype.items())))
    print(f"{len(multi)} sample(s) show more than one serotype; of those, {len(coinf)} have a "
          f"secondary at or above {args.threshold:.0%} of the dominant and are flagged as "
          f"co-infection. The rest are reported as single-serotype.")
    if rollup:
        print(f"{len(rollup)} sample(s) also had reads at ranks above serotype "
              f"(e.g. 'Dengue virus'), reported as rollup_reads and not counted as a serotype.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
