#!/usr/bin/env python3
"""Merge per-sample Bracken abundance tables under a taxprofiler results dir
into one wide matrix (taxon name x sample, values = fraction_total_reads).

Bracken's native output columns are stable:
name, taxonomy_id, taxonomy_lvl, kraken_assigned_reads, added_reads,
new_est_reads, fraction_total_reads
"""
import argparse
import csv
import re
import sys
from pathlib import Path

# nf-core/taxprofiler names per-sample outputs "<sample>_<run_accession>_<db>.*",
# and this project's samplesheet sets run_accession == sample, so the sample
# name appears twice. Recover it from that repeated prefix (same rule as
# compile_detections.py) rather than leaving "<sample>_<sample>_<db>" as the
# column heading.
SAMPLE_PREFIX_RE = re.compile(r"^(.+?)_\1_")


def sample_name_from_path(p: Path) -> str:
    m = SAMPLE_PREFIX_RE.match(p.name)
    if m:
        return m.group(1)
    # e.g. <sample>.bracken.tsv or <sample>_bracken.tsv
    name = p.name
    for suffix in (".bracken.tsv", "_bracken.tsv", ".bracken", "_bracken"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return p.stem


def load_manifest_samples(path: Path) -> set[str]:
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "sample" not in (reader.fieldnames or []):
            raise SystemExit(f"ERROR: {path} has no 'sample' column - "
                             f"is it the manifest from link_run_fastqs.py?")
        return {row["sample"] for row in reader}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", required=True, help="taxprofiler --outdir to search recursively")
    ap.add_argument("--out", required=True, help="Output merged TSV path")
    ap.add_argument("--run-manifest", default=None,
                    help="Optional run manifest TSV (scripts/lib/link_run_fastqs.py). When "
                         "given, only its samples are included - use this when the results "
                         "directory also holds another batch's output, which would otherwise "
                         "appear as extra columns in the matrix.")
    args = ap.parse_args()

    keep = load_manifest_samples(Path(args.run_manifest)) if args.run_manifest else None

    results_dir = Path(args.results_dir)
    bracken_files = sorted(results_dir.rglob("*bracken*.tsv"))
    if not bracken_files:
        print(f"WARNING: no *bracken*.tsv files found under {results_dir}", file=sys.stderr)
        return 0

    abundance = {}  # taxon_name -> {sample: fraction}
    samples = []
    skipped: set[str] = set()
    for f in bracken_files:
        sample = sample_name_from_path(f)
        if keep is not None and sample not in keep:
            skipped.add(sample)
            continue
        samples.append(sample)
        with f.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            if "name" not in reader.fieldnames or "fraction_total_reads" not in reader.fieldnames:
                print(f"WARNING: unexpected columns in {f}, skipping", file=sys.stderr)
                continue
            for row in reader:
                taxon = row["name"]
                abundance.setdefault(taxon, {})[sample] = row["fraction_total_reads"]

    if not samples:
        # Bail out before truncating a previously good matrix.
        print(f"ERROR: no bracken file under {results_dir} belongs to a sample in "
              f"{args.run_manifest}. Left {args.out} untouched.", file=sys.stderr)
        return 1

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["taxon"] + samples)
        for taxon, sample_vals in sorted(abundance.items()):
            writer.writerow([taxon] + [sample_vals.get(s, "0") for s in samples])

    print(f"Merged {len(samples)} bracken file(s) -> {out_path}")
    if skipped:
        print(f"Skipped {len(skipped)} sample(s) absent from the run manifest "
              f"(other batches' results under the same directory): {', '.join(sorted(skipped))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
