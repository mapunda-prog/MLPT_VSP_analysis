#!/usr/bin/env python3
"""Stage the fastq files of one or more sequencing runs into a single flat
input directory as symlinks, and record which run each sample came from.

Written for a sequencer drop like:

    /tank/mltp_share/MLTP-2/
        VSP RUN 01/Fastq/MLPT-TBT-015_S3_L001_R1_001.fastq.gz
        VSP RUN 02/Fastq/MLTP-TBT-155_S16_L001_R1_001.fastq.gz
        VSP RUN 03/Fastq/...

which the rest of this pipeline cannot consume directly, because:
  - run directory names contain spaces, and the shell steps read plain CSV;
  - reads live in per-run subdirectories, while 02_make_samplesheet_raw.sh
    only globs the top level of one directory;
  - `Undetermined_S0_*` (reads the demultiplexer could not assign to any
    barcode) would otherwise be classified as if it were a real sample.

Symlinks (not copies) are created, so this costs no extra disk and the
originals in the share are never written to.

Output:
  <outdir>/<sample>_R1.fastq.gz, <sample>_R2.fastq.gz   symlinks
  <manifest>   TSV: sample, run, run_dir, original_sample, fastq_1, fastq_2

The manifest is what later steps join against to attach a `run` column to
per-sample results (see compile_detections.py --run-manifest), so that one
combined batch keeps track of which run each detection came from.

Usage:
  python3 scripts/lib/link_run_fastqs.py \\
    --source-root /tank/mltp_share/MLTP-2 \\
    --run-glob 'VSP*' \\
    --outdir data/raw_fastq \\
    --manifest data/run_manifest.tsv
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

# Illumina bcl-convert/bcl2fastq per-sample read 1 filename:
#   <SampleName>_S<n>[_L00<n>]_R1[_001].fastq.gz
R1_RE = re.compile(
    r"^(?P<sample>.+?)_S\d+(?:_L\d+)?_R1(?:_\d+)?\.(?:fastq|fq)\.gz$",
    re.IGNORECASE,
)


def run_label(run_dir: Path) -> str:
    """'VSP RUN 01' -> 'run01'; falls back to a slug of the directory name."""
    m = re.search(r"(\d+)\s*$", run_dir.name)
    if m:
        return f"run{int(m.group(1)):02d}"
    slug = re.sub(r"[^A-Za-z0-9]+", "_", run_dir.name).strip("_").lower()
    return slug or "run"


def apply_prefix_renames(sample: str, renames: list[tuple[str, str]]) -> str:
    for old, new in renames:
        if sample.startswith(old):
            return new + sample[len(old):]
    return sample


def parse_renames(values: list[str]) -> list[tuple[str, str]]:
    renames = []
    for v in values:
        if "=" not in v:
            raise SystemExit(f"ERROR: --rename-prefix expects OLD=NEW, got {v!r}")
        old, new = v.split("=", 1)
        if not old:
            raise SystemExit(f"ERROR: --rename-prefix needs a non-empty OLD part, got {v!r}")
        renames.append((old, new))
    return renames


def mate_of(r1: Path) -> Path | None:
    """R1 path -> its R2 mate, or None if that file does not exist."""
    for old, new in (("_R1_", "_R2_"), ("_R1.", "_R2.")):
        if old in r1.name:
            candidate = r1.with_name(r1.name.replace(old, new))
            return candidate if candidate.exists() else None
    return None


def relink(link: Path, target: Path) -> None:
    """Point `link` at `target`, replacing an existing symlink if needed.

    Refuses to replace a real file: a regular fastq sitting in the staging
    directory was put there by someone else and may be the only copy.
    """
    if link.is_symlink():
        if link.resolve() == target.resolve():
            return
        link.unlink()
    elif link.exists():
        raise SystemExit(
            f"ERROR: {link} exists and is a real file, not a symlink. "
            f"Move it out of the way (or use a different --outdir) and re-run."
        )
    link.symlink_to(target)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--source-root", required=True,
                    help="Directory holding the per-run directories, e.g. /tank/mltp_share/MLTP-2")
    ap.add_argument("--run-glob", default="VSP*",
                    help="Glob matching the run directories under --source-root (default: 'VSP*')")
    ap.add_argument("--outdir", required=True,
                    help="Flat staging directory for symlinks, e.g. data/raw_fastq")
    ap.add_argument("--manifest", required=True,
                    help="Output TSV recording sample -> run and source paths")
    ap.add_argument("--exclude", default=r"^Undetermined",
                    help="Regex (case-insensitive) of sample names to skip "
                         r"(default: '^Undetermined' - unassigned demultiplexer reads)")
    ap.add_argument("--rename-prefix", action="append", default=[], metavar="OLD=NEW",
                    help="Rewrite sample names starting with OLD to start with NEW, e.g. "
                         "'MLPT-=MLTP-' to reconcile a study-ID prefix that is spelled "
                         "differently between runs. Repeatable. The pre-rename name is "
                         "kept in the manifest's original_sample column.")
    ap.add_argument("--control-pattern", default="",
                    help="Optional regex for negative-control sample names; only used to "
                         "report how many controls were staged, so a naming mismatch is "
                         "noticed here rather than silently disabling control filtering.")
    ap.add_argument("--dry-run", action="store_true",
                    help="Report what would be staged without creating symlinks or the manifest")
    args = ap.parse_args()

    source_root = Path(args.source_root)
    if not source_root.is_dir():
        print(f"ERROR: --source-root is not a directory: {source_root}", file=sys.stderr)
        return 1

    renames = parse_renames(args.rename_prefix)
    exclude_re = re.compile(args.exclude, re.IGNORECASE) if args.exclude else None

    run_dirs = sorted(p for p in source_root.glob(args.run_glob) if p.is_dir())
    if not run_dirs:
        print(f"ERROR: no directories matching {args.run_glob!r} under {source_root}", file=sys.stderr)
        return 1

    # sample -> list of candidate records, so cross-run name collisions can be
    # detected before anything is written.
    candidates: dict[str, list[dict]] = {}
    n_excluded = 0
    n_unpaired = 0

    for run_dir in run_dirs:
        label = run_label(run_dir)
        r1_files = sorted(
            f for f in run_dir.rglob("*.gz") if R1_RE.match(f.name)
        )
        if not r1_files:
            print(f"WARNING: no read-1 fastq files found under {run_dir}", file=sys.stderr)
            continue

        for r1 in r1_files:
            original = R1_RE.match(r1.name).group("sample")
            if exclude_re and exclude_re.search(original):
                n_excluded += 1
                continue
            r2 = mate_of(r1)
            if r2 is None:
                print(f"WARNING: no read-2 mate for {r1}, skipping this sample", file=sys.stderr)
                n_unpaired += 1
                continue
            sample = apply_prefix_renames(original, renames)
            candidates.setdefault(sample, []).append({
                "sample": sample,
                "run": label,
                "run_dir": str(run_dir),
                "original_sample": original,
                "fastq_1": str(r1.resolve()),
                "fastq_2": str(r2.resolve()),
            })

    if not candidates:
        print(f"ERROR: no paired fastq files staged from {source_root}", file=sys.stderr)
        return 1

    # One sample name in more than one run cannot share a staging filename.
    # Disambiguate by prefixing the run label rather than letting one run's
    # reads silently overwrite (or be skipped in favour of) another's.
    records: list[dict] = []
    collisions: list[str] = []
    for sample, recs in sorted(candidates.items()):
        if len(recs) == 1:
            records.append(recs[0])
            continue
        collisions.append(sample)
        for rec in recs:
            rec["sample"] = f"{rec['run']}_{sample}"
            records.append(rec)
    records.sort(key=lambda r: (r["run"], r["sample"]))

    if collisions:
        print(
            f"WARNING: {len(collisions)} sample name(s) appear in more than one run and were "
            f"renamed to <run>_<sample> to keep them separate: {', '.join(collisions)}",
            file=sys.stderr,
        )

    outdir = Path(args.outdir)
    if not args.dry_run:
        outdir.mkdir(parents=True, exist_ok=True)
        for rec in records:
            relink(outdir / f"{rec['sample']}_R1.fastq.gz", Path(rec["fastq_1"]))
            relink(outdir / f"{rec['sample']}_R2.fastq.gz", Path(rec["fastq_2"]))

        manifest_path = Path(args.manifest)
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        with manifest_path.open("w", newline="") as fh:
            writer = csv.DictWriter(
                fh,
                fieldnames=["sample", "run", "run_dir", "original_sample", "fastq_1", "fastq_2"],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(records)

    per_run: dict[str, int] = {}
    for rec in records:
        per_run[rec["run"]] = per_run.get(rec["run"], 0) + 1
    summary = ", ".join(f"{run}: {n}" for run, n in sorted(per_run.items()))
    prefix = "[dry run] would stage" if args.dry_run else "Staged"
    print(f"{prefix} {len(records)} paired sample(s) from {len(per_run)} run(s) ({summary}) "
          f"into {outdir}")
    if n_excluded:
        print(f"Excluded {n_excluded} file(s) matching /{args.exclude}/i (e.g. Undetermined).")
    if n_unpaired:
        print(f"Skipped {n_unpaired} unpaired read-1 file(s) - see warnings above.", file=sys.stderr)
    if not args.dry_run:
        print(f"Run manifest: {args.manifest}")

    if args.control_pattern:
        control_re = re.compile(args.control_pattern, re.IGNORECASE)
        controls = [r["sample"] for r in records if control_re.search(r["sample"])]
        if controls:
            print(f"Negative controls matched by /{args.control_pattern}/i ({len(controls)}): "
                  f"{', '.join(controls)}")
        else:
            print(
                f"WARNING: no staged sample matches the negative-control pattern "
                f"/{args.control_pattern}/i. Control-based background filtering in "
                f"07_summarize_results.sh will then exclude nothing, because every organism "
                f"gets a baseline of 0 reads. Set NEGATIVE_CONTROL_PATTERN in "
                f"config/project.env to this batch's actual control names, or accept that "
                f"the 'confident' table is unfiltered.",
                file=sys.stderr,
            )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
