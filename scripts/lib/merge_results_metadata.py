#!/usr/bin/env python3
"""Merge sequencing detection results (compiled_detections.confident.tsv) with
per-sample clinical metadata (AFI/ARI Stata .dta exports), writing Bracken and
Kaiju results to SEPARATE output files (per the biostatistician's request -
each tool's results are their own file, not combined into one).

Samples are linked to metadata records via id_linkage.build_matcher() (see
that module for the ID-format quirks it normalizes for). A metadata record
can match more than one sequencing sample (e.g. two specimens from the same
patient) - that record's data is attached to each matched sample. A sample
can also match records from more than one panel (a patient tested under both
AFI and ARI) - in that case both panels' columns are attached to that sample,
prefixed `afi_`/`ari_` to keep them distinct. Shared demographic columns
(sex, agegroup, location, hf_name, recruitment_month, seasonal) are not
prefixed; `type_ofsample` IS prefixed per panel because it can legitimately
differ between an AFI and ARI specimen from the same patient (e.g. blood vs.
nasal swab).

Usage:
  python3 scripts/lib/merge_results_metadata.py \\
    --metadata "AFI=metadata/Meta data for AFI_submit.dta" "ARI=metadata/Meta data for ARI_submit.dta" \\
    --confident server_run2_VSP/compiled_detections.confident.tsv \\
    --annotated server_run2_VSP/compiled_detections.annotated.tsv \\
    --out-bracken server_run2_VSP/bracken_with_metadata.tsv \\
    --out-kaiju server_run2_VSP/kaiju_with_metadata.tsv
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd

from id_linkage import build_matcher

SHARED_DEMOGRAPHIC_COLUMNS = ["sex", "agegroup", "location", "hf_name", "recruitment_month", "seasonal"]
# Columns that exist per-panel and are kept prefixed rather than shared, even
# though the name is generic - type_ofsample can differ between an AFI and
# ARI specimen from the same patient (e.g. blood vs. nasal swab).
PER_PANEL_ONLY_COLUMNS = ["type_ofsample", "screening_id", "enrolment_id"]


def build_sample_metadata_table(panel_paths: dict[str, str], seq_samples: set[str]) -> pd.DataFrame:
    matcher = build_matcher(seq_samples)
    records: dict[str, dict] = {}

    for panel, path in panel_paths.items():
        prefix = panel.lower() + "_"
        df = pd.read_stata(path, convert_categoricals=True)
        other_cols = [c for c in df.columns
                      if c not in SHARED_DEMOGRAPHIC_COLUMNS and c not in PER_PANEL_ONLY_COLUMNS]

        for _, row in df.iterrows():
            matched = matcher(row["enrolment_id"])
            for sample in matched:
                rec = records.setdefault(sample, {"sample": sample})
                for c in SHARED_DEMOGRAPHIC_COLUMNS:
                    rec.setdefault(c, row[c])
                for c in PER_PANEL_ONLY_COLUMNS:
                    rec[prefix + c] = row[c]
                for c in other_cols:
                    rec[prefix + c] = row[c]

    return pd.DataFrame(records.values())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", nargs="+", required=True,
                     help='One or more "PANELNAME=path.dta" pairs, e.g. AFI=metadata/AFI.dta')
    ap.add_argument("--confident", required=True, help="compiled_detections.confident.tsv")
    ap.add_argument("--annotated", required=True,
                     help="compiled_detections.annotated.tsv (used for the full sample universe)")
    ap.add_argument("--out-bracken", required=True, help="Output TSV: Bracken results + metadata")
    ap.add_argument("--out-kaiju", required=True, help="Output TSV: Kaiju results + metadata")
    args = ap.parse_args()

    panel_paths = {}
    for item in args.metadata:
        name, _, path = item.partition("=")
        if not path:
            raise SystemExit(f"ERROR: --metadata entry must be PANELNAME=path.dta, got: {item!r}")
        panel_paths[name] = path

    with open(args.annotated) as f:
        all_samples = {r["sample"] for r in csv.DictReader(f, delimiter="\t")}

    meta_df = build_sample_metadata_table(panel_paths, all_samples)
    n_with_meta = meta_df["sample"].nunique() if not meta_df.empty else 0
    print(f"Linked clinical metadata to {n_with_meta}/{len(all_samples)} sequencing samples.")

    results_df = pd.read_csv(args.confident, sep="\t")

    for tool, out_path in [("bracken", args.out_bracken), ("kaiju", args.out_kaiju)]:
        tool_df = results_df[results_df["tool"] == tool]
        merged = tool_df.merge(meta_df, on="sample", how="left")
        out = Path(out_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        merged.to_csv(out, sep="\t", index=False, lineterminator="\n")
        n_matched_rows = merged["sample"].isin(meta_df["sample"]).sum() if not meta_df.empty else 0
        print(f"{tool}: {len(merged)} result row(s) ({n_matched_rows} with metadata attached) -> {out}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
