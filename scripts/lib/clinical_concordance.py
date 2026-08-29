#!/usr/bin/env python3
"""Cross-validate sequencing-based (Bracken/Kaiju) organism detections against
independent clinical PCR panel results (AFI/ARI Stata .dta metadata exports).

Links samples via enrolment_id (metadata) <-> sample (sequencing), which
differ in two known ways this script normalizes for:
  1. Formatting: hyphens/case differ (e.g. "TBT-039" vs "TBT039").
  2. A doubled-letter site code in sequencing IDs not present in metadata
     (e.g. metadata "AIC" == sequencing "AICC").
Matches are made on the trailing "<3 letters>-<digits>" site/number fragment
of enrolment_id (e.g. "TBT-039" from "MLTP-DSM-TBT-039"), which is expected
to appear (in one of the two normalized forms above) somewhere in exactly one
sequencing sample name.

PATHOGEN_MAP below is a curated, hand-maintained mapping from each clinical
result column to the organism-name substring(s) to look for in the
sequencing `organism` column (case-insensitive). Some abbreviations (bpp, bp,
cp, hi, lp, mp, sp - standard respiratory panel bacterial targets) are best-
effort based on common syndromic panel codebooks (BioFire/Seegene-style) and
should be verified against this study's actual case report form/codebook
before treating results as final. Update PATHOGEN_MAP (and drop/add rows) to
correct or extend.

Usage:
  python3 scripts/lib/clinical_concordance.py \\
    --metadata "metadata/Meta data for AFI_submit.dta" "metadata/Meta data for ARI_submit.dta" \\
    --confident server_run2_VSP/compiled_detections.confident.tsv \\
    --annotated server_run2_VSP/compiled_detections.annotated.tsv \\
    --out taxonimies/clinical_concordance.tsv
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import pandas as pd

# Aggregate/summary columns (whole-panel result, not a single organism) - never
# compared 1:1 against a sequencing organism call.
AGGREGATE_COLUMNS = {
    "rv_general_result", "seegene_general_result", "pathogen", "virus", "bacteria", "type_patho",
}

# Supplementary/confirmatory assay, mostly missing, ambiguous relationship to
# the primary brucella_pathogen result - excluded from the primary analysis.
EXCLUDED_COLUMNS = {"uniplex_pcr_brucella"}

# clinical column -> organism-name substring(s) to search for (case-insensitive,
# ANY match counts as a hit) in the sequencing `organism` column.
PATHOGEN_MAP = {
    "brucella_pathogen": ["brucella"],
    "coxiella_pathogen": ["coxiella"],
    "denv_pathogen": ["dengue"],
    "chikv_pathogen": ["chikungunya"],
    "zikv_pathogen": ["zika"],
    "wnv_pathogen": ["west nile"],
    "rsv_pathogen": ["respiratory syncytial", "orthopneumovirus"],
    "sars_cov_2_pathogen": ["severe acute respiratory syndrome coronavirus 2", "sars-cov-2", "sars cov 2"],
    "flu_a_pathogen": ["influenza a"],
    "flu_b_pathogen": ["influenza b"],
    "mpv_pathogen": ["metapneumovirus"],
    "adv_pathogen": ["adenovirus", "mastadenovirus"],
    "hrv_pathogen": ["rhinovirus"],
    "panels3_hrv_pathogen": ["rhinovirus"],  # duplicate/alternate rhinovirus assay
    "piv_pathogen": ["parainfluenza"],
    "hbov_pathogen": ["bocavirus"],
    "coronavirus_229e_pathogen": ["229e"],
    "coronavirus_nl63_pathogen": ["nl63"],
    "coronavirus_oc43_pathogen": ["oc43"],
    # Best-effort standard respiratory-panel bacterial abbreviations - verify
    # against this study's codebook.
    "bp_pathogen": ["bordetella pertussis"],
    "bpp_pathogen": ["bordetella parapertussis"],
    "cp_pathogen": ["chlamydophila pneumoniae", "chlamydia pneumoniae"],
    "hi_pathogen": ["haemophilus influenzae"],
    "lp_pathogen": ["legionella"],
    "mp_pathogen": ["mycoplasma pneumoniae"],
    "sp_pathogen": ["streptococcus pneumoniae"],
}

POSITIVE_LABELS = {"pathogen detected", "positive", "detected"}
NEGATIVE_LABELS = {"no pathogen detected", "negative", "not detected"}


def to_bool(label) -> bool | None:
    if label is None or (isinstance(label, float) and pd.isna(label)):
        return None
    s = str(label).strip().lower()
    if s in POSITIVE_LABELS:
        return True
    if s in NEGATIVE_LABELS:
        return False
    return None  # unrecognized label - treated as missing rather than guessed


def norm(s: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", s.upper())


def site_num(enrolment_id: str) -> str | None:
    m = re.search(r"([A-Za-z]{3}-\d+)$", str(enrolment_id))
    return m.group(1) if m else None


def build_matcher(seq_samples: set[str]):
    seq_norm = {norm(s): s for s in seq_samples}

    def match(enrolment_id: str) -> str | None:
        key = site_num(enrolment_id)
        if not key:
            return None
        kn = norm(key)
        hit = [orig for n, orig in seq_norm.items() if kn in n]
        if hit:
            return hit[0]
        kn2 = re.sub(r"([A-Z])(\d)", r"\1\1\2", kn)  # metadata "AIC1" -> try "AICC1"
        hit2 = [orig for n, orig in seq_norm.items() if kn2 in n]
        return hit2[0] if hit2 else None

    return match


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", nargs="+", required=True, help="One or more .dta metadata files (AFI/ARI)")
    ap.add_argument("--confident", required=True, help="compiled_detections.confident.tsv")
    ap.add_argument("--annotated", required=True,
                     help="compiled_detections.annotated.tsv (used for the full sample universe)")
    ap.add_argument("--out", required=True, help="Output concordance TSV path")
    args = ap.parse_args()

    with open(args.annotated) as f:
        all_samples = {r["sample"] for r in csv.DictReader(f, delimiter="\t")}
    matcher = build_matcher(all_samples)

    with open(args.confident) as f:
        confident_rows = list(csv.DictReader(f, delimiter="\t"))

    def seq_positive(sample: str, terms: list[str]) -> bool:
        terms_lower = [t.lower() for t in terms]
        return any(
            r["sample"] == sample and any(t in r["organism"].lower() for t in terms_lower)
            for r in confident_rows
        )

    results = []
    unmapped_seen = set()
    for meta_path in args.metadata:
        df = pd.read_stata(meta_path, convert_categoricals=True)
        df["_seq_sample"] = df["enrolment_id"].map(matcher)
        n_unmatched = df["_seq_sample"].isna().sum()
        if n_unmatched:
            print(f"WARNING: {n_unmatched}/{len(df)} enrolment_id(s) in {Path(meta_path).name} "
                  f"did not match any sequencing sample")

        pathogen_cols = [c for c in df.columns
                          if c not in AGGREGATE_COLUMNS and c not in EXCLUDED_COLUMNS
                          and c.endswith("_pathogen")]
        for col in pathogen_cols:
            terms = PATHOGEN_MAP.get(col)
            if terms is None:
                unmapped_seen.add(col)
                continue
            tp = fn = fp = tn = 0
            for _, row in df.iterrows():
                seqid = row["_seq_sample"]
                clinical = to_bool(row[col])
                if seqid is None or clinical is None:
                    continue
                seqpos = seq_positive(seqid, terms)
                if clinical and seqpos:
                    tp += 1
                elif clinical and not seqpos:
                    fn += 1
                elif not clinical and seqpos:
                    fp += 1
                else:
                    tn += 1
            n = tp + fn + fp + tn
            if n == 0:
                continue
            sens = tp / (tp + fn) if (tp + fn) else None
            spec = tn / (tn + fp) if (tn + fp) else None
            agree = (tp + tn) / n
            results.append({
                "panel": Path(meta_path).stem.replace("Meta data for ", "").replace("_submit", ""),
                "clinical_column": col,
                "organism_terms": "; ".join(terms),
                "n_compared": n,
                "TP": tp, "FN": fn, "FP": fp, "TN": tn,
                "sensitivity": f"{sens*100:.1f}%" if sens is not None else "n/a",
                "specificity": f"{spec*100:.1f}%" if spec is not None else "n/a",
                "agreement": f"{agree*100:.1f}%",
            })

    if unmapped_seen:
        print(f"NOTE: no PATHOGEN_MAP entry for columns (skipped): {sorted(unmapped_seen)} "
              f"- add them to PATHOGEN_MAP if they should be compared.")

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["panel", "clinical_column", "organism_terms", "n_compared",
                  "TP", "FN", "FP", "TN", "sensitivity", "specificity", "agreement"]
    with out_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)

    print(f"Wrote {len(results)} pathogen concordance row(s) -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
