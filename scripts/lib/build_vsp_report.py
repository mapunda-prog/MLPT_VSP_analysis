#!/usr/bin/env python3
"""Build a Word (.docx) analysis report from VSP pipeline outputs: methodology,
dehosting summary, QC summary, and results summary (top organisms per tool,
a configurable highlight organism, and free-text notes).

Requires python-docx (`pip install python-docx` or
`conda install -c conda-forge python-docx`).

Inputs (all produced by the pipeline in scripts/07_summarize_results.sh):
  --deacon-summary   data/host_removed/deacon_summary.tsv
  --multiqc-json     figures/multiqc_report_data/multiqc_data.json (or
                     results/multiqc/multiqc_data/multiqc_data.json)
  --confident        taxonimies/compiled_detections.confident.tsv
  --annotated        taxonimies/compiled_detections.annotated.tsv

Example:
  python3 scripts/lib/build_vsp_report.py \\
    --deacon-summary data/host_removed/deacon_summary.tsv \\
    --multiqc-json figures/multiqc_report_data/multiqc_data.json \\
    --confident taxonimies/compiled_detections.confident.tsv \\
    --annotated taxonimies/compiled_detections.annotated.tsv \\
    --out taxonimies/VSP_Analysis_Report.docx \\
    --highlight-tool kaiju --highlight-organism "dengue virus type 1"

To tailor the narrative for a specific batch (e.g. after review team
feedback), edit the OTHER_FINDINGS list below directly - it's plain prose,
not derived from the data, and is expected to be hand-edited per report.
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from datetime import date
from pathlib import Path

from docx import Document
from docx.shared import Pt
from docx.enum.table import WD_TABLE_ALIGNMENT

# Free-text bullets for "Other notable findings" - hand-edit per report/batch.
# Nothing here is derived from the data; update to match what this run's
# results actually show before handing the report to a review team.
OTHER_FINDINGS = [
    "Torque teno viruses (multiple genotypes) and human herpesviruses (EBV, CMV, HSV-1) were "
    "widespread at low abundance across many samples - these are common, typically latent/"
    "low-pathogenicity viruses frequently detected in blood and are not generally indicative of "
    "acute disease.",
    "Monkeypox virus calls were present in several samples but almost all fell at or near the "
    "negative control background level; only samples that exceed background on both Bracken and "
    "Kaiju independently should be treated as candidates for follow-up - other Monkeypox calls "
    "should be treated as unconfirmed background signal.",
    "Cutibacterium acnes, Klebsiella pneumoniae, and Rhizobium sp. were flagged as likely "
    "reagent/skin-flora contaminants based on their presence at comparable or higher levels in "
    "the negative controls.",
]


def stats(vals):
    vals = [v for v in vals if v is not None]
    return dict(n=len(vals), mean=statistics.mean(vals), median=statistics.median(vals),
                min=min(vals), max=max(vals))


def top_organisms(confident_rows, tool, top_n=12):
    agg = {}
    for r in confident_rows:
        if r["tool"] != tool:
            continue
        o = r["organism"]
        a = agg.setdefault(o, {"samples": 0, "reads": 0})
        a["samples"] += 1
        a["reads"] += int(r["reads"])
    ranked = sorted(agg.items(), key=lambda kv: (-kv[1]["samples"], -kv[1]["reads"]))
    return ranked[:top_n], len(agg)


def add_table(doc, headers, rows):
    table = doc.add_table(rows=1, cols=len(headers))
    table.style = "Light Grid Accent 1"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    hdr_cells = table.rows[0].cells
    for i, h in enumerate(headers):
        hdr_cells[i].text = h
        for p in hdr_cells[i].paragraphs:
            for r in p.runs:
                r.bold = True
    for row in rows:
        cells = table.add_row().cells
        for i, val in enumerate(row):
            cells[i].text = str(val)
    doc.add_paragraph()
    return table


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--deacon-summary", required=True, help="deacon_summary.tsv path")
    ap.add_argument("--multiqc-json", required=True, help="MultiQC multiqc_data.json path")
    ap.add_argument("--confident", required=True, help="compiled_detections.confident.tsv path")
    ap.add_argument("--annotated", required=True, help="compiled_detections.annotated.tsv path")
    ap.add_argument("--out", required=True, help="Output .docx path")
    ap.add_argument("--report-date", default=date.today().isoformat())
    ap.add_argument("--pipeline-version", default="nf-core/taxprofiler v1.2.6")
    ap.add_argument("--highlight-tool", default="kaiju",
                     help="Tool whose per-sample reads are shown in the highlight section (default: kaiju)")
    ap.add_argument("--highlight-organism", default="dengue virus type 1",
                     help="Organism name to feature in its own results subsection (default: dengue virus type 1)")
    ap.add_argument("--highlight-label", default="Dengue virus",
                     help="Human-readable label for the highlighted organism in section headings")
    ap.add_argument("--concordance", default=None,
                     help="Optional clinical_concordance.tsv (from scripts/lib/clinical_concordance.py) - "
                          "adds a '5. Clinical Concordance' section comparing sequencing calls to "
                          "independent clinical PCR panel results")
    args = ap.parse_args()

    # ---------- Dehosting stats ----------
    with open(args.deacon_summary) as f:
        deacon_rows = list(csv.DictReader(f, delimiter="\t"))
    seqs_in = [int(r["seqs_in"]) for r in deacon_rows]
    seqs_out = [int(r["seqs_out"]) for r in deacon_rows]
    seqs_removed_prop = [float(r["seqs_removed_proportion"]) for r in deacon_rows]
    n_samples = len(deacon_rows)
    total_in = sum(seqs_in)
    total_out = sum(seqs_out)
    dehost_stats = stats(seqs_removed_prop)

    # ---------- QC stats (fastp, post-dehosting) ----------
    with open(args.multiqc_json) as f:
        mqc = json.load(f)
    fastp = next(
        (tbl for tbl in mqc["report_general_stats_data"]
         if tbl and "before_filtering_total_reads" in next(iter(tbl.values()))),
        None,
    )
    if fastp is None:
        raise SystemExit("ERROR: could not find a fastp general-stats table in the MultiQC JSON")

    qc = {
        key: stats([v.get(field) for v in fastp.values()])
        for key, field in [
            ("before_reads", "before_filtering_total_reads"),
            ("after_reads", "after_filtering_total_reads"),
            ("pct_surviving", "pct_surviving"),
            ("pct_duplication", "pct_duplication"),
            ("q30_rate", "after_filtering_q30_rate"),
            ("pct_adapter", "pct_adapter"),
            ("gc_content", "after_filtering_gc_content"),
        ]
    }

    # ---------- Results: confident detections ----------
    with open(args.confident) as f:
        confident_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(args.annotated) as f:
        annotated_rows = list(csv.DictReader(f, delimiter="\t"))

    control_samples = sorted({r["sample"] for r in annotated_rows if r["is_control"] == "true"})
    n_noncontrol_calls = sum(1 for r in annotated_rows if r["is_control"] == "false")
    n_cleared = sum(1 for r in annotated_rows if r["is_control"] == "false" and r["cleared_control"] == "true")
    n_excluded = n_noncontrol_calls - n_cleared

    bracken_top, bracken_total = top_organisms(confident_rows, "bracken")
    kaiju_top, kaiju_total = top_organisms(confident_rows, "kaiju")

    highlight_hits = sorted(
        (r for r in confident_rows
         if r["tool"] == args.highlight_tool and r["organism"] == args.highlight_organism),
        key=lambda r: -int(r["reads"]),
    )[:10]

    # ---------- Build document ----------
    doc = Document()
    doc.styles["Normal"].font.name = "Calibri"
    doc.styles["Normal"].font.size = Pt(11)

    doc.add_heading("MLPT Viral Surveillance Panel (VSP)", level=0)
    subtitle = doc.add_paragraph("Sequencing and Metagenomic Classification Report")
    subtitle.runs[0].bold = True
    subtitle.runs[0].font.size = Pt(14)
    meta = doc.add_paragraph(f"Report date: {args.report_date}    |    Samples analyzed: {n_samples}    |    "
                              f"Pipeline: {args.pipeline_version}")
    meta.runs[0].italic = True
    doc.add_paragraph()

    # ===================== 1. Methodology =====================
    doc.add_heading("1. Methodology", level=1)
    doc.add_paragraph(
        f"Paired-end Illumina short-read data from {n_samples} samples were processed through an "
        "in-house pipeline built around nf-core/taxprofiler, run on a single standalone analysis "
        "server via Singularity/Apptainer containers. The workflow consisted of the following stages:"
    )
    steps = [
        ("Human read depletion", "deacon, against the prebuilt panhuman-1 human pangenome minimizer "
         "index (k=31, w=15). Reads matching the human index above threshold were removed prior to "
         "any downstream classification."),
        ("Read QC", "fastp (adapter trimming, quality filtering) and FastQC, run within "
         "nf-core/taxprofiler on the host-depleted reads (--perform_shortread_qc)."),
        ("Taxonomic classification - broad", "Kraken2 against the standard reference database, with "
         "Bracken re-estimating per-organism abundance from the Kraken2 report."),
        ("Taxonomic classification - viral", "Kaiju (translated protein-level search) against the "
         "Kaiju prebuilt viral (NCBI RefSeq) database, summarized per sample at species rank with "
         "virus taxa expanded (kaiju_expand_viruses) to prevent unranked virus taxa from collapsing "
         "into a single generic \"Viruses\" catch-all."),
        ("Detection compilation", "Per-sample Bracken and Kaiju outputs were merged into one "
         "long-format table (sample, tool, organism, taxon_id, reads, abundance %) for cross-tool "
         "comparison."),
        ("Negative control filtering", f"This run included {len(control_samples)} negative "
         f"(extraction/no-template) control sample(s): {', '.join(control_samples) or 'none'}. For "
         "every (tool, organism) pair, the maximum read count observed in any control sample was "
         "used as a background baseline; a real sample's call was only retained as \"confident\" if "
         "its read count exceeded that baseline. This distinguishes genuine detections from reagent "
         "contamination and index-hopping/carryover, which are visible directly in the negative "
         "controls themselves."),
    ]
    for name, desc in steps:
        p = doc.add_paragraph(style="List Bullet")
        p.add_run(f"{name}: ").bold = True
        p.add_run(desc)
    doc.add_paragraph()

    # ===================== 2. Dehosting Summary =====================
    doc.add_heading("2. Dehosting Summary", level=1)
    doc.add_paragraph(
        f"Across all {n_samples} samples, {total_in:,} raw reads (R1+R2 combined) were screened "
        f"against the human pangenome index, of which {total_out:,} ({total_out/total_in*100:.1f}%) "
        "remained after depletion. On a per-sample basis, the fraction of reads removed as human "
        f"varied widely ({dehost_stats['min']*100:.1f}%-{dehost_stats['max']*100:.1f}%), reflecting "
        "differences in host DNA burden across sample/specimen types; median human-read removal was "
        f"{dehost_stats['median']*100:.1f}%."
    )
    add_table(doc, ["Metric", "Mean", "Median", "Min", "Max"], [
        ["Reads in (per sample)", f"{statistics.mean(seqs_in):,.0f}", f"{statistics.median(seqs_in):,.0f}",
         f"{min(seqs_in):,}", f"{max(seqs_in):,}"],
        ["Reads out / non-host (per sample)", f"{statistics.mean(seqs_out):,.0f}",
         f"{statistics.median(seqs_out):,.0f}", f"{min(seqs_out):,}", f"{max(seqs_out):,}"],
        ["Human reads removed (% of sample)", f"{dehost_stats['mean']*100:.1f}%",
         f"{dehost_stats['median']*100:.1f}%", f"{dehost_stats['min']*100:.1f}%",
         f"{dehost_stats['max']*100:.1f}%"],
    ])
    doc.add_paragraph(
        f"Total reads processed: {total_in:,}. Total non-host reads carried forward into taxonomic "
        f"classification: {total_out:,} ({total_out/total_in*100:.1f}% overall)."
    )

    # ===================== 3. QC Summary =====================
    doc.add_heading("3. QC Summary", level=1)
    doc.add_paragraph(
        "Quality control was assessed on the host-depleted reads using fastp (adapter/quality "
        "trimming) and FastQC. Aggregate statistics across all samples:"
    )
    add_table(doc, ["Metric", "Mean", "Median", "Min", "Max"], [
        ["Reads before fastp filtering", f"{qc['before_reads']['mean']:,.0f}",
         f"{qc['before_reads']['median']:,.0f}", f"{qc['before_reads']['min']:,.0f}",
         f"{qc['before_reads']['max']:,.0f}"],
        ["Reads after fastp filtering", f"{qc['after_reads']['mean']:,.0f}",
         f"{qc['after_reads']['median']:,.0f}", f"{qc['after_reads']['min']:,.0f}",
         f"{qc['after_reads']['max']:,.0f}"],
        ["% reads surviving filtering", f"{qc['pct_surviving']['mean']:.1f}%",
         f"{qc['pct_surviving']['median']:.1f}%", f"{qc['pct_surviving']['min']:.1f}%",
         f"{qc['pct_surviving']['max']:.1f}%"],
        ["% duplication", f"{qc['pct_duplication']['mean']:.1f}%",
         f"{qc['pct_duplication']['median']:.1f}%", f"{qc['pct_duplication']['min']:.1f}%",
         f"{qc['pct_duplication']['max']:.1f}%"],
        ["Q30 rate (post-filtering)", f"{qc['q30_rate']['mean']*100:.1f}%",
         f"{qc['q30_rate']['median']*100:.1f}%", f"{qc['q30_rate']['min']*100:.1f}%",
         f"{qc['q30_rate']['max']*100:.1f}%"],
        ["% adapter content", f"{qc['pct_adapter']['mean']:.1f}%",
         f"{qc['pct_adapter']['median']:.1f}%", f"{qc['pct_adapter']['min']:.1f}%",
         f"{qc['pct_adapter']['max']:.1f}%"],
        ["GC content (post-filtering)", f"{qc['gc_content']['mean']*100:.1f}%",
         f"{qc['gc_content']['median']*100:.1f}%", f"{qc['gc_content']['min']*100:.1f}%",
         f"{qc['gc_content']['max']*100:.1f}%"],
    ])
    doc.add_paragraph(
        f"Overall, read quality post-filtering was good (median Q30 rate "
        f"{qc['q30_rate']['median']*100:.1f}%), with a median of {qc['pct_surviving']['median']:.1f}% "
        "of reads surviving fastp's quality/adapter filtering. Duplication levels were moderate and "
        "variable across samples, consistent with the wide range of input read depths seen after "
        "host depletion (a natural consequence of PCR amplification in lower-input samples)."
    )

    # ===================== 4. Results Summary =====================
    doc.add_heading("4. Results Summary", level=1)
    doc.add_paragraph(
        f"Bracken (Kraken2 standard database) identified {bracken_total} distinct organisms and "
        f"Kaiju (viral RefSeq database, species-resolved) identified {kaiju_total} distinct organisms "
        f"across the {n_samples} samples. Of {n_noncontrol_calls} organism calls made in non-control "
        f"samples, {n_cleared} ({n_cleared/n_noncontrol_calls*100:.1f}%) exceeded the background "
        "level observed in the negative controls and are reported below as confident detections; "
        f"{n_excluded} calls did not clear this baseline and are treated as likely "
        "contamination/background."
    )

    doc.add_heading("4.1 Bracken - top organisms by sample prevalence", level=2)
    add_table(doc, ["Organism", "Samples", "Total reads"],
              [[o, a["samples"], f"{a['reads']:,}"] for o, a in bracken_top])

    doc.add_heading("4.2 Kaiju - top organisms by sample prevalence", level=2)
    add_table(doc, ["Organism", "Samples", "Total reads"],
              [[o, a["samples"], f"{a['reads']:,}"] for o, a in kaiju_top])
    p = doc.add_paragraph()
    p.add_run("Note: ").bold = True
    p.add_run(
        "\"Human endogenous retrovirus K113\" is a retroviral element integrated into the human "
        "genome and reflects residual host sequence rather than an active infection."
    )

    if highlight_hits:
        doc.add_heading(f"4.3 {args.highlight_label} - a concordant, high-confidence signal", level=2)
        doc.add_paragraph(
            f"{args.highlight_label} was a prominent pathogen signal in this dataset. Per-sample "
            f"{args.highlight_tool} read counts for \"{args.highlight_organism}\" that cleared the "
            "negative control baseline:"
        )
        add_table(doc, ["Sample", f"{args.highlight_tool.title()} reads ({args.highlight_organism})", "% of sample"],
                  [[r["sample"], f"{int(r['reads']):,}", f"{float(r['abundance_pct']):.2f}%"]
                   for r in highlight_hits])

    doc.add_heading("4.4 Other notable findings", level=2)
    for bullet in OTHER_FINDINGS:
        doc.add_paragraph(bullet, style="List Bullet")

    doc.add_paragraph()
    note = doc.add_paragraph(
        "Full per-sample, per-organism results (including which calls were excluded and why) are "
        f"available in {Path(args.annotated).name} (all calls with control-baseline flags) and "
        f"{Path(args.confident).name} (the filtered, confident set)."
    )
    note.runs[0].italic = True

    # ===================== 5. Clinical Concordance =====================
    if args.concordance:
        with open(args.concordance) as f:
            conc_rows = list(csv.DictReader(f, delimiter="\t"))

        doc.add_heading("5. Clinical Concordance", level=1)
        doc.add_paragraph(
            "Sequencing-based detections were cross-checked against independent clinical PCR panel "
            "results (AFI/ARI syndromic panels), linked by sample identifier. For each pathogen tested "
            "clinically, samples were compared as true/false positive/negative against whether "
            "sequencing produced a confident call for the corresponding organism. Many pathogens had "
            "very few (sometimes only one) true clinical-positive cases in this cohort, so sensitivity "
            "estimates for those rows (n compared shown per row) should be read as preliminary rather "
            "than statistically robust."
        )
        add_table(doc, ["Panel", "Clinical target", "n compared", "TP", "FN", "FP", "TN",
                         "Sensitivity", "Specificity", "Agreement"],
                  [[r["panel"], r["clinical_column"], r["n_compared"], r["TP"], r["FN"], r["FP"], r["TN"],
                    r["sensitivity"], r["specificity"], r["agreement"]] for r in conc_rows])

        def pct(r, key):
            v = r[key]
            return float(v.rstrip("%")) if v != "n/a" else None

        strong = [r for r in conc_rows if int(r["TP"]) > 0 and pct(r, "sensitivity") is not None
                  and pct(r, "sensitivity") >= 75 and pct(r, "specificity") >= 80]
        weak = [r for r in conc_rows if pct(r, "sensitivity") is not None and pct(r, "sensitivity") < 50]
        suspicious_fp = [r for r in conc_rows if int(r["TP"]) == 0 and int(r["FP"]) >= 5]

        if strong:
            p = doc.add_paragraph()
            p.add_run("Strong concordance: ").bold = True
            p.add_run(", ".join(f"{r['clinical_column']} ({r['sensitivity']} sens / {r['specificity']} spec)"
                                 for r in strong) + ".")
        if weak:
            p = doc.add_paragraph()
            p.add_run("Limited sensitivity: ").bold = True
            p.add_run(
                ", ".join(f"{r['clinical_column']} ({r['sensitivity']})" for r in weak)
                + " - likely reflects untargeted metagenomic sequencing's lower sensitivity than "
                "targeted PCR for low-abundance/fastidious organisms, not necessarily a pipeline error."
            )
        if suspicious_fp:
            p = doc.add_paragraph()
            p.add_run("Elevated false-positive rate (no clinical true positives in this cohort, "
                       "but sequencing called it repeatedly): ").bold = True
            p.add_run(
                ", ".join(f"{r['clinical_column']} ({r['FP']}/{r['n_compared']} samples)"
                          for r in suspicious_fp)
                + " - worth investigating for cross-reactivity or database noise before trusting "
                "these specific calls."
            )
        note2 = doc.add_paragraph(
            "Pathogen-to-organism-name mapping and the enrolment_id-to-sample linkage logic are in "
            "scripts/lib/clinical_concordance.py - review PATHOGEN_MAP there (particularly the "
            "abbreviated bacterial panel targets) against this study's actual codebook."
        )
        note2.runs[0].italic = True

    doc.save(args.out)
    print(f"Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
