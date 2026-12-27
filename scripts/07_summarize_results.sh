#!/usr/bin/env bash
# Aggregate taxprofiler outputs into human-friendly deliverables:
#   - taxonimies/bracken_merged_abundance.tsv       (wide taxon x sample matrix)
#   - taxonimies/compiled_detections.tsv            (long: sample, tool, organism, reads, abundance_pct)
#   - taxonimies/compiled_detections.annotated.tsv  (+ is_control/control_baseline_reads/cleared_control)
#   - taxonimies/compiled_detections.confident.tsv  (non-control calls that cleared the control baseline)
#   - figures/multiqc_report.html                   (QC + classification summary)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV"

mkdir -p "$TAXONOMIES_DIR" "$FIGURES_DIR"

echo "==> Merging Bracken abundance tables"
python3 "${SCRIPT_DIR}/lib/merge_bracken.py" \
  --results-dir "$RESULTS_DIR" \
  --out "${TAXONOMIES_DIR}/bracken_merged_abundance.tsv"

echo "==> Compiling Bracken + Kaiju detections (sample, tool, organism, reads, abundance)"
# When several sequencing runs were staged into one batch, the manifest written
# by 01b_stage_run_fastqs.sh adds a `run` column to the detection tables.
RUN_MANIFEST_ARG=()
if [ -s "${RUN_MANIFEST:-}" ]; then
  RUN_MANIFEST_ARG=(--run-manifest "$RUN_MANIFEST")
  echo "    (adding run column from ${RUN_MANIFEST})"
fi
python3 "${SCRIPT_DIR}/lib/compile_detections.py" \
  --results-dir "$RESULTS_DIR" \
  "${RUN_MANIFEST_ARG[@]}" \
  --out "${TAXONOMIES_DIR}/compiled_detections.tsv"

echo "==> Flagging calls against negative control background (pattern: ${NEGATIVE_CONTROL_PATTERN})"
python3 "${SCRIPT_DIR}/lib/filter_negative_controls.py" \
  --in "${TAXONOMIES_DIR}/compiled_detections.tsv" \
  --out-annotated "${TAXONOMIES_DIR}/compiled_detections.annotated.tsv" \
  --out-confident "${TAXONOMIES_DIR}/compiled_detections.confident.tsv" \
  --control-pattern "$NEGATIVE_CONTROL_PATTERN" \
  --factor "$NEGATIVE_CONTROL_FACTOR"

echo "==> Running MultiQC over taxprofiler results"
multiqc "$RESULTS_DIR" -o "${FIGURES_DIR}" -n multiqc_report --force || \
  echo "WARNING: multiqc failed or found nothing to summarize." >&2

echo "==> Deacon host-removal stats: ${HOST_REMOVED_DIR}/deacon_summary.tsv"
echo "==> Bracken abundance matrix: ${TAXONOMIES_DIR}/bracken_merged_abundance.tsv"
echo "==> Compiled detections (Bracken+Kaiju): ${TAXONOMIES_DIR}/compiled_detections.tsv"
echo "==> Detections + control-baseline flags: ${TAXONOMIES_DIR}/compiled_detections.annotated.tsv"
echo "==> Confident (control-cleared) detections: ${TAXONOMIES_DIR}/compiled_detections.confident.tsv"
echo "==> MultiQC report: ${FIGURES_DIR}/multiqc_report.html"
echo "==> Raw per-tool outputs (Kraken2/Bracken/Kaiju reports): ${RESULTS_DIR}"
