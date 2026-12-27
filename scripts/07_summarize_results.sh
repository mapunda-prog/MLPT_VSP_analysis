#!/usr/bin/env bash
# Aggregate taxprofiler outputs into human-friendly deliverables:
#   - taxonimies/bracken_merged_abundance.tsv       (wide taxon x sample matrix)
#   - taxonimies/compiled_detections.tsv            (long: sample, tool, organism, reads, abundance_pct)
#   - taxonimies/compiled_detections.annotated.tsv  (+ is_control/control_baseline_reads/cleared_control)
#   - taxonimies/compiled_detections.confident.tsv  (non-control calls that cleared the control baseline)
#   - taxonimies/dengue_serotypes.tsv               (per sample: dominant serotype, secondary serotype ratios)
#   - figures/multiqc_report.html                   (QC + classification summary)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV"

mkdir -p "$TAXONOMIES_DIR" "$FIGURES_DIR"

# data/results accumulates across batches (taxprofiler publishes every run into
# the same --outdir), so when a run manifest exists it defines which samples
# belong to THIS batch; everything else under RESULTS_DIR is another batch's and
# is excluded from the deliverables below.
RUN_MANIFEST_ARG=()
ONLY_BATCH_ARG=()
if [ -s "${RUN_MANIFEST:-}" ]; then
  RUN_MANIFEST_ARG=(--run-manifest "$RUN_MANIFEST")
  ONLY_BATCH_ARG=(--only-manifest-samples)
  echo "==> Restricting deliverables to the $(($(wc -l < "$RUN_MANIFEST") - 1)) sample(s) in ${RUN_MANIFEST}"
fi

echo "==> Merging Bracken abundance tables"
python3 "${SCRIPT_DIR}/lib/merge_bracken.py" \
  --results-dir "$RESULTS_DIR" \
  "${RUN_MANIFEST_ARG[@]}" \
  --out "${TAXONOMIES_DIR}/bracken_merged_abundance.tsv"

echo "==> Compiling Bracken + Kaiju detections (sample, run, tool, organism, reads, abundance)"
python3 "${SCRIPT_DIR}/lib/compile_detections.py" \
  --results-dir "$RESULTS_DIR" \
  "${RUN_MANIFEST_ARG[@]}" "${ONLY_BATCH_ARG[@]}" \
  --out "${TAXONOMIES_DIR}/compiled_detections.tsv"

echo "==> Flagging calls against negative control background (pattern: ${NEGATIVE_CONTROL_PATTERN}, floor: ${NEGATIVE_CONTROL_MIN_READS} reads)"
CROSS_TOOL_ARG=()
[ "${NEGATIVE_CONTROL_CROSS_TOOL:-0}" = "1" ] && CROSS_TOOL_ARG=(--cross-tool-baseline)

# Pass only the taxonomies that actually exist, so a missing nodes.dmp degrades
# to the old name-based behaviour with a warning instead of failing the step.
TAXONOMY_ARGS=()
for spec in ${NEGATIVE_CONTROL_TAXONOMY:-}; do
  nodes_path="${spec#*=}"
  if [ -s "$nodes_path" ]; then
    TAXONOMY_ARGS+=(--taxonomy "$spec")
  else
    echo "WARNING: no taxonomy file at ${nodes_path} - control hits at a higher rank than a" >&2
    echo "         sample's call will not constrain it for '${spec%%=*}'." >&2
  fi
done
python3 "${SCRIPT_DIR}/lib/filter_negative_controls.py" \
  --in "${TAXONOMIES_DIR}/compiled_detections.tsv" \
  --out-annotated "${TAXONOMIES_DIR}/compiled_detections.annotated.tsv" \
  --out-confident "${TAXONOMIES_DIR}/compiled_detections.confident.tsv" \
  --control-pattern "$NEGATIVE_CONTROL_PATTERN" \
  --factor "$NEGATIVE_CONTROL_FACTOR" \
  --min-reads "$NEGATIVE_CONTROL_MIN_READS" \
  "${CROSS_TOOL_ARG[@]}" "${TAXONOMY_ARGS[@]}"

echo "==> Resolving dengue serotypes per sample (co-infection threshold: ${DENGUE_COINFECTION_THRESHOLD} of dominant)"
python3 "${SCRIPT_DIR}/lib/resolve_dengue_serotypes.py" \
  --in "${TAXONOMIES_DIR}/compiled_detections.confident.tsv" \
  --out "${TAXONOMIES_DIR}/dengue_serotypes.tsv" \
  --tool "$DENGUE_SEROTYPE_TOOL" \
  --threshold "$DENGUE_COINFECTION_THRESHOLD" \
  "${RUN_MANIFEST_ARG[@]}" || \
  echo "WARNING: serotype resolution failed or found no ${DENGUE_SEROTYPE_TOOL} calls." >&2

echo "==> Running MultiQC over taxprofiler results"
# Restrict MultiQC to this batch's files when a manifest exists, for the same
# reason as above; fall back to the whole directory if the list can't be built.
MULTIQC_INPUT=("$RESULTS_DIR")
if [ -s "${RUN_MANIFEST:-}" ]; then
  MULTIQC_LIST="${LOG_DIR}/multiqc_file_list.txt"
  if python3 "${SCRIPT_DIR}/lib/batch_file_list.py" \
       --results-dir "$RESULTS_DIR" --run-manifest "$RUN_MANIFEST" --out "$MULTIQC_LIST"; then
    MULTIQC_INPUT=(--file-list "$MULTIQC_LIST")
  else
    echo "WARNING: could not restrict MultiQC to this batch; reporting on all of ${RESULTS_DIR}." >&2
  fi
fi
multiqc "${MULTIQC_INPUT[@]}" -o "${FIGURES_DIR}" -n multiqc_report --force || \
  echo "WARNING: multiqc failed or found nothing to summarize." >&2

echo "==> Deacon host-removal stats: ${HOST_REMOVED_DIR}/deacon_summary.tsv"
echo "==> Bracken abundance matrix: ${TAXONOMIES_DIR}/bracken_merged_abundance.tsv"
echo "==> Compiled detections (Bracken+Kaiju): ${TAXONOMIES_DIR}/compiled_detections.tsv"
echo "==> Detections + control-baseline flags: ${TAXONOMIES_DIR}/compiled_detections.annotated.tsv"
echo "==> Confident (control-cleared) detections: ${TAXONOMIES_DIR}/compiled_detections.confident.tsv"
echo "==> Per-sample dengue serotypes: ${TAXONOMIES_DIR}/dengue_serotypes.tsv"
echo "==> MultiQC report: ${FIGURES_DIR}/multiqc_report.html"
echo "==> Raw per-tool outputs (Kraken2/Bracken/Kaiju reports): ${RESULTS_DIR}"
