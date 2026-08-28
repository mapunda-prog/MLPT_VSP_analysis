#!/usr/bin/env bash
# Aggregate taxprofiler outputs into human-friendly deliverables:
#   - taxonimies/bracken_merged_abundance.tsv  (wide taxon x sample matrix)
#   - figures/multiqc_report.html              (QC + classification summary)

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

echo "==> Running MultiQC over taxprofiler results"
multiqc "$RESULTS_DIR" -o "${FIGURES_DIR}" -n multiqc_report --force || \
  echo "WARNING: multiqc failed or found nothing to summarize." >&2

echo "==> Deacon host-removal stats: ${HOST_REMOVED_DIR}/deacon_summary.tsv"
echo "==> Bracken abundance matrix: ${TAXONOMIES_DIR}/bracken_merged_abundance.tsv"
echo "==> MultiQC report: ${FIGURES_DIR}/multiqc_report.html"
echo "==> Raw per-tool outputs (Kraken2/Bracken/Kaiju reports): ${RESULTS_DIR}"
