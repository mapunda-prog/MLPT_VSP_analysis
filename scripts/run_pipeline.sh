#!/usr/bin/env bash
# End-to-end VSP analysis: raw fastq -> deacon host removal -> nf-core/taxprofiler
# (Kraken2 + Bracken + Kaiju viral) -> summarized reports.
#
# Prerequisites (one-time, see README.md):
#   bash scripts/00_setup_server.sh
#   bash scripts/01_fetch_deacon_index.sh
#   edit config/project.env (KRAKEN2_DB / BRACKEN_DB / KAIJU_VIRAL_DB)
#
# Usage:
#   bash scripts/run_pipeline.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"

mkdir -p "$LOG_DIR"
RUN_LOG="${LOG_DIR}/pipeline_$(date +%Y%m%d_%H%M%S).log"

run_step() {
  local desc="$1"; shift
  echo ""
  echo "=================================================================="
  echo "  $(date '+%Y-%m-%d %H:%M:%S')  ${desc}"
  echo "=================================================================="
  "$@"
}

{
  run_step "1/7 Stage sequencing runs into raw_fastq" bash "${SCRIPT_DIR}/01b_stage_run_fastqs.sh"
  run_step "2/7 Build raw fastq samplesheet"        bash "${SCRIPT_DIR}/02_make_samplesheet_raw.sh"
  run_step "3/7 Remove human reads with deacon"     bash "${SCRIPT_DIR}/03_run_deacon_host_removal.sh"
  run_step "4/7 Build taxprofiler samplesheet"      bash "${SCRIPT_DIR}/04_make_taxprofiler_samplesheet.sh"
  run_step "5/7 Build taxprofiler database sheet"   bash "${SCRIPT_DIR}/05_make_database_sheet.sh"
  run_step "6/7 Run nf-core/taxprofiler"            bash "${SCRIPT_DIR}/06_run_taxprofiler.sh"
  run_step "7/7 Summarize results"                  bash "${SCRIPT_DIR}/07_summarize_results.sh"
  echo ""
  echo "==> Pipeline complete. See ${TAXONOMIES_DIR} and ${FIGURES_DIR} for deliverables."
} 2>&1 | tee "$RUN_LOG"
