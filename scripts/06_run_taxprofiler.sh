#!/usr/bin/env bash
# Run nf-core/taxprofiler (Kraken2 + Bracken + Kaiju) on the host-removed reads,
# on a single server via Singularity/Apptainer with the local executor.
# Host removal is NOT repeated here - it was already done by deacon in step 03,
# so --perform_shortread_hostremoval is intentionally omitted.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV"   # so `java` resolves to the env's openjdk=17

for f in "$TAXPROFILER_SAMPLESHEET" "$DATABASE_SHEET"; do
  if [ ! -s "$f" ]; then
    echo "ERROR: $f is missing or empty. Run scripts/04 and scripts/05 first." >&2
    exit 1
  fi
done

mkdir -p "$RESULTS_DIR" "$LOG_DIR" "$NXF_SINGULARITY_CACHEDIR"
export NXF_SINGULARITY_CACHEDIR

VERSION_ARG=()
if [ -n "$TAXPROFILER_VERSION" ]; then
  VERSION_ARG=(-r "$TAXPROFILER_VERSION")
fi

nextflow run nf-core/taxprofiler \
  "${VERSION_ARG[@]}" \
  --input "$TAXPROFILER_SAMPLESHEET" \
  --databases "$DATABASE_SHEET" \
  --outdir "$RESULTS_DIR" \
  -profile "$CONTAINER_PROFILE" \
  -c "${SCRIPT_DIR}/../config/nextflow_local.config" \
  --perform_shortread_qc \
  --run_kraken2 \
  --run_bracken \
  --run_kaiju \
  -with-report "${LOG_DIR}/taxprofiler_report.html" \
  -with-trace "${LOG_DIR}/taxprofiler_trace.txt" \
  -with-timeline "${LOG_DIR}/taxprofiler_timeline.html" \
  -resume

echo "==> taxprofiler finished. Results: $RESULTS_DIR"
