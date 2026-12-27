#!/usr/bin/env bash
# Stage this batch's sequencing runs into data/raw_fastq as symlinks, and write
# data/run_manifest.tsv recording which run each sample came from.
#
# The sequencer drop keeps each run in its own directory (with spaces in the
# name) and each run's reads in a Fastq/ subdirectory; the rest of the pipeline
# expects one flat directory. This step bridges the two without copying data.
#
# All runs matching VSP_RUN_DIR_GLOB under VSP_RUN_SOURCE_ROOT are staged into
# ONE batch; the run is preserved as a column in the final detection tables
# rather than by splitting the analysis.
#
# Configure VSP_RUN_SOURCE_ROOT / VSP_RUN_DIR_GLOB in config/project.env.
#
# Usage:
#   bash scripts/01b_stage_run_fastqs.sh            # stage
#   bash scripts/01b_stage_run_fastqs.sh --dry-run  # report only, change nothing

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV" 2>/dev/null || true

if [ -z "${VSP_RUN_SOURCE_ROOT:-}" ]; then
  echo "VSP_RUN_SOURCE_ROOT is not set in config/project.env - nothing to stage."
  echo "Set it to the directory holding this batch's run folders, or drop fastq.gz"
  echo "files into ${RAW_FASTQ_DIR} by hand and run scripts/02_make_samplesheet_raw.sh."
  exit 0
fi

if [ ! -d "$VSP_RUN_SOURCE_ROOT" ]; then
  echo "ERROR: VSP_RUN_SOURCE_ROOT does not exist or is not a directory: $VSP_RUN_SOURCE_ROOT" >&2
  exit 1
fi

RENAME_ARGS=()
if [ -n "${VSP_SAMPLE_PREFIX_RENAME:-}" ]; then
  # Space-separated list of OLD=NEW prefix rewrites.
  for rename in $VSP_SAMPLE_PREFIX_RENAME; do
    RENAME_ARGS+=(--rename-prefix "$rename")
  done
fi

python3 "${SCRIPT_DIR}/lib/link_run_fastqs.py" \
  --source-root "$VSP_RUN_SOURCE_ROOT" \
  --run-glob "$VSP_RUN_DIR_GLOB" \
  --outdir "$RAW_FASTQ_DIR" \
  --manifest "$RUN_MANIFEST" \
  --exclude "$VSP_SAMPLE_EXCLUDE_PATTERN" \
  --control-pattern "$NEGATIVE_CONTROL_PATTERN" \
  "${RENAME_ARGS[@]}" \
  "$@"
