#!/usr/bin/env bash
# Scan data/raw_fastq for paired-end fastq.gz files and write data/raw_samplesheet.csv
# (sample,fastq_1,fastq_2), consumed by 03_run_deacon_host_removal.sh.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV"

python3 "${SCRIPT_DIR}/lib/pair_fastqs.py" \
  --indir "$RAW_FASTQ_DIR" \
  --out "$RAW_SAMPLESHEET"

echo "==> Raw samplesheet: $RAW_SAMPLESHEET"
column -s, -t "$RAW_SAMPLESHEET"
