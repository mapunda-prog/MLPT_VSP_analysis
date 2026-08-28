#!/usr/bin/env bash
# Build the nf-core/taxprofiler samplesheet from the deacon-cleaned (host-removed)
# fastq files, using the sample list from data/raw_samplesheet.csv.
#
# Output columns: sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"

if [ ! -f "$RAW_SAMPLESHEET" ]; then
  echo "ERROR: $RAW_SAMPLESHEET not found. Run scripts/02_make_samplesheet_raw.sh first." >&2
  exit 1
fi

mkdir -p "$(dirname "$TAXPROFILER_SAMPLESHEET")"
echo "sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta" > "$TAXPROFILER_SAMPLESHEET"

missing=0
tail -n +2 "$RAW_SAMPLESHEET" | while IFS=, read -r sample _fq1 _fq2; do
  [ -z "$sample" ] && continue
  fq1="${HOST_REMOVED_DIR}/${sample}_R1.dehost.fastq.gz"
  fq2="${HOST_REMOVED_DIR}/${sample}_R2.dehost.fastq.gz"
  if [ ! -f "$fq1" ] || [ ! -f "$fq2" ]; then
    echo "WARNING: host-removed fastqs missing for sample '$sample' (expected $fq1 / $fq2). Run 03_run_deacon_host_removal.sh." >&2
    continue
  fi
  echo "${sample},${sample},ILLUMINA,${fq1},${fq2}," >> "$TAXPROFILER_SAMPLESHEET"
done

echo "==> Taxprofiler samplesheet: $TAXPROFILER_SAMPLESHEET"
column -s, -t "$TAXPROFILER_SAMPLESHEET"
