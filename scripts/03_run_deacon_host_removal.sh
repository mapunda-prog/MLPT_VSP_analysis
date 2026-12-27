#!/usr/bin/env bash
# Remove human reads from each sample in data/raw_samplesheet.csv using deacon,
# against the prebuilt panhuman-1 index. Depleted (non-human) reads are written
# to data/host_removed/<sample>_R{1,2}.dehost.fastq.gz.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV"

if [ ! -f "$DEACON_INDEX" ]; then
  echo "ERROR: deacon index not found at $DEACON_INDEX. Run scripts/01_fetch_deacon_index.sh first." >&2
  exit 1
fi

if [ ! -f "$RAW_SAMPLESHEET" ]; then
  echo "ERROR: $RAW_SAMPLESHEET not found. Run scripts/02_make_samplesheet_raw.sh first." >&2
  exit 1
fi

mkdir -p "$HOST_REMOVED_DIR" "$LOG_DIR"

tail -n +2 "$RAW_SAMPLESHEET" | while IFS=, read -r sample fq1 fq2; do
  [ -z "$sample" ] && continue
  out1="${HOST_REMOVED_DIR}/${sample}_R1.dehost.fastq.gz"
  out2="${HOST_REMOVED_DIR}/${sample}_R2.dehost.fastq.gz"
  summary="${HOST_REMOVED_DIR}/${sample}.deacon_summary.json"

  if [ -f "$out1" ] && [ -f "$out2" ]; then
    echo "==> [$sample] already dehosted, skipping"
    continue
  fi

  echo "==> [$sample] removing human reads"
  deacon filter \
    --deplete \
    --abs-threshold "$DEACON_ABS_THRESHOLD" \
    --rel-threshold "$DEACON_REL_THRESHOLD" \
    --threads "$DEACON_THREADS" \
    --summary "$summary" \
    "$DEACON_INDEX" "$fq1" "$fq2" \
    -o "$out1" -O "$out2" \
    2>&1 | tee "${LOG_DIR}/${sample}.deacon.log"
done

MANIFEST_ARG=()
[ -s "${RUN_MANIFEST:-}" ] && MANIFEST_ARG=(--run-manifest "$RUN_MANIFEST")

python3 "${SCRIPT_DIR}/lib/summarize_deacon.py" \
  --indir "$HOST_REMOVED_DIR" \
  "${MANIFEST_ARG[@]}" \
  --out "${HOST_REMOVED_DIR}/deacon_summary.tsv"

echo "==> Host removal complete. Per-sample stats: ${HOST_REMOVED_DIR}/deacon_summary.tsv"
