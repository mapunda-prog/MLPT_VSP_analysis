#!/usr/bin/env bash
# Fetch the prebuilt human pangenome minimizer index used by deacon for host
# read removal (~3.3GB, k=31 w=15). One-time step (or whenever you want a
# refreshed index).

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "$VSP_CONDA_ENV"

mkdir -p "$INDEX_DIR"

if [ -f "$DEACON_INDEX" ]; then
  echo "Deacon index already present: $DEACON_INDEX"
  exit 0
fi

echo "==> Fetching prebuilt index '${DEACON_INDEX_NAME}' via deacon"
cd "$INDEX_DIR"
if deacon index fetch "$DEACON_INDEX_NAME"; then
  echo "Fetched via 'deacon index fetch'."
else
  echo "WARNING: 'deacon index fetch' failed, falling back to direct download." >&2
  curl -L -o "$DEACON_INDEX" \
    "https://objectstorage.uk-london-1.oraclecloud.com/n/lrbvkel2wjot/b/human-genome-bucket/o/deacon/3/panhuman-1.k31w15.idx"
fi

if [ ! -f "$DEACON_INDEX" ]; then
  echo "ERROR: expected index file not found at $DEACON_INDEX after fetch." >&2
  echo "Check 'deacon index fetch --help' output for the actual output filename/location," >&2
  echo "or download manually from https://zenodo.org/records/17288185" >&2
  exit 1
fi

echo "==> Deacon index ready: $DEACON_INDEX"
