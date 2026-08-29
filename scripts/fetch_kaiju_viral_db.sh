#!/usr/bin/env bash
# One-time download of Kaiju's official prebuilt viral database
# (kaiju_db_viruses_<date>.tgz) - built from NCBI RefSeq viral protein
# sequences - into $KAIJU_VIRAL_DB (see config/project.env).
#
# Usage: bash scripts/fetch_kaiju_viral_db.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"

# Latest available as of 2026-08-29 - check
# https://bioinformatics-centre.github.io/kaiju/downloads.html for a newer date
# and override via: KAIJU_DB_DATE=YYYY-MM-DD bash scripts/fetch_kaiju_viral_db.sh
KAIJU_DB_DATE="${KAIJU_DB_DATE:-2024-08-15}"
KAIJU_DB_YEAR="${KAIJU_DB_DATE:0:4}"
KAIJU_DB_URL="https://kaiju-idx.s3.eu-central-1.amazonaws.com/${KAIJU_DB_YEAR}/kaiju_db_viruses_${KAIJU_DB_DATE}.tgz"

DEST_DIR="$KAIJU_VIRAL_DB"
mkdir -p "$DEST_DIR"

if ls "$DEST_DIR"/*.fmi >/dev/null 2>&1; then
  echo "Kaiju viral database already present in $DEST_DIR:"
  ls -lh "$DEST_DIR"
  echo "Remove its contents first (or point KAIJU_VIRAL_DB elsewhere) to re-download."
  exit 0
fi

TARBALL="${DEST_DIR}/kaiju_db_viruses_${KAIJU_DB_DATE}.tgz"
echo "==> Downloading Kaiju viral (RefSeq) database ${KAIJU_DB_DATE} (~0.27GB)"
echo "    $KAIJU_DB_URL"
curl -L -o "$TARBALL" "$KAIJU_DB_URL"

echo "==> Extracting into $DEST_DIR"
tar -xzf "$TARBALL" -C "$DEST_DIR"
rm -f "$TARBALL"

echo "==> Kaiju viral database ready: $DEST_DIR"
ls -lh "$DEST_DIR"
echo "    (contains the .fmi index plus NCBI taxonomy nodes.dmp/names.dmp)"
echo "==> Re-run scripts/05_make_database_sheet.sh to pick this path up in databases.csv"
