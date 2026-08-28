#!/usr/bin/env bash
# Generate databases/databases.csv for nf-core/taxprofiler from the DB paths in
# config/project.env (KRAKEN2_DB, BRACKEN_DB, KAIJU_VIRAL_DB).
#
# db_path may point at either an already-extracted database directory or a
# .tar.gz archive of one - taxprofiler accepts both.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"

mkdir -p "$(dirname "$DATABASE_SHEET")"

cat > "$DATABASE_SHEET" <<EOF
tool,db_name,db_params,db_type,db_path
kraken2,kraken2_std,,short,${KRAKEN2_DB}
bracken,bracken_std,;-r ${BRACKEN_READ_LEN},short,${BRACKEN_DB}
kaiju,kaiju_viral,,short,${KAIJU_VIRAL_DB}
EOF

echo "==> Database sheet: $DATABASE_SHEET"
column -s, -t "$DATABASE_SHEET"

for db_path in "$KRAKEN2_DB" "$BRACKEN_DB" "$KAIJU_VIRAL_DB"; do
  if [ ! -e "$db_path" ]; then
    echo "WARNING: database path does not exist: $db_path (edit config/project.env)" >&2
  fi
done
