#!/usr/bin/env bash
# One-time setup for the analysis server - runs entirely in USER SPACE.
# No sudo/root required for anything this script does: Java, Nextflow, and
# all bioinformatics tools are installed via Miniforge (conda) into $HOME.
#
# The one thing this script cannot install without root is a container
# runtime (Apptainer/Singularity/Docker) - those generally need an admin to
# set up (setuid helpers or /etc/subuid-/etc/subgid config). This script
# detects whether one is already available (binary on PATH, or an
# environment module) and tells you what to do if not.
#
# Run as your normal user:
#   bash scripts/00_setup_server.sh
#
# Idempotent: safe to re-run, existing installs are skipped.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"

echo "==> Project directories"
mkdir -p "$RAW_FASTQ_DIR" "$HOST_REMOVED_DIR" "$RESULTS_DIR" "$LOG_DIR" "$INDEX_DIR" \
         "$FIGURES_DIR" "$TAXONOMIES_DIR" "$NXF_SINGULARITY_CACHEDIR"

mkdir -p "$HOME/bin"
if ! grep -q 'HOME/bin' "$HOME/.bashrc" 2>/dev/null; then
  echo 'export PATH="$HOME/bin:$PATH"' >> "$HOME/.bashrc"
fi
export PATH="$HOME/bin:$PATH"

echo "==> Container runtime check (${CONTAINER_PROFILE})"
CONTAINER_FOUND=""
if command -v apptainer >/dev/null 2>&1; then
  CONTAINER_FOUND="apptainer ($(apptainer --version 2>&1))"
elif command -v singularity >/dev/null 2>&1; then
  CONTAINER_FOUND="singularity ($(singularity --version 2>&1))"
elif command -v docker >/dev/null 2>&1 && docker info >/dev/null 2>&1; then
  CONTAINER_FOUND="docker (usable without sudo - you're in the docker group)"
elif command -v module >/dev/null 2>&1 && module avail 2>&1 | grep -qiE 'apptainer|singularity'; then
  echo "An environment module for a container runtime exists on this system."
  module avail 2>&1 | grep -iE 'apptainer|singularity' || true
  cat <<'EOF'

Run `module load <name>` (from the listing above), confirm it works with
`apptainer --version` or `singularity --version`, then add the module load
line to your ~/.bashrc so it's available in every session. Re-run this
script afterwards.
EOF
  exit 1
else
  cat >&2 <<EOF

WARNING: No Apptainer/Singularity/Docker found on this system, and installing
one generally requires root (setuid helpers or /etc/subuid+/etc/subgid
config), which this account does not have.

Next steps - pick whichever applies:
  1. Ask your system/HPC administrator to install Apptainer:
     https://apptainer.org/docs/admin/main/installation.html
  2. Check for a differently-named environment module:
     module avail 2>&1 | grep -i -E 'apptain|singular|container'
  3. Check if Docker is available and you're in the docker group:
     groups   # look for 'docker' in the output
     If so, tell me and I'll switch config/project.env's CONTAINER_PROFILE
     to "docker" so the pipeline uses it instead of Singularity.

Continuing setup for the parts that don't need a container runtime (Java,
Nextflow, conda tools) - nf-core/taxprofiler itself will not run until one
of the above is resolved.
EOF
fi
[ -n "$CONTAINER_FOUND" ] && echo "Found: $CONTAINER_FOUND"

echo "==> Miniforge (conda/mamba) - installs into \$HOME, no root needed"
if ! command -v conda >/dev/null 2>&1 && [ ! -d "$HOME/miniforge3" ]; then
  MF_INSTALLER="/tmp/miniforge3-installer.sh"
  curl -L -o "$MF_INSTALLER" \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
  bash "$MF_INSTALLER" -b -p "$HOME/miniforge3"
  rm -f "$MF_INSTALLER"
  echo 'export PATH="$HOME/miniforge3/bin:$PATH"' >> "$HOME/.bashrc"
fi
export PATH="$HOME/miniforge3/bin:$PATH"

echo "==> vsp-tools conda environment (Java, deacon, fastp, multiqc, seqkit, samtools)"
if ! conda env list | grep -q "^${VSP_CONDA_ENV} "; then
  conda create -y -n "$VSP_CONDA_ENV" -c bioconda -c conda-forge \
    python=3.11 openjdk=17 deacon fastp multiqc seqkit samtools pigz pandas
else
  echo "Conda env '${VSP_CONDA_ENV}' already exists. Skipping (run 'conda env update' to refresh)."
fi

echo "==> Nextflow (installed to \$HOME/bin, no root needed)"
# nf-core/taxprofiler 1.2.6 requires nf-schema>=2.5.1, which needs Nextflow >=25.04.0.
# Nextflow does not auto-update itself, so re-run `nextflow self-update` after a
# pipeline version bump if you hit a "Plugin ... requires Nextflow version" error.
if ! command -v nextflow >/dev/null 2>&1; then
  eval "$(conda shell.bash hook)"
  conda activate "$VSP_CONDA_ENV"   # so `java` is on PATH for the installer
  (cd "$HOME/bin" && curl -s https://get.nextflow.io | bash)
  chmod +x "$HOME/bin/nextflow"
else
  echo "Nextflow already installed: $(nextflow -version 2>&1 | head -n 3)"
  echo "    (run 'nextflow self-update' if this is older than 25.04.0)"
fi

chmod +x "${SCRIPT_DIR}"/*.sh

echo ""
echo "==> User-space setup complete. Next steps:"
if [ -z "$CONTAINER_FOUND" ]; then
  echo "    0. Resolve the container-runtime warning above FIRST - taxprofiler needs one."
fi
echo "    1. source ~/.bashrc   # picks up PATH changes"
echo "    2. Edit config/project.env (KRAKEN2_DB, BRACKEN_DB, KAIJU_VIRAL_DB paths, resource caps)."
echo "    3. bash scripts/01_fetch_deacon_index.sh"
echo "    4. Drop paired-end fastq.gz files into: $RAW_FASTQ_DIR"
echo "    5. bash scripts/run_pipeline.sh"
