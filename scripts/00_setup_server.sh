#!/usr/bin/env bash
# One-time setup for a Debian/Ubuntu Linux analysis server.
# Installs: Java, Nextflow, Apptainer (Singularity), Miniforge (conda/mamba),
# and a `vsp-tools` conda environment with deacon, fastp, multiqc, seqkit, samtools.
#
# Run with a user that has sudo rights:
#   bash scripts/00_setup_server.sh
#
# Idempotent: safe to re-run, existing installs are skipped.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/project.env"

echo "==> Project directories"
mkdir -p "$RAW_FASTQ_DIR" "$HOST_REMOVED_DIR" "$RESULTS_DIR" "$LOG_DIR" "$INDEX_DIR" \
         "$FIGURES_DIR" "$TAXONOMIES_DIR" "$NXF_SINGULARITY_CACHEDIR"

if ! command -v sudo >/dev/null 2>&1; then
  echo "WARNING: 'sudo' not found. Run the apt/apptainer sections manually as root." >&2
fi

echo "==> apt packages (Java, build tools, curl, git, pigz)"
if command -v apt-get >/dev/null 2>&1; then
  sudo apt-get update -y
  sudo apt-get install -y \
    openjdk-17-jre-headless \
    build-essential \
    curl wget git pigz unzip \
    software-properties-common
else
  echo "Non-Debian system detected. Install Java 17+, curl, git, pigz manually." >&2
fi

echo "==> Apptainer (Singularity)"
if ! command -v apptainer >/dev/null 2>&1 && ! command -v singularity >/dev/null 2>&1; then
  if command -v apt-get >/dev/null 2>&1; then
    sudo add-apt-repository -y ppa:apptainer/ppa
    sudo apt-get update -y
    sudo apt-get install -y apptainer
  else
    echo "Install Apptainer manually: https://apptainer.org/docs/admin/main/installation.html" >&2
  fi
else
  echo "Apptainer/Singularity already installed: $(command -v apptainer || command -v singularity)"
fi

echo "==> Nextflow"
if ! command -v nextflow >/dev/null 2>&1; then
  curl -s https://get.nextflow.io | bash
  sudo mv nextflow /usr/local/bin/
  sudo chmod +x /usr/local/bin/nextflow
else
  echo "Nextflow already installed: $(nextflow -version 2>&1 | head -n 3)"
fi

echo "==> Miniforge (conda/mamba)"
if ! command -v conda >/dev/null 2>&1 && [ ! -d "$HOME/miniforge3" ]; then
  MF_INSTALLER="/tmp/miniforge3-installer.sh"
  curl -L -o "$MF_INSTALLER" \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
  bash "$MF_INSTALLER" -b -p "$HOME/miniforge3"
  rm -f "$MF_INSTALLER"
  echo 'export PATH="$HOME/miniforge3/bin:$PATH"' >> "$HOME/.bashrc"
fi
export PATH="$HOME/miniforge3/bin:$PATH"

echo "==> vsp-tools conda environment (deacon, fastp, multiqc, seqkit, samtools)"
if ! conda env list | grep -q "^${VSP_CONDA_ENV} "; then
  conda create -y -n "$VSP_CONDA_ENV" -c bioconda -c conda-forge \
    python=3.11 deacon fastp multiqc seqkit samtools pandas
else
  echo "Conda env '${VSP_CONDA_ENV}' already exists. Skipping (run 'conda env update' to refresh)."
fi

chmod +x "${SCRIPT_DIR}"/*.sh

echo "==> Setup complete. Next steps:"
echo "    1. Edit config/project.env (KRAKEN2_DB, BRACKEN_DB, KAIJU_VIRAL_DB paths, resource caps)."
echo "    2. bash scripts/01_fetch_deacon_index.sh"
echo "    3. Drop paired-end fastq.gz files into: $RAW_FASTQ_DIR"
echo "    4. bash scripts/run_pipeline.sh"
