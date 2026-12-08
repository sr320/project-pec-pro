#!/usr/bin/env bash
# =============================================================================
# Build / pull Apptainer (.sif) containers for UW Hyak Tillicum (H200 GPUs).
# IMPORTANT: Builds in local /tmp to avoid GPFS metadata locks & /gpfs/home quota.
# Run inside an interactive Tillicum/Klone node or build node with apptainer.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/tillicum.env"

mkdir -p "${CONTAINER_DIR}"
export APPTAINER_CACHEDIR="/tmp/${USER}/apptainer_cache"
export APPTAINER_TMPDIR="/tmp/${USER}/apptainer_tmp"
mkdir -p "${APPTAINER_CACHEDIR}" "${APPTAINER_TMPDIR}"

echo "[1/4] Pulling LocalColabFold container..."
if [[ ! -f "${CONTAINER_DIR}/localcolabfold.sif" ]]; then
  apptainer pull "${APPTAINER_TMPDIR}/localcolabfold.sif" \
    docker://ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2
  mv "${APPTAINER_TMPDIR}/localcolabfold.sif" "${CONTAINER_DIR}/localcolabfold.sif"
fi

echo "[2/4] Pulling Foldseek GPU container..."
if [[ ! -f "${CONTAINER_DIR}/foldseek_gpu.sif" ]]; then
  apptainer pull "${APPTAINER_TMPDIR}/foldseek_gpu.sif" \
    docker://ghcr.io/steineggerlab/foldseek:master-cuda12
  mv "${APPTAINER_TMPDIR}/foldseek_gpu.sif" "${CONTAINER_DIR}/foldseek_gpu.sif"
fi

echo "[3/4] Building ESMFold + PyTorch CUDA container..."
if [[ ! -f "${CONTAINER_DIR}/esmfold.sif" ]]; then
  cat << 'EOF' > "${APPTAINER_TMPDIR}/esmfold.def"
Bootstrap: docker
From: nvcr.io/nvidia/pytorch:24.07-py3

%post
    pip install --no-cache-dir \
        "transformers>=4.44,<4.50" \
        "accelerate>=0.33" \
        "biopython>=1.83" \
        "biotite>=0.41" \
        "scipy" \
        "pandas"
EOF
  apptainer build --fakeroot "${APPTAINER_TMPDIR}/esmfold.sif" "${APPTAINER_TMPDIR}/esmfold.def"
  mv "${APPTAINER_TMPDIR}/esmfold.sif" "${CONTAINER_DIR}/esmfold.sif"
fi

echo "[4/4] Building Merizo domain segmentation container..."
if [[ ! -f "${CONTAINER_DIR}/merizo.sif" ]]; then
  cat << 'EOF' > "${APPTAINER_TMPDIR}/merizo.def"
Bootstrap: docker
From: nvcr.io/nvidia/pytorch:24.07-py3

%post
    apt-get update && apt-get install -y --no-install-recommends git && rm -rf /var/lib/apt/lists/*
    git clone --depth 1 https://github.com/psipred/merizo.git /opt/merizo
    pip install --no-cache-dir biopython einops natsort matplotlib
    # Merizo imports rotary_embedding_torch (in its requirements.txt); --no-deps keeps the
    # base image's CUDA PyTorch instead of letting pip pull another torch
    pip install --no-cache-dir --no-deps rotary_embedding_torch
    python3 -c "import rotary_embedding_torch, einops, natsort, matplotlib"
EOF
  apptainer build --fakeroot "${APPTAINER_TMPDIR}/merizo.sif" "${APPTAINER_TMPDIR}/merizo.def"
  mv "${APPTAINER_TMPDIR}/merizo.sif" "${CONTAINER_DIR}/merizo.sif"
fi

echo "[done] All containers ready in ${CONTAINER_DIR}"
rm -rf "${APPTAINER_TMPDIR}"
