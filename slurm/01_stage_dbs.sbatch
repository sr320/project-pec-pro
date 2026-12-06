#!/usr/bin/env bash
#SBATCH --job-name=vpec_stage_dbs
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Stage Foldseek target databases (PDB, AFDB50, BFVD, CATH50, ProstT5 weights)
# onto /gpfs/scrubbed and pull exact-match AFDB v4 CIF structures for the
# 594 FHCF-3 ORFs identical to V. pectenicida CAIM 594 (UP000269041).
#
# NOTE: On Tillicum, every job requires >=1 GPU; run this once and reuse DBs
# across all downstream SSWD proteome/host runs.
# =============================================================================
set -euo pipefail

source config/tillicum.env
mkdir -p logs "${FOLDSEEK_DB_DIR}" "${TMP_WORK_DIR}" "${PROJECT_DIR}/results/afdb_pulled"

FS_SIF="${CONTAINER_DIR}/foldseek_gpu.sif"

echo "[1/5] Downloading ProstT5 weights..."
if [[ ! -d "${FOLDSEEK_DB_DIR}/prostt5" ]]; then
  apptainer exec --bind "${SCRATCH_DIR}:${SCRATCH_DIR}" "${FS_SIF}" \
    "${FOLDSEEK_BIN}" databases ProstT5 "${FOLDSEEK_DB_DIR}/prostt5" "${TMP_WORK_DIR}/prostt5"
fi

echo "[2/5] Downloading Foldseek PDB database..."
if [[ ! -f "${FOLDSEEK_DB_DIR}/pdb" ]]; then
  apptainer exec --bind "${SCRATCH_DIR}:${SCRATCH_DIR}" "${FS_SIF}" \
    "${FOLDSEEK_BIN}" databases PDB "${FOLDSEEK_DB_DIR}/pdb" "${TMP_WORK_DIR}/pdb" --threads 8
fi

echo "[3/5] Downloading Foldseek AFDB50 database..."
if [[ ! -f "${FOLDSEEK_DB_DIR}/afdb50" ]]; then
  apptainer exec --bind "${SCRATCH_DIR}:${SCRATCH_DIR}" "${FS_SIF}" \
    "${FOLDSEEK_BIN}" databases Alphafold/UniProt50 "${FOLDSEEK_DB_DIR}/afdb50" "${TMP_WORK_DIR}/afdb50" --threads 8
fi

echo "[4/5] Downloading Foldseek BFVD (viral/prophage) & CATH50 databases..."
if [[ ! -f "${FOLDSEEK_DB_DIR}/bfvd" ]]; then
  apptainer exec --bind "${SCRATCH_DIR}:${SCRATCH_DIR}" "${FS_SIF}" \
    "${FOLDSEEK_BIN}" databases BFVD "${FOLDSEEK_DB_DIR}/bfvd" "${TMP_WORK_DIR}/bfvd" --threads 8 || true
  # The current bfvd.tar.gz unpacks into bfvd_foldseekdb/, which this foldseek's
  # download script does not expect (it dies on a missing bfvd_mapping). Move the
  # complete database into place ourselves.
  BFVD_SRC="${TMP_WORK_DIR}/bfvd/latest/bfvd_foldseekdb"
  if [[ ! -f "${FOLDSEEK_DB_DIR}/bfvd" && -f "${BFVD_SRC}/bfvd.dbtype" ]]; then
    mv "${BFVD_SRC}"/bfvd* "${FOLDSEEK_DB_DIR}/"
  fi
  [[ -f "${FOLDSEEK_DB_DIR}/bfvd.dbtype" ]] || { echo "BFVD database missing" >&2; exit 1; }
fi
if [[ ! -f "${FOLDSEEK_DB_DIR}/cath50" ]]; then
  apptainer exec --bind "${SCRATCH_DIR}:${SCRATCH_DIR}" "${FS_SIF}" \
    "${FOLDSEEK_BIN}" databases CATH50 "${FOLDSEEK_DB_DIR}/cath50" "${TMP_WORK_DIR}/cath50" --threads 8
fi

echo "[4b/5] Building padded copies of the target DBs for GPU search (foldseek --gpu 1)..."
for db_name in pdb afdb50 bfvd cath50; do
  if [[ -f "${FOLDSEEK_DB_DIR}/${db_name}" && ! -f "${FOLDSEEK_DB_DIR}/${db_name}_pad.dbtype" ]]; then
    apptainer exec --bind "${SCRATCH_DIR}:${SCRATCH_DIR}" "${FS_SIF}" \
      "${FOLDSEEK_BIN}" makepaddedseqdb "${FOLDSEEK_DB_DIR}/${db_name}" "${FOLDSEEK_DB_DIR}/${db_name}_pad" --threads 8
  fi
done

echo "[5/5] Pulling exact-match AFDB CIFs for FHCF-3 ORFs matching CAIM 594..."
AFDB_LIST="${PROJECT_DIR}/results/phase0_triage/afdb_exact_uniprot_ids.txt"
OUT_AFDB="${PROJECT_DIR}/results/afdb_pulled"
if [[ -f "${AFDB_LIST}" ]]; then
  awk '{print $1, $2}' "${AFDB_LIST}" | xargs -P 8 -n 2 bash -c '
    prot_id="$1"; uniprot="$2"; out="'"${OUT_AFDB}"'/${prot_id}.cif"
    if [[ ! -s "${out}" ]]; then
      curl -fsSL "https://alphafold.ebi.ac.uk/files/AF-${uniprot}-F1-model_v4.cif" -o "${out}" || true
    fi
  ' _
fi

echo "[done] Database staging & AFDB pull complete."
