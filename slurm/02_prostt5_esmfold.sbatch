#!/usr/bin/env bash
#SBATCH --job-name=vpec_phase1_esmfold
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 1 (1x H200, ~1-2 hrs):
#   1A) ProstT5 3Di structural translation + immediate Foldseek search vs PDB
#       across ALL 3,582 FHCF-3 ORFs.
#   1B) ESMFold 3D prediction on all unmatched FHCF-3 ORFs <= 1,200 aa (2,956 ORFs).
# =============================================================================
set -euo pipefail

source config/tillicum.env
mkdir -p logs "${PROJECT_DIR}/results/phase1_prostt5" "${PROJECT_DIR}/results/phase1_esmfold/pdbs" "${TMP_WORK_DIR}/p1"

ALL_FAA="${PROJECT_DIR}/data/${FHCF3_ACCESSION}_protein.faa"
# ESMFold also folds the 594 ORFs identical to CAIM 594: their AFDB models could not be
# fetched (alphafold.ebi.ac.uk refuses scripted downloads; the Google bucket needs a login).
ESM_FAA="${TMP_WORK_DIR}/p1/esmfold_input.faa"
cat "${PROJECT_DIR}/results/phase0_triage/unmatched_esmfold_le1200.faa" \
    "${PROJECT_DIR}/results/phase0_triage/afdb_exact_caim594.faa" > "${ESM_FAA}"

PROSTT5_TSV="${PROJECT_DIR}/results/phase1_prostt5/prostt5_vs_pdb.tsv"
# Skip 1A when a rerun (e.g. after a time-limit kill) finds its table already written
if [[ ! -s "${PROSTT5_TSV}" ]]; then
  echo "[Phase 1A] ProstT5 3Di conversion + Foldseek GPU search against PDB..."
  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/foldseek_gpu.sif" \
    "${FOLDSEEK_BIN}" createdb "${ALL_FAA}" "${TMP_WORK_DIR}/p1/fhcf3_prostt5_db" \
      --prostt5-model "${FOLDSEEK_DB_DIR}/prostt5" --gpu 1

  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/foldseek_gpu.sif" \
    "${FOLDSEEK_BIN}" search "${TMP_WORK_DIR}/p1/fhcf3_prostt5_db" "${FOLDSEEK_DB_DIR}/pdb_pad" \
      "${TMP_WORK_DIR}/p1/prostt5_vs_pdb" "${TMP_WORK_DIR}/p1/tmp_pdb" \
      --gpu 1 -s 7.5

  apptainer exec \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/foldseek_gpu.sif" \
    "${FOLDSEEK_BIN}" convertalis "${TMP_WORK_DIR}/p1/fhcf3_prostt5_db" "${FOLDSEEK_DB_DIR}/pdb_pad" \
      "${TMP_WORK_DIR}/p1/prostt5_vs_pdb" \
      "${PROJECT_DIR}/results/phase1_prostt5/prostt5_vs_pdb.tsv" \
      --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov,qlen,tlen,theader"
else
  echo "[Phase 1A] ${PROSTT5_TSV} exists, skipping."
fi

echo "[Phase 1B] Running ESMFold on unmatched + exact-CAIM594 ORFs <= ${ESMFOLD_MAX_LEN} aa..."
export HF_HOME="${SCRATCH_DIR}/hf_cache"
mkdir -p "${HF_HOME}"

apptainer exec --nv \
  --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
  "${CONTAINER_DIR}/esmfold.sif" \
  python3 "${PROJECT_DIR}/scripts/run_esmfold_batch.py" \
    --fasta "${ESM_FAA}" \
    --out-dir "${PROJECT_DIR}/results/phase1_esmfold/pdbs" \
    --summary-tsv "${PROJECT_DIR}/results/phase1_esmfold/esmfold_plddt.tsv" \
    --low-plddt-fasta "${PROJECT_DIR}/results/phase1_esmfold/esmfold_low_plddt.faa" \
    --plddt-cutoff "${ESMFOLD_PLDDT_CUTOFF}" \
    --max-len "${ESMFOLD_MAX_LEN}"

echo "[done] Phase 1 complete."
