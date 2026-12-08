#!/usr/bin/env bash
#SBATCH --job-name=vpec_phase34_foldseek
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 3 & 4 (1x H200, ~1 hr):
#   3A) Unify best 3D structure per FHCF-3 ORF (ColabFold rank_001 > ESMFold > AFDB)
#   3B) Segment every structure into individual structural domains with Merizo
#       (critical for multi-domain MARTX/RTX toxins & fused T6SS effectors!)
#   4)  Run GPU-accelerated Foldseek (--gpu 1) for BOTH full-length chains AND
#       segmented domains against PDB, AFDB50, BFVD (phage/viral), and CATH50.
# =============================================================================
set -euo pipefail

source config/tillicum.env
mkdir -p logs \
  "${PROJECT_DIR}/results/unified_structures" \
  "${PROJECT_DIR}/results/phase3_domains" \
  "${PROJECT_DIR}/results/phase4_foldseek" \
  "${TMP_WORK_DIR}/p4"

echo "[Phase 3A] Collecting best structure per ORF (ColabFold > ESMFold > AFDB)..."
UNIFIED="${PROJECT_DIR}/results/unified_structures"
# 1. AFDB pulled CIFs
if [[ -d "${PROJECT_DIR}/results/afdb_pulled" ]]; then
  cp -n "${PROJECT_DIR}/results/afdb_pulled/"*.cif "${UNIFIED}/" 2>/dev/null || true
fi
# 2. ESMFold PDBs (override AFDB if present)
if [[ -d "${PROJECT_DIR}/results/phase1_esmfold/pdbs" ]]; then
  cp -f "${PROJECT_DIR}/results/phase1_esmfold/pdbs/"*.pdb "${UNIFIED}/" 2>/dev/null || true
fi
# 3. ColabFold rank_001 PDBs (highest priority; rename to <protein_id>.pdb)
CF_OUT="${PROJECT_DIR}/results/phase2_colabfold/out"
if [[ -d "${CF_OUT}" ]]; then
  for f in "${CF_OUT}"/*_unrelaxed_rank_001_*.pdb "${CF_OUT}"/*_relaxed_rank_001_*.pdb; do
    [[ -e "$f" ]] || continue
    base="$(basename "$f")"
    prot_id="${base%%_unrelaxed_rank_001_*}"
    prot_id="${prot_id%%_relaxed_rank_001_*}"
    cp -f "$f" "${UNIFIED}/${prot_id}.pdb"
    rm -f "${UNIFIED}/${prot_id}.cif"
  done
fi
echo "[Phase 3A] Total unified structures: $(ls -1 "${UNIFIED}" | wc -l)"

D3="${PROJECT_DIR}/results/phase3_domains"
# A rerun (e.g. after a time-limit kill) keeps the domains already made
if [[ -d "${D3}/pdbs" && $(ls -1 "${D3}/pdbs" 2>/dev/null | wc -l) -gt 0 ]]; then
  echo "[Phase 3B] Domains already in ${D3}/pdbs, skipping Merizo."
else
  echo "[Phase 3B] Segmenting structural domains with Merizo on H200..."
  # Merizo has no -o option and --output_headers repeats the header per input, so write
  # the header once and append Merizo's stdout.
  printf "input\tnres\tnres_dom\tnres_ndr\tndom\tpIoU\truntime\tresult\n" \
    > "${PROJECT_DIR}/results/phase3_domains/merizo_domains.tsv"
  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/merizo.sif" \
    python3 /opt/merizo/predict.py \
      -d cuda \
      -i "${UNIFIED}"/*.pdb \
      --save_domains \
      >> "${PROJECT_DIR}/results/phase3_domains/merizo_domains.tsv"

  # Merizo writes <id>_merizo_v2_NN.dom_pdb (one per domain), <id>_merizo_v2.pdb2 (full model
  # with domain ids) and <id>_merizo_v2.domains next to its inputs. Move all of it out of
  # ${UNIFIED} so the full-length Foldseek search below sees only the original models.
  mkdir -p "${D3}/pdbs" "${D3}/merizo_files"
  for f in "${UNIFIED}"/*_merizo_v2_*.dom_pdb; do
    [[ -e "${f}" ]] || continue
    b=$(basename "${f}" .dom_pdb)
    mv "${f}" "${D3}/pdbs/${b/_merizo_v2_/_dom_}.pdb"
  done
  find "${UNIFIED}" -maxdepth 1 -name "*_merizo_v2*" -exec mv -t "${D3}/merizo_files/" {} +
fi
echo "[Phase 3B] Total domain PDBs: $(ls -1 "${PROJECT_DIR}/results/phase3_domains/pdbs" | wc -l)"
# Merizo reports bad arguments on stdout and exits 0, so check that it produced domains
if [[ $(ls -1 "${D3}/pdbs" | wc -l) -eq 0 ]]; then
  echo "[Phase 3B] Merizo produced no domains:" >&2
  tail -n 3 "${D3}/merizo_domains.tsv" >&2
  exit 1
fi

echo "[Phase 4] Running GPU-accelerated Foldseek searches..."
FMT="query,target,fident,alnlen,evalue,bits,alntmscore,qtmscore,ttmscore,lddt,prob,qcov,tcov,qlen,tlen,theader"

run_foldseek_suite () {
  local query_dir="$1"
  local prefix="$2"
  for db_name in pdb afdb50 bfvd cath50; do
    # GPU search needs the padded copy built by 01_stage_dbs.sbatch
    local db_path="${FOLDSEEK_DB_DIR}/${db_name}_pad"
    if [[ ! -f "${db_path}.dbtype" ]]; then
      echo "[warn] Missing DB ${db_path}, skipping."
      continue
    fi
    local out_tsv="${PROJECT_DIR}/results/phase4_foldseek/${prefix}_vs_${db_name}.tsv"
    # easy-search writes the table only at the end, so an existing one is complete
    if [[ -s "${out_tsv}" ]]; then
      echo "  -> ${prefix} vs ${db_name} already done, skipping."
      continue
    fi
    echo "  -> Searching ${prefix} vs ${db_name}..."
    apptainer exec --nv \
      --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
      "${CONTAINER_DIR}/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" easy-search \
        "${query_dir}" \
        "${db_path}" \
        "${PROJECT_DIR}/results/phase4_foldseek/${prefix}_vs_${db_name}.tsv" \
        "${TMP_WORK_DIR}/p4/${prefix}_${db_name}" \
        --gpu 1 \
        -s 7.5 \
        --alignment-type 2 \
        --max-seqs 100 \
        --format-output "${FMT}"
  done
}

run_foldseek_suite "${UNIFIED}" "fulllength"
if [[ $(ls -1 "${PROJECT_DIR}/results/phase3_domains/pdbs" | wc -l) -gt 0 ]]; then
  run_foldseek_suite "${PROJECT_DIR}/results/phase3_domains/pdbs" "domains"
fi

echo "[Phase 5] Ranking candidate toxins & effectors..."
python3 "${PROJECT_DIR}/scripts/05_rank_virulence_candidates.py" \
  --triage-tsv "${PROJECT_DIR}/results/phase0_triage/fhcf3_triage_table.tsv" \
  --foldseek-dir "${PROJECT_DIR}/results/phase4_foldseek" \
  --out-dir "${PROJECT_DIR}/results/phase5_virulence"

echo "[done] Phases 3-5 complete."
