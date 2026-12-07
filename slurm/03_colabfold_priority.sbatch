#!/usr/bin/env bash
#SBATCH --job-name=vpec_phase2_colabfold
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 2 (H200 141 GB HBM3): High-accuracy MSA-backed AlphaFold2 folding via
# LocalColabFold for:
#   - Priority set (678 ORFs: hypotheticals, T6SS neighborhoods, giant >1200 aa
#     up to 3,908 aa, and unmatched toxin-keyword ORFs)
#   - Plus any ESMFold structures with mean pLDDT < 75 from Phase 1
#
# Set FOLD_ALL_UNMATCHED=1 before sbatch to fold ALL 2,988 unmatched ORFs with
# uniform AlphaFold2 quality instead of the tiered subset.
# =============================================================================
set -euo pipefail

source config/tillicum.env
mkdir -p logs "${PROJECT_DIR}/results/phase2_colabfold" "${SCRATCH_DIR}/colabfold_cache"

FOLD_ALL_UNMATCHED="${FOLD_ALL_UNMATCHED:-0}"
# AF2 models per protein (3 = full ranking; 1 is ~3x faster). Pass with --export=ALL,CF_NUM_MODELS=1
CF_NUM_MODELS="${CF_NUM_MODELS:-3}"
echo "[Phase 2] ColabFold models per protein: ${CF_NUM_MODELS}"
INPUT_FAA="${PROJECT_DIR}/results/phase2_colabfold/colabfold_input.faa"

if [[ "${FOLD_ALL_UNMATCHED}" == "1" ]]; then
  echo "[Phase 2] Uniform mode: combining all unmatched ORFs (<=1200 + >1200 aa)..."
  cat "${PROJECT_DIR}/results/phase0_triage/unmatched_esmfold_le1200.faa" \
      "${PROJECT_DIR}/results/phase0_triage/giant_gt1200.faa" > "${INPUT_FAA}"
else
  echo "[Phase 2] Tiered mode: merging priority set + ESMFold low-pLDDT rescue set..."
  python3 -c '
from pathlib import Path
seen = set()
out = []
for p in [
    Path("'"${PROJECT_DIR}"'/results/phase0_triage/priority_colabfold.faa"),
    Path("'"${PROJECT_DIR}"'/results/phase1_esmfold/esmfold_low_plddt.faa"),
]:
    if not p.exists():
        continue
    rid, seq = None, []
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            if rid and rid not in seen:
                seen.add(rid); out.append((rid, "".join(seq)))
            rid = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
    if rid and rid not in seen:
        seen.add(rid); out.append((rid, "".join(seq)))
out.sort(key=lambda x: len(x[1]))
with open("'"${INPUT_FAA}"'", "w") as fh:
    for rid, seq in out:
        fh.write(f">{rid}\n{seq}\n")
print(f"[Phase 2] Prepared {len(out)} unique ORFs for LocalColabFold")
'
fi

# H200 (141 GB HBM3) handles up to ~4,000 aa comfortably with unified memory enabled
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export TF_FORCE_UNIFIED_MEMORY=1
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.92

apptainer exec --nv \
  --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
  --env MPLCONFIGDIR="${SCRATCH_DIR}/colabfold_cache" \
  --env XDG_CACHE_HOME="${SCRATCH_DIR}/colabfold_cache" \
  "${CONTAINER_DIR}/localcolabfold.sif" \
  colabfold_batch \
    --num-recycle 3 \
    --num-models "${CF_NUM_MODELS}" \
    --model-type alphafold2_ptm \
    --rank plddt \
    --use-gpu-relax \
    --sort-queries-by length \
    "${INPUT_FAA}" \
    "${PROJECT_DIR}/results/phase2_colabfold/out"

echo "[done] Phase 2 LocalColabFold complete."
