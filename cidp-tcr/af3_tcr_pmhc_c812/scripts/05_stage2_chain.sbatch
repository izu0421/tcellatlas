#!/bin/bash
#SBATCH --job-name=af3_stage2
#SBATCH --output=logs/af3_stage2_%j.log
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# Stage 2 cannot be sized until Stage 1 has produced the data.json files, so this small
# dependent job flattens them, splits the inference shards, and submits the Stage-2 array.
# 03_collect_msa.py exits non-zero if any complex is missing its MSA, which stops the
# inference array from being submitted against an incomplete set.
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/config.sh"
cd "${ROOT}"
python3 scripts/03_collect_msa.py
N=$(cat n_infer_shards.txt)
sbatch -A "${SLURM_ACCOUNT}" -p "${SLURM_PARTITION}" --gres="${SLURM_GPU_GRES}" \
       --array="1-${N}" scripts/04_infer.sbatch
