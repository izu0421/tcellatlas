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
# 2 complexes, not 20: the 812 run's 20-complex shards took 1-2 h, so a 12 h
# request here only blocks backfill. Local to this run's copy of the scripts.
sbatch -A "${SLURM_ACCOUNT}" -p "${SLURM_PARTITION}" --gres="${SLURM_GPU_GRES}" \
       --time=01:00:00 --array="1-${N}" scripts/04_infer.sbatch
