#!/bin/bash
# Stage 1 (MSA array) -> Stage 2 (inference array), the second depending on the first.
set -euo pipefail
cd "$(dirname "$0")"
source ./config.sh
mkdir -p logs

python3 scripts/01_make_shards.py
N_MSA=$(cat n_msa_shards.txt)

MSA_ID=$(sbatch --parsable \
    -A "${SLURM_ACCOUNT}" -p "${SLURM_PARTITION}" --gres="${SLURM_GPU_GRES}" \
    --array="1-${N_MSA}%${MSA_THROTTLE}" scripts/02_msa.sbatch)
echo "Stage 1 (MSA): job ${MSA_ID}, ${N_MSA} shards"

sbatch --parsable -A "${SLURM_CPU_ACCOUNT}" -p "${SLURM_CPU_PARTITION}" \
    --dependency="afterok:${MSA_ID}" scripts/05_stage2_chain.sbatch
echo "Stage 2 will be submitted automatically once Stage 1 finishes."
