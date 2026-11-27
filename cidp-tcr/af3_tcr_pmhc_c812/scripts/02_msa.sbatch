#!/bin/bash
#SBATCH --job-name=af3_msa
#SBATCH --output=logs/af3_msa_%A_%a.log
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1

# Stage 1: MSA + template search for one shard of complexes, batched into a single MMseqs
# search. Submitted by submit_all.sh with the partition/account/gres/array from config.sh.
set -uo pipefail
source "${SLURM_SUBMIT_DIR}/config.sh"
source "${ROOT}/scripts/container.sh"

SHARD="$(printf 'shard_%03d' "${SLURM_ARRAY_TASK_ID}")"
IN_DIR="${ROOT}/inputs_msa/${SHARD}"
OUT_DIR="${ROOT}/outputs_msa/${SHARD}"
mkdir -p "${OUT_DIR}"

N_IN=$(ls "${IN_DIR}"/*.json 2>/dev/null | wc -l)
N_DONE=$(find "${OUT_DIR}" -name '*_data.json' 2>/dev/null | wc -l)
echo "=== ${SHARD}: ${N_IN} complexes, ${N_DONE} already have a data.json ==="
if [[ "${N_DONE}" -ge "${N_IN}" && "${N_IN}" -gt 0 ]]; then
    echo "skip ${SHARD}: complete"; exit 0
fi

for attempt in 1 2 3; do
    echo "--- attempt ${attempt} $(date -Iseconds) ---"
    if run_container python3 /app/alphafold/run_data_pipeline.py \
        --input_dir=/data/af_input \
        --output_dir=/data/af_output \
        --mmseqs_db_dir=/data/db/mmseqs \
        --pdb_database_path=/data/db/mmcif_files \
        --gpu_device 0 \
        --batch_size="${N_IN}" \
        --template_mode "${TEMPLATE_MODE}" \
        --max_template_date "${MAX_TEMPLATE_DATE}"; then
        echo "OK ${SHARD} $(date -Iseconds)"; exit 0
    fi
    echo "!!! ${SHARD} failed on attempt ${attempt}; retrying in 60s"
    sleep 60
done
echo "XXX ${SHARD} FAILED"
exit 1
