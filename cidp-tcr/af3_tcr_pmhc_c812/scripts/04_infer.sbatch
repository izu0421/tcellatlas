#!/bin/bash
#SBATCH --job-name=af3_infer
#SBATCH --output=logs/af3_infer_%A_%a.log
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1

# Stage 2: inference only (--norun_data_pipeline) for one shard, sequentially on one GPU.
# A complex whose _model.cif exists is skipped, so resubmitting after a timeout is safe.
set -uo pipefail
source "${SLURM_SUBMIT_DIR}/config.sh"
source "${ROOT}/scripts/container.sh"

IN_DIR="${ROOT}/msa"
OUT_DIR="${ROOT}/outputs"
mkdir -p "${OUT_DIR}"
LIST="${ROOT}/job_lists/$(printf 'infer_%03d.txt' "${SLURM_ARRAY_TASK_ID}")"

fail=0
while read -r NAME; do
    [[ -z "${NAME}" ]] && continue
    if [[ -f "${OUT_DIR}/${NAME}/${NAME}_model.cif" || -f "${OUT_DIR}/${NAME}_model.cif" ]]; then
        echo "skip ${NAME}: already done"; continue
    fi
    ok=0
    for attempt in 1 2 3; do
        echo "--- ${NAME} (attempt ${attempt}) $(date -Iseconds) ---"
        if run_container python3 /app/alphafold/run_alphafold.py \
            --json_path="/data/af_input/${NAME}_data.json" \
            --output_dir=/data/af_output \
            --model_dir=/data/weights \
            --norun_data_pipeline; then
            ok=1; echo "OK ${NAME} $(date -Iseconds)"; break
        fi
        echo "!!! ${NAME} failed attempt ${attempt}; retrying in 20s"; sleep 20
    done
    [[ ${ok} -eq 0 ]] && { echo "XXX ${NAME} FAILED"; fail=1; }
done < "${LIST}"
exit ${fail}
