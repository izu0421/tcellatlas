#!/bin/bash
# Paths and SLURM settings for this run. ROOT is this folder.
export ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Plain AlphaFast - the same engine and databases as yy/protein_dna/af3_screen_n100_rho0.6.
# (alphaAIRR, the immune-receptor fork, is faster but less proven, so it is not used here.)
export SIF="/rds/project/rds-C9woKbOCf2Y/yzy21/yy/alphafast/alphafast.sif"
export WEIGHTS_DIR="/home/yzy21/rds/hpc-work/Alphafold3"
export DB_DIR="/rds/project/rds-C9woKbOCf2Y/yzy21/yy/alphafast/alphafastdb"   # mmseqs/ + mmcif_files/
export TEMPLATE_MODE="default"
export MAX_TEMPLATE_DATE="2026-05-01"

export SLURM_ACCOUNT="TEICHLAB-SL2-GPU"    # QoS gpu1, 64 concurrent GPUs - SL3/gpu2 was queued 5 days deep
export SLURM_PARTITION="ampere"
export SLURM_GPU_GRES="gpu:1"
export SLURM_CPU_ACCOUNT="TEICHLAB-SL2-CPU"
export SLURM_CPU_PARTITION="icelake"
export MSA_SHARD_SIZE=40        # complexes per Stage-1 job (MMseqs batches them in one search)
export MSA_THROTTLE=4           # concurrent Stage-1 jobs (MMseqs2-GPU is memory-hungry)
export INFER_SHARD_SIZE=20      # complexes per Stage-2 GPU job, run sequentially
