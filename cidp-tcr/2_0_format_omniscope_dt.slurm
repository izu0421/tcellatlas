#!/bin/bash
#SBATCH -D /home/yzy21/yy/cidp/tcr
#SBATCH --account TEICHLAB-SL2-CPU
#SBATCH -p icelake-himem
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 32
#SBATCH --time 24:00:00
#SBATCH -J format_omniscope_dt
#SBATCH -e logs/%x.e%A
#SBATCH -o logs/%x.o%A

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc

set -euo pipefail

micromamba activate cell2tcr

mkdir -p logs dt_out

python 2_0_format_omniscope_dt.py \
    --dt-dir dt \
    --out-dir dt_out

# submit with:
# sbatch 2_0_format_omniscope_dt.slurm
