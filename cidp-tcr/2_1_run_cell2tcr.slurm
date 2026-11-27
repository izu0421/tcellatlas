#!/bin/bash
#SBATCH -D /home/yzy21/yy/cidp/tcr
#SBATCH --account TEICHLAB-SL2-CPU
#SBATCH -p icelake-himem
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 72
#SBATCH --time 36:00:00
#SBATCH -J cell2tcr_fish
#SBATCH -e logs/%x.e%A
#SBATCH -o logs/%x.o%A

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc

set -euo pipefail

micromamba activate cell2tcr

mkdir -p logs dt_out

python 2_1_run_cell2tcr.py

# submit with:
# sbatch 2_1_run_cell2tcr.slurm
