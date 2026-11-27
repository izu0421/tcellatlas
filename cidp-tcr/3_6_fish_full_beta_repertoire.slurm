#!/bin/bash
#SBATCH -D /home/yzy21/yy/cidp/tcr
#SBATCH --account TEICHLAB-SL2-CPU
#SBATCH -p icelake-himem
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 20
#SBATCH --time 12:00:00
#SBATCH -J fish_full_beta
#SBATCH -e logs/%x.e%A
#SBATCH -o logs/%x.o%A

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc

set -euo pipefail

micromamba activate cell2tcr

mkdir -p logs dt_out/full_beta

# Every productive TRB in the raw Omniscope exports (not only paired, motif clonotypes as in 3_0 / 3_5)
# against the nerve / GBS reference, plus the same search on a background of 559 unrelated people.
# 20 cpus (about 130 GB); 16 run tcrdist workers, chunk size is set from the memory (see README, "Memory").
python 3_6_fish_full_beta_repertoire.py --radius 28 --cpus 16

# submit with:
# sbatch 3_6_fish_full_beta_repertoire.slurm
#
# smoke test (a few minutes on one cpu):
# python 3_6_fish_full_beta_repertoire.py --samples SiGr --max-background 20000 --cpus 1 --out-dir /tmp/full_beta_smoke
