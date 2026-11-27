#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A TEICHLAB-SL2-CPU
#SBATCH --ntasks=15
#SBATCH -t 36:00:00
#SBATCH -J 5_2_cellranger_run_tcr_motifs
#SBATCH -e logs/run_tcr_motifs_%x.e%A
#SBATCH -o logs/run_tcr_motifs_%x.o%A
#SBATCH -D /rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc
module purge
module load rhel8/default-icl

micromamba activate cell2tcr

date

# chunk_size: memory ~ cpus x chunk x n_TCRs x ~48 B; 10000 needed ~770 GB on 133k TCRs and swapped for 36 h,
# 500 needs ~40 GB (results do not depend on chunk size)
/usr/bin/time -v python run_tcr_motifs.py \
  --input_csv dt_out/pbmc/tcrdist_input.csv \
  --output_csv dt_out/pbmc/tcrdist_motifs_raw_output.csv \
  --output_pkl dt_out/pbmc/tcrdist_motifs_raw_output.pkl \
  --radius 25 \
  --chunk_size 500 \
  --cpus 12
  
date