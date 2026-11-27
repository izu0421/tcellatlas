#!/bin/bash
#SBATCH -D /home/yzy21/yy/cidp/tcr
#SBATCH --account TEICHLAB-SL2-CPU
#SBATCH -p icelake-himem
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 56
#SBATCH --time 12:00:00
#SBATCH -J fish_ots
#SBATCH -e logs/%x.e%A
#SBATCH -o logs/%x.o%A

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc

set -euo pipefail

micromamba activate cell2tcr

mkdir -p logs dt_out

# The notebook version (3_4_tcr2disease_OTS.ipynb) calls fish.run_fish_beta at
# cell level (1.88M query cells x 6.97M reference sequences) and lets
# tcrdist.breadth.get_safe_chunk pick the chunk size from a 1e7 memory target;
# at this scale that returns chunk_size=2, i.e. ~940k chunks, which never
# finishes. This script instead:
#   - queries unique (cdr3_b_aa, v_b_gene) clonotypes, not every cell
#     (1.88M cells collapse to well under 100k unique clonotypes)
#   - dedupes the reference to unique (cdr3_b_aa, v_b_gene, Disease) rows
#   - sets chunk_size from an explicit pairwise-comparison budget instead of
#     tcrdist's default, so query x reference still fits a reasonable chunk count
#   - reads only the 6 columns tcrdist needs from the 391-column/12 GB reference
#     parquet, instead of loading it whole
#
# NOTE: uses --motifs-only to restrict to the ~35k cell2tcr motif clonotypes
# (matches the scope of the nerve/GBS query in 3_0/3_5). Drop that flag to query
# every clonotype in the repertoire instead.
# 56 cpus are requested for their memory (icelake-himem gives ~6.7 GB per cpu); only 24 run
# tcrdist workers, each holding a dense ~12 GB chunk (see BYTES_PER_PAIR in the script).
python 3_3_run_fish_ots.py \
    --query dt_out/combined_omniscope_dt_by_cell_cell2tcr_tcrfish.h5ad \
    --ref dt_out/ots_may2026_reference.parquet \
    --out-dir dt_out \
    --radius 28 \
    --cpus 24 \
    --motifs-only

# submit with:
# sbatch 3_3_run_fish_ots.slurm
#
# smoke-test first on a subsampled reference (a few minutes, interactive node):
# python 3_3_run_fish_ots.py --max-ref 200000 --motifs-only --cpus 8 --out-dir /tmp/ots_smoke
