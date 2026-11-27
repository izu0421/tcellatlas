#!/usr/bin/env python3
import os
from pathlib import Path

# === Configuration ===
input_folder = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr/dt/pbmc")  # folder containing BAMs
# input_folder = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/heming/dt/nuc/bam")  # folder containing BAMs

output_dir = Path("/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr/slurm_scripts/arcashla")  # where sbatch files will go
output_dir.mkdir(parents=True, exist_ok=True)

# out_results = "dt_out/heming"  # output folder for results (used in run_arcas_hla.py)

out_results = "dt_out/pbmc"

current_wd = "/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr"

print("Current working dir exists: " + str(os.path.isdir(current_wd)))

# to run: python 0_1_generate_arcashla_jobs.py

# === SLURM script template ===
template = """#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A TEICHLAB-SL2-CPU
#SBATCH --ntasks=20
#SBATCH -t 08:00:00
#SBATCH -J hla_{sample}
#SBATCH -e logs/{sample}_%x.e%A
#SBATCH -o logs/{sample}_%x.o%A
#SBATCH -D {current_wd}

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc
module purge
module load rhel8/default-icl

micromamba activate hla

python run_arcasHLA.py {bam_path} {outdir} --run
"""

# === Generate one SLURM script per BAM ===
bams = sorted(input_folder.glob("*.bam"))
print(f"Found {len(bams)} BAM files in {input_folder}")

for bam in bams:
    sample_name = bam.stem  # remove .bam
    script_name = output_dir / f"hla_{sample_name}.sh"

    with open(script_name, "w") as f:
        f.write(template.format(sample=sample_name, bam_path=bam, outdir=out_results,current_wd=current_wd))

    os.chmod(script_name, 0o755)  # make executable

print(f"✅ Generated {len(bams)} job scripts in: {output_dir}")
