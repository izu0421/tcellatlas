#!/usr/bin/env python3
import os

# === User Config ===
input_folder = "/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/heming/dt/nuc/bam"   # folder containing BAM files
output_dir = "dt/trust4"                                     # output directory
slurm_dir = "slurm_scripts/trust4/"                               # where to save job scripts
os.makedirs(slurm_dir, exist_ok=True)
os.makedirs(output_dir, exist_ok=True)

# === TRUST4 reference files ===
ref_fasta = "/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr/dt/ref/hg38_bcrtcr.fa"
ref_imgt = "/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr/dt/ref/human_IMGT+C.fa"

# USAGE: for job in slurm_scripts/trust4/trust4_*.sh; do sbatch "$job"; done


# === Slurm template ===
slurm_template = """#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A TEICHLAB-SL2-CPU
#SBATCH --ntasks=8
#SBATCH -t 04:00:00
#SBATCH -J trust4_{sample}
#SBATCH -e log/%x.e%A
#SBATCH -o log/%x.o%A
#SBATCH -D /rfs/project/rfs-iCNyzSAaucw/yzy21/yy/cidp/tcr

. /etc/profile.d/modules.sh
source /home/yzy21/.bashrc
module purge
module load rhel8/default-icl

micromamba activate hla

echo "Running TRUST4 for {bam}"

run-trust4 \\
    -b {bam} \\
    -f {ref_fasta} \\
    --ref {ref_imgt} \\
    --UMI CB \\
    --od {out_dir}/{sample}

echo "Done: {sample}"
"""

# === Generate scripts for each BAM ===
bam_files = [f for f in os.listdir(input_folder) if f.endswith(".bam")]
print(f"Found {len(bam_files)} BAM files in {input_folder}")

for bam in bam_files:
    sample = os.path.splitext(bam)[0]
    sample_output_dir = os.path.join(output_dir, sample)

    # 🚨 Skip if output folder already exists
    if os.path.exists(sample_output_dir):
        print(f"⏩ Skipping {sample} — output already exists.")
        continue

    # Otherwise, generate the job script
    script_content = slurm_template.format(
        sample=sample,
        bam=os.path.join(input_folder, bam),
        ref_fasta=ref_fasta,
        ref_imgt=ref_imgt,
        out_dir=output_dir
    )
    script_path = os.path.join(slurm_dir, f"trust4_{sample}.sh")
    with open(script_path, "w") as f:
        f.write(script_content)

    print(f"✅ Created job for {sample}")