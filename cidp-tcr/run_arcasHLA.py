#!/usr/bin/env python3
import os
import sys
import argparse
import subprocess
from pathlib import Path

def run_arcas_hla(bam_path, outdir, run=False):
    """
    Generate (and optionally run) arcasHLA commands for a BAM file.
    
    Args:
        bam_path (str): Path to input BAM file
        outdir (str): Base output directory
        run (bool): If True, actually run the commands (default: print only)
    example: python run_arcas_hla.py sample.bam /path/to/output --run
    
    """
    bam_path = Path(bam_path).resolve()
    outdir = Path(outdir).resolve()
    sample = bam_path.stem  # filename without extension

    # Directories
    out_extract = outdir / "extract"
    out_hla = outdir / "hla"
    logs = Path("logs")
    for d in [out_extract, out_hla, logs]:
        d.mkdir(parents=True, exist_ok=True)

    # Command strings
    cmd_extract = (
        f"source ~/.bashrc && micromamba run -n hla arcasHLA extract {bam_path} "
        f"-o {out_extract} -t 10 -v --single --temp {logs} "
        f"--log {logs}/{sample}.extract.log"
    )

    cmd_genotype = (
        f"source ~/.bashrc && micromamba run -n hla arcasHLA genotype "
        f"{out_extract}/{sample}.extracted.fq.gz "
        f"--single -g A,B,C,DPB1,DQB1,DQA1,DRB1 "
        f"-o {out_hla} -t 10 -v --temp {logs}"
    )

    print("\n# --- First job ---")
    print(cmd_extract)
    print("\n# --- Second job ---")
    print(cmd_genotype)

    if run:
        print("\n[Running extract job...]")
        subprocess.run(cmd_extract, shell=True, check=True)
        print("\n[Running genotype job...]")
        subprocess.run(cmd_genotype, shell=True, check=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate or run arcasHLA extract/genotype commands for a BAM file"
    )
    parser.add_argument("bam", help="Input BAM file")
    parser.add_argument("outdir", help="Output directory")
    parser.add_argument("--run", action="store_true", help="Actually run commands instead of printing them")
    args = parser.parse_args()

    run_arcas_hla(args.bam, args.outdir, run=args.run)