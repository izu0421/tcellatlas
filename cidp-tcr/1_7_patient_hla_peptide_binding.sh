#!/bin/bash
# NetMHCIIpan 4.2 (4.3 needs a newer glibc than this node) binding predictions of the myelin antigens (P0/MPZ, P2/PMP2, PMP22)
# against the class II alleles of the six OmniScope donors (arcasHLA, dt_out/pbmc/arcashla_pbmc_.genotypes.tsv).
# 1_6 only covered DRB1*01:01, DRB1*13:02 and two DQA1*01:01 pairs, which miss almost every patient allele.
# DQ is predicted as cis heterodimers; DP uses DPA1*01:03 (not typed by arcasHLA). 15-mers.
# Out: dt_out/peptide_mhc_patient/<allele>__<protein>.txt
set -euo pipefail
NET=/rfs/project/rfs-iCNyzSAaucw/yzy21/yy/mhc/netMHCIIpan-4.2/netMHCIIpan
FA=dt/peptide_mhc_nerve/run_files
OUT=dt_out/peptide_mhc_patient
mkdir -p $OUT
ALLELES="DRB1_0301 DRB1_1302 DRB1_1101 DRB1_1501 DRB1_1301 DRB1_1454 DRB1_1601 DRB1_0701 \
HLA-DQA10501-DQB10201 HLA-DQA10102-DQB10603 HLA-DQA10102-DQB10602 HLA-DQA10505-DQB10301 \
HLA-DQA10103-DQB10503 HLA-DQA10104-DQB10603 HLA-DQA10201-DQB10502 HLA-DQA10102-DQB10303 \
HLA-DPA10103-DPB10501 HLA-DPA10103-DPB10401 HLA-DPA10103-DPB10201 HLA-DPA10103-DPB10402 HLA-DPA10103-DPB10301"
for p in MPZ PMP2 PMP22; do
  for a in $ALLELES; do
    o=$OUT/${a}__${p}.txt
    [ -s "$o" ] || $NET -f $FA/$p.fasta -a "$a" -length 15 > "$o"
  done
done
echo done
