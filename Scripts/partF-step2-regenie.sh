#!/bin/bash

# Requirements: 
# 0-4 - please refer to readme.md
# 5. Must have executed: 
# - partB-merge-files-dx-fuse.sh 
# - partC-step1-qc-filter.sh
# - partD-step1-regenie.sh
# - partE-step2-qc-filter.sh

# How to Run:
# Run this shell script using: 
#   sh partF-step2-regenie.sh 
# on the command line on your own machine

# Inputs:
# Note that you can adjust the output directory by setting the data_file_dir variable
# - /Data/diabetes_wes_200k.phe - from part A (please refer to notebook & slides)
# - /Data/diabetes_results_1.loco.gz - from part D
# - /Data/diabetes_results_pred.list - from part D

# Additional inputs
# for each chromosome, you will run a separate worker
# - /{exome_file_dir}/ukb23155_c1_b0_v1.bed - Chr1 file for 200k release
# - /{exome_file_dir}/ukb23155_c1_b0_v1.bim 
# - /{exome_file_dir}/ukb23155_c1_b0_v1.bam 
# - /Data/WES_c1_snps_qc_pass.snplist - from Part E

# Outputs (for each chromosome):
# - /Data/assoc.c1_diabetes_cc.regenie.gz - regenie results for chromosome 1 
# note that if you have multiple phenotypes, you will have a .regenie.gz for each phenotype
# - /Data/assoc.c1.log  - regenie log for chromosome 1

gen_file_dir="Bulk/Imputation/Imputation from genotype (TOPmed)/"
data_field="21007"
data_file_dir="GWAS_data/"

for chr in {1..22}; do
  run_regenie_cmd="regenie --step 2 --bed WES_c${chr}_snps_qc_pass --out assoc.c${chr}\
    --phenoFile free_dimer.phe --covarFile free_dimer.phe\
    --qt\
    --phenoCol dimer2 --covarCol age_at_assessment_0 --covarCol sex \
    --pred free_dimer_output_pred.list --bsize 200\
    --pThresh 0.05 --minMAC 3 --threads 16 --gz"

  dx run swiss-army-knife -iin="${data_file_dir}/WES_c${chr}_snps_qc_pass.bed" \
   -iin="/${data_file_dir}/WES_c${chr}_snps_qc_pass.bim" \
   -iin="/${data_file_dir}/WES_c${chr}_snps_qc_pass.fam"\
   -iin="/${data_file_dir}/free_dimer.phe" \
   -iin="/${data_file_dir}/free_dimer_output_pred.list" \
   -iin="/${data_file_dir}/free_dimer_output_1.loco" \
   -icmd="${run_regenie_cmd}" --tag="Step2" --instance-type "mem1_ssd1_v2_x16"\
   --destination="${project}:/GWAS_data/" --brief --yes
done