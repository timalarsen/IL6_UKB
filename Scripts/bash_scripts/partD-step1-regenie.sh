#!/bin/sh

# Requirements: 
# 0-4 - please refer to readme.md
# 5. Must have executed: 
# - partB-merge-files-dx-fuse.sh 
# - partC-step1-qc-filter.sh

# How to Run:
# Run this shell script using: 
#   sh partD-step1-qc-regenie.sh 
# on the command line on your own machine

# Inputs:
# Note that you can adjust the output directory by setting the data_file_dir variable
# - /GWAS_data/diabetes_wes_200k.phe - from part A (please refer to notebook & slides)
# - /GWAS_data/WES_array_snps_qc_pass.snplist - from part C
# - /GWAS_data/ukb22418_c1_22_merged.bed - from part B
# - /GWAS_data/ukb22418_c1_22_merged.bed - from part B
# - /GWAS_data/ukb22418_c1_22_merged.bed - from part B

# Outputs:
# - /GWAS_data/diabetes_results_1.loco.gz - Leave One Chromosome Out results (used in part F)
# - /GWAS_data/diabetes_results_pred.list - List of files generated this step (used in part F)
# - /GWAS_data/diabetes_results.log


#output directory - this should also be where the files in 02-step1-qc-filter.sh end up
data_file_dir="/GWAS_data/"

run_regenie_step1="regenie --step 1\
 --lowmem --out free_dimer_results --bed ukb22418_c1_22_v2_merged\
 --phenoFile free_dimer.phe --covarFile free_dimer.phe\
 --extract WES_array_snps_qc_pass.snplist --phenoCol dimer2\
 --covarCol age_at_assessment_0 --covarCol sex\
 --bsize 1000 --bt --loocv --gz --threads 16"

dx run swiss-army-knife -iin="${data_file_dir}/ukb22418_c1_22_v2_merged.bed" \
   -iin="${data_file_dir}/ukb22418_c1_22_v2_merged.bim" \
   -iin="${data_file_dir}/ukb22418_c1_22_v2_merged.fam"\
   -iin="${data_file_dir}/free_dimer.phe" \
   -icmd="${run_regenie_step1}" --tag="Step1" --instance-type "mem1_ssd1_v2_x16"\
   --destination="${project}:/GWAS_data/" --brief --yes
