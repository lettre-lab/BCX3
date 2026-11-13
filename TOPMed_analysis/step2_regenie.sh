#!/bin/bash

#module add gcc/9.1.0
module add regenie/3.1.3

phe=$1 # trait
i=$2 # chr

sbatch -t 18:00:00 -N 1 -n 10 --mem 36gb -J ${phe}_chr${i}_s2 \
       -o ${phe}/${phe}_chr${i}_step2.log --wrap="
       regenie \
        --step 2 \
        --pgen bgen/chr${i} \
        --sample bgen/chr${i}.sample \
        --phenoFile pheno/${phe}_reg_cond_vars_res.txt  \
        --covarFile WGS/${phe}/${phe}_covars.txt \
        --bsize 500 \
        --approx \
        --pThresh 0.01 --threads 10 \
        --pred ${phe}/regenie_null_models/fit_${phe}_genotyped_out_pred.list \
        --out ${phe}/regenie_step2_results/final_${phe}_chr${i}"
