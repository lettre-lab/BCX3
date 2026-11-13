#!/bin/bash

module add gcc/11.2.0
module add regenie/3.1.3 

phe=$1 

mkdir -p $phe
mkdir -p $phe/regenie_null_models
mkdir -p $phe/regenie_step2_results 

sbatch -t 6:00:00 -N 1 -n 20 --mem 72gb -J ${phe}_step1 \
           -o ${phe}/step1.log --wrap="
                    regenie \
                    --step 1 \
                    --pgen allchr.geno.LDpruned \
                    --phenoFile pheno/${phe}_reg_cond_vars_res.txt \
                    --covarFile WGS/${phe}/${phe}_covars.txt \
                    --extract geno/qc_pass.snplist \
                    --bsize 500 --lowmem \
                    --lowmem-prefix ${phe}/regenie_null_models/${phe}_tmp_rg \
                    --out ${phe}/regenie_null_models/fit_${phe}_genotyped_out"