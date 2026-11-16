
# alpha=5E-08
# jobs_num="/path/to/STAAR/Association/s0_prep/jobs_num.Rdata"
# agds_dir="/path/to/STAAR/Association/s0_prep/agds_dir.Rdata"
# known_loci="/path/to/STAAR/Phenotype/Summary/s0_prep/Phenotype_known_loci_genome_LD_pruning.Rdata"
# obj_nullmodel="/path/to/STAAR/Phenotype/Association/s1_null/obj_nullmodel.Rdata"
# input_path="/path/to/STAAR/Phenotype/Association/s2_individual/"
# output_path="/path/to/STAAR/Phenotype/Summary/s1_indivdual/"
# individual_results_name="Phenotype_individual_analysis"
# QC_label="annotation/filter"
# geno_missing_imputation="mean"
# method_cond="optimal"
# 
# /path/to/conda_env/STAARppl/bin/Rscript \
# /path/to/STAARpipeline-Tutorial/STAARpipelineSummary_Individual_Analysis.r \
# $alpha $jobs_num $agds_dir $known_loci $obj_nullmodel $input_path output_path \
# $individual_results_name $QC_label $geno_missing_imputation $method_cond

###########################################################
# Summarization and visualization of individual analysis
# results using STAARpipelineSummary
# Xihao Li, Zilin Li
# Initiate date: 11/04/2021
# Current date: 03/10/2022
###########################################################
rm(list=ls())
gc()

## load required packages
library(gdsfmt)
library(SeqArray)
library(SeqVarTools)
library(STAAR)
library(STAARpipeline)
library(STAARpipelineSummary)

###########################################################
#           User Input
###########################################################
## Number of jobs for each chromosome
jobs_num <- get(load(as.character(commandArgs(TRUE)[2])))
## aGDS directory
agds_dir <- get(load(as.character(commandArgs(TRUE)[3])))
## Known loci
known_loci <- get(load(as.character(commandArgs(TRUE)[4])))
## Null model
obj_nullmodel <- get(load(as.character(commandArgs(TRUE)[5])))

## results path
input_path <- as.character(commandArgs(TRUE)[6])
output_path <- as.character(commandArgs(TRUE)[7])
## results name
individual_results_name <- as.character(commandArgs(TRUE)[8])

## QC_label
QC_label <- as.character(commandArgs(TRUE)[9])
## geno_missing_imputation
geno_missing_imputation <- as.character(commandArgs(TRUE)[10])
## method_cond
method_cond <- as.character(commandArgs(TRUE)[11])
## alpha level
alpha <- as.numeric(commandArgs(TRUE)[1])

###########################################################
#           Main Function 
###########################################################
Individual_Analysis_Results_Summary(agds_dir=agds_dir,jobs_num=jobs_num,input_path=input_path,output_path=output_path,
                                    individual_results_name=individual_results_name,
                                    obj_nullmodel=obj_nullmodel,known_loci=known_loci,
                                    method_cond=method_cond,
                                    QC_label=QC_label,geno_missing_imputation=geno_missing_imputation,
                                    alpha=alpha,manhattan_plot=TRUE,QQ_plot=TRUE)

