
# alpha=5E-07
# agds_dir="/path/to/STAAR/Association/s0_prep/agds_dir.Rdata"
# known_loci="/path/to/STAAR/Summary/s0_prep/Phenotype_known_loci_genome_LD_pruning.Rdata"
# obj_nullmodel="/path/to/STAAR/Association/s1_null/obj_nullmodel.Rdata"
# input_path="/path/to/STAAR/Association/s3_1_gene/"
# gene_centric_results_name="Phenotype_Coding"
# QC_label="annotation/filter"
# geno_missing_imputation="mean"
# variant_type="SNV"
# method_cond="optimal"
# Annotation_dir="annotation/info/FunctionalAnnotation"
# Annotation_name_catalog="/path/to/STAAR/Association/s0_prep/Annotation_name_catalog.Rdata"
# Use_annotation_weights="TRUE"
# 
# Rscript /path/to/STAARpipeline-Tutorial/STAARpipelineSummary_Gene_Centric_Coding.r \
# $alpha $agds_dir $known_loci $obj_nullmodel $input_path $output_path $gene_centric_results_name \
# $QC_label $geno_missing_imputation $variant_type $method_cond $Annotation_dir \
# $Annotation_name_catalog $Use_annotation_weights



##########################################################
# Summarization and visualization of gene-centric 
# coding analysis results using STAARpipelineSummary
# Xihao Li, Zilin Li
# Initiate date: 11/04/2021
# Current date: 03/10/2022
##########################################################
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
## aGDS directory
agds_dir <- get(load(as.character(commandArgs(TRUE)[2])))
## Known loci
known_loci <- get(load(as.character(commandArgs(TRUE)[3])))
## Null model
obj_nullmodel <- get(load(as.character(commandArgs(TRUE)[4])))

## results path
input_path <- as.character(commandArgs(TRUE)[5])
output_path <- as.character(commandArgs(TRUE)[6])
## number of jobs
gene_centric_coding_jobs_num <- 381
## results name
gene_centric_results_name <- as.character(commandArgs(TRUE)[7])

## QC_label
QC_label <- as.character(commandArgs(TRUE)[8])
## geno_missing_imputation
geno_missing_imputation <- as.character(commandArgs(TRUE)[9])
## variant_type
variant_type <- as.character(commandArgs(TRUE)[10])
## method_cond
method_cond <- as.character(commandArgs(TRUE)[11])
## alpha level
alpha <- as.numeric(commandArgs(TRUE)[1])

## Annotation_dir
Annotation_dir <- as.character(commandArgs(TRUE)[12])
## Annotation channel
Annotation_name_catalog <- get(load(as.character(commandArgs(TRUE)[13])))
# Or equivalently
# Annotation_name_catalog <- read.csv("/path_to_the_file/Annotation_name_catalog.csv")
## Use_annotation_weights
Use_annotation_weights <- as.character(commandArgs(TRUE)[14])
## Annotation name
Annotation_name <- c("CADD","LINSIGHT","FATHMM.XF","aPC.EpigeneticActive","aPC.EpigeneticRepressed","aPC.EpigeneticTranscription",
                     "aPC.Conservation","aPC.LocalDiversity","aPC.Mappability","aPC.TF","aPC.Protein")

###########################################################
#           Main Function 
###########################################################
Gene_Centric_Coding_Results_Summary(agds_dir=agds_dir,gene_centric_coding_jobs_num=gene_centric_coding_jobs_num,
                                    input_path=input_path,output_path=output_path,gene_centric_results_name=gene_centric_results_name,
                                    obj_nullmodel=obj_nullmodel,known_loci=known_loci,
                                    method_cond=method_cond,
                                    QC_label=QC_label,geno_missing_imputation=geno_missing_imputation,variant_type=variant_type,
                                    Annotation_dir=Annotation_dir,Annotation_name_catalog=Annotation_name_catalog,
                                    Use_annotation_weights=Use_annotation_weights,Annotation_name=Annotation_name,
                                    alpha=alpha,manhattan_plot=TRUE,QQ_plot=TRUE)

