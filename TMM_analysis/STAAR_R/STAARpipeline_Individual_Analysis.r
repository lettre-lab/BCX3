
# arrayid=1
# jobs_num="/path/to/STAAR/Association/s0_prep/jobs_num.Rdata"
# agds_dir="/path/to/STAAR/Association/s0_prep/agds_dir.Rdata"
# obj_nullmodel="/path/to/STAAR/Association/s1_null/obj_nullmodel.Rdata"
# QC_label="annotation/filter"
# variant_type="variant"
# geno_missing_imputation="mean"
# output_path="/path/to/STAAR/Association/s2_individual/"
# output_file_name="Phenotype_results_individual_analysis"
# Rlib="/path/to/Rlib"
# 
# Rscript /path/to/STAARpipeline-Tutorial/STAARpipelineSummary_Individual_Analysis.r \
# $arrayid $jobs_num $agds_dir $obj_nullmodel $QC_label $variant_type \
# $geno_missing_imputation $output_path $output_file_name $Rlib

###########################################################
# Individual Analysis using STAARpipeline
# Xihao Li, Zilin Li
# Initiate date: 11/04/2021
# Current date: 03/10/2022
###########################################################
rm(list=ls())
gc()

## load required packages
#.libPaths(as.character(commandArgs(TRUE)[10]))

library(gdsfmt)
library(SeqArray)
library(SeqVarTools)
library(STAAR)
library(STAARpipeline)

###########################################################
#           User Input
###########################################################
## Number of jobs for each chromosome
jobs_num <- get(load(as.character(commandArgs(TRUE)[2])))
## aGDS directory
agds_dir <- get(load(as.character(commandArgs(TRUE)[3])))
## Null model
obj_nullmodel <- get(load(as.character(commandArgs(TRUE)[4])))

## QC_label
QC_label <- as.character(commandArgs(TRUE)[5])
## variant_type
variant_type <- as.character(commandArgs(TRUE)[6])
## geno_missing_imputation
geno_missing_imputation <- as.character(commandArgs(TRUE)[7])

## output path
output_path <- as.character(commandArgs(TRUE)[8])
## output file name
output_file_name <- as.character(commandArgs(TRUE)[9])
## input array id from batch file (Harvard FAS RC cluster)
arrayid <- as.numeric(commandArgs(TRUE)[1])


###########################################################
#           Main Function 
###########################################################
chr <- which.max(arrayid <= cumsum(jobs_num$individual_analysis_num))
group.num <- jobs_num$individual_analysis_num[chr]

if (chr == 1){
   groupid <- arrayid
}else{
   groupid <- arrayid - cumsum(jobs_num$individual_analysis_num)[chr-1]
}

### gds file
gds.path <- agds_dir[chr]
genofile <- seqOpen(gds.path)

start_loc <- (groupid-1)*10e6 + jobs_num$start_loc[chr]
end_loc <- start_loc + 10e6 - 1
end_loc <- min(end_loc,jobs_num$end_loc[chr])

a <- Sys.time()
results_individual_analysis <- c()
if(start_loc < end_loc)
{
	results_individual_analysis <- Individual_Analysis(chr=chr,start_loc=start_loc,end_loc=end_loc,genofile=genofile,obj_nullmodel=obj_nullmodel,
	                                                   QC_label=QC_label,variant_type=variant_type,geno_missing_imputation=geno_missing_imputation)
}
b <- Sys.time()
b - a

save(results_individual_analysis,file=paste0(output_path,output_file_name,"_",arrayid,".Rdata"))

seqClose(genofile)

