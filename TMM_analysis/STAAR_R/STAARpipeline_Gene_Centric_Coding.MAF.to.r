
# arrayid=${SGE_TASK_ID} or ${SLURM_ARRAY_TASK_ID}
# agds_dir="/path/to/STAAR/Association/s0_prep/agds_dir.Rdata"
# obj_nullmodel="/path/to/STAAR/Association/s1_null/obj_nullmodel.Rdata"
# QC_label="annotation/filter"
# variant_type="SNV"
# geno_missing_imputation="mean"
# Annotation_dir="annotation/info/FunctionalAnnotation"
# Annotation_name_catalog="/path/to/STAAR/Association/s0_prep/Annotation_name_catalog.Rdata"
# Use_annotation_weights="TRUE"
# output_path="/path/to/STAAR/Association/s3_1_gene/"
# output_file_name="Phenotype_Coding"
# Rlib="/path/to/Rlib"
# 
# Rscript /path/to/STAARpipeline-Tutorial/STAARpipeline_Gene_Centric_Coding.r \
# $arrayid $agds_dir $obj_nullmodel $QC_label $variant_type $geno_missing_imputation \
# $Annotation_dir $Annotation_name_catalog $Use_annotation_weights $output_path $output_file_name $Rlib

#####################################################################
# Gene-centric analysis for coding rare variants using STAARpipeline
# Xihao Li, Zilin Li
# Initiate date: 11/04/2021
# Current date: 03/10/2022
#####################################################################
rm(list=ls())
gc()

## load required packages
# .libPaths(as.character(commandArgs(TRUE)[12]))


library(gdsfmt)
library(SeqArray)
library(SeqVarTools)
library(STAAR)
library(STAARpipeline)

###########################################################
#           User Input
###########################################################
## aGDS directory
agds_dir <- get(load(as.character(commandArgs(TRUE)[2])))
## Null model
obj_nullmodel <- get(load(as.character(commandArgs(TRUE)[3])))

## QC_label
QC_label <- as.character(commandArgs(TRUE)[4])
## variant_type
variant_type <- as.character(commandArgs(TRUE)[5])
## geno_missing_imputation
geno_missing_imputation <- as.character(commandArgs(TRUE)[6])

## Annotation_dir
Annotation_dir <- as.character(commandArgs(TRUE)[7])
## Annotation channel
Annotation_name_catalog <- get(load(as.character(commandArgs(TRUE)[8])))
# Or equivalently
# Annotation_name_catalog <- read.csv("/path_to_the_file/Annotation_name_catalog.csv")
## Use_annotation_weights
Use_annotation_weights <- as.character(commandArgs(TRUE)[9])
## Annotation name
Annotation_name <- c("CADD","LINSIGHT","FATHMM.XF","aPC.EpigeneticActive","aPC.EpigeneticRepressed","aPC.EpigeneticTranscription",
                     "aPC.Conservation","aPC.LocalDiversity","aPC.Mappability","aPC.TF","aPC.Protein")

## output path
output_path <- as.character(commandArgs(TRUE)[10])
## output file name
output_file_name <- as.character(commandArgs(TRUE)[11])
## input array id from batch file (Harvard FAS RC cluster)
arrayid <- as.numeric(commandArgs(TRUE)[1])


MAF_max <- as.numeric(commandArgs(TRUE)[12])

###########################################################
#           Main Function 
###########################################################
## gene number in job
gene_num_in_array <- 50 
group.num.allchr <- ceiling(table(genes_info[,2])/gene_num_in_array)
sum(group.num.allchr)

chr <- which.max(arrayid <= cumsum(group.num.allchr))
group.num <- group.num.allchr[chr]

if (chr == 1){
   groupid <- arrayid
}else{
   groupid <- arrayid - cumsum(group.num.allchr)[chr-1]
}

genes_info_chr <- genes_info[genes_info[,2]==chr,]
sub_seq_num <- dim(genes_info_chr)[1]

if(groupid < group.num)
{ 
	sub_seq_id <- ((groupid - 1)*gene_num_in_array + 1):(groupid*gene_num_in_array)
}else
{
	sub_seq_id <- ((groupid - 1)*gene_num_in_array + 1):sub_seq_num
}	

### exclude large genes
if(arrayid==57)
{
	sub_seq_id <- setdiff(sub_seq_id,840)
}

if(arrayid==112)
{
	sub_seq_id <- setdiff(sub_seq_id,c(543,544))
}

if(arrayid==113)
{
	sub_seq_id <- setdiff(sub_seq_id,c(575,576,577,578,579,580))
}

### gds file
gds.path <- agds_dir[chr]
genofile <- seqOpen(gds.path)

genes <- genes_info

results_coding <- c()

for(kk in sub_seq_id)
{
	print(kk)
	gene_name <- genes_info_chr[kk,1]
	results <- Gene_Centric_Coding(chr=chr,gene_name=gene_name,genofile=genofile,obj_nullmodel=obj_nullmodel,
	                               rare_maf_cutoff=MAF_max,rv_num_cutoff=2,
	                               QC_label=QC_label,variant_type=variant_type,geno_missing_imputation=geno_missing_imputation,
	                               Annotation_dir=Annotation_dir,Annotation_name_catalog=Annotation_name_catalog,
	                               Use_annotation_weights=Use_annotation_weights,Annotation_name=Annotation_name)
	
	results_coding <- append(results_coding,results)
}

save(results_coding,file=paste0(output_path,output_file_name,"_",arrayid,".Rdata"))

seqClose(genofile)

