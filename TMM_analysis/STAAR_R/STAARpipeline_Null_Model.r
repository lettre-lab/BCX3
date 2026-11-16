
# phenotype="/path/to/STAAR/Association/s0_prep/pheno.tsv"
# sgrm="/path/to/STAAR/Association/s0_prep/sm.Rdata"
# output_path="/path/to/STAAR/Association/s1_null/"
# output_name="obj_nullmodel.Rdata"
# Rlib="/path/to/Rlib"
ID_name="ID"
# Rscript /path/to/STAARpipeline-Tutorial/STAARpipeline_Null_Model.r \
# $phenotype $sgrm $output_path $output_name $Rlib $ID_name

###########################################################
# fit STAAR null model
# Xihao Li, Zilin Li
# Initiate date: 11/04/2021
# Current date: 03/10/2022
###########################################################
rm(list=ls())
gc()

# .libPaths(as.character(commandArgs(TRUE)[5]))

library(gdsfmt)
library(SeqArray)
library(SeqVarTools)
library(STAAR)
library(STAARpipeline)
library(tidyverse)

###########################################################
#           User Input
###########################################################

## Phenotype file
phenotype <- read_tsv(as.character(commandArgs(TRUE)[1]))
## (sparse) GRM file
sgrm <- get(load(as.character(commandArgs(TRUE)[2])))
## file directory for the output file 
output_path <- as.character(commandArgs(TRUE)[3])
## output file name
output_name <- as.character(commandArgs(TRUE)[4])

ID_name <- as.character(commandArgs(TRUE)[5])
# ID_name <- as.character(commandArgs(TRUE)[6])


###########################################################
#           Main Function 
###########################################################

### fit null model
# obj_nullmodel <- fit_nullmodel(Phenotype~sex+PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10+as.factor(study_race),data=phenotype,
#                                kins=sgrm,use_sparse=TRUE,kins_cutoff=0.022,id=ID_name,family=gaussian(link="identity"),verbose=TRUE)
obj_nullmodel <- fit_nullmodel(val_z~age+age2+sex+PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10+as.factor(cohort_name)+as.factor(sequencer_name)+as.factor(BML0SLI1),data=phenotype,
                               kins=sgrm,use_sparse=TRUE,kins_cutoff=0.05,id=ID_name,family=gaussian(link="identity"),verbose=TRUE)

save(obj_nullmodel,file=paste0(output_path,output_name))

