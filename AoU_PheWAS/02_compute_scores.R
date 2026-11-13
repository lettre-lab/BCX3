library(data.table)

population <- "afr"
path_template <- paste0("/home/jupyter/workspace/my_scripts/intermediate_files/pPS_BCX3_Inflammation_scores_", population, "_chr%d.sscore")
path_output <- paste0("pPS_BCX3_Inflammation_scores_", population, ".txt")
info_list <- list()

for (i in 1:23) {
  chr_key <- paste0("chr", i)
  file_path <- sprintf(path_template, i)
  dt <- fread(file_path, header = TRUE)
  # Rename all columns except the first in-place
  cols_to_rename <- names(dt)[-1]
  setnames(dt, old = cols_to_rename, new = paste0(chr_key, "_", cols_to_rename))
  # Store in list
  info_list[[chr_key]] <- dt
}

merged_dt <- Reduce(function(x, y) { dt_merged <- merge(x, y, by = "#IID", all = TRUE); return(dt_merged) }, info_list)
setnames(merged_dt, old = "#IID", new = "IID")
merged_dt[, SCORE1 := rowSums(
  sapply(1:23, function(chr) get(paste0("chr", chr, "_ALLELE_CT")) * get(paste0("chr", chr, "_SCORE1_AVG")))
)]

# merged_dt$SCOREnorm <- qnorm((rank(merged_dt$SCORE1)-.5)/length(merged_dt$SCORE1))
merged_dt$SCOREscaled <- scale(merged_dt$SCORE1)
hist(merged_dt$SCORE1)
hist(merged_dt$SCOREscaled)

fwrite(merged_dt[, .(IID, SCOREscaled)], file = path_output, sep="\t")
