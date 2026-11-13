library(data.table)
fv7 <- fread("/home/jupyter/workspace/vwb-aou-datasets-controlled-v9/v7/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv", sep='\t')
fv9 <- fread("/home/jupyter/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv", sep='\t')
notdiscovery <- fv9[!research_id %in% fv7$research_id]
fwrite(notdiscovery, file = "BCX3notDiscovery_ancestry_preds.tsv", sep="\t")
