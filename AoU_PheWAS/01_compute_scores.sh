# make sure weight is set for the reference allele
python qc_weight.py pPS_BCX3_Inflammation_hg38.txt /home/jupyter/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.chr1.pvar extracted_chr1.pvar
for i in $(seq 2 22) X; do python qc_weight.py pPS_BCX3_Inflammation_hg38.txt /home/jupyter/workspace//vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.chr$i.pvar extracted_chr$i.pvar; done

tail -n +2 extracted_chr1.pvar | cut -f 3,4,11 > pPS_BCX3_Inflammation_weight_chr1
for i in $(seq 2 22) X; do tail -n +2 extracted_chr$i.pvar | cut -f 3,4,11 > pPS_BCX3_Inflammation_weight_chr$i; done

# compute scores by chromosome
plink2 --pfile ~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.chr1 --keep IID_afr --extract pPS_BCX3_Inflammation_weight_chr1 --score pPS_BCX3_Inflammation_weight_chr1 --out pPS_BCX3_Inflammation_scores_afr_chr1
for i in $(seq 2 22) X; do plink2 --pfile ~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.chr$i --keep IID_afr --extract pPS_BCX3_Inflammation_weight_chr$i --score pPS_BCX3_Inflammation_weight_chr$i --out pPS_BCX3_Inflammation_scores_afr_chr$i; done

# rename chrX to chr23 (easier to process in loop)
mv pPS_BCX3_Inflammation_scores_afr_chrX.sscore pPS_BCX3_Inflammation_scores_afr_chr23.sscore
mv pPS_BCX3_Inflammation_scores_afr_chr* intermediate_files/
