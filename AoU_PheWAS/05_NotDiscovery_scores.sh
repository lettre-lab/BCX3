# list IIDs
tail -n +2 BCX3notDiscovery_ancestry_preds.tsv | cut -f 1 > BCX3notDiscovery_IID

# list PCAs
printf "person_id\tPC1\tPC2\tPC3\tPC4\tPC5\tPC6\tPC7\tPC8\tPC9\tPC10\tPC11\tPC12\tPC13\tPC14\tPC15\tPC16\n" > BCX3notDiscovery_PCA.txt
tail -n +2 BCX3notDiscovery_ancestry_preds.tsv | cut -f 1,4 | sed 's/\[//;s/\]//;s/, /\t/g' >> BCX3notDiscovery_PCA.txt

# compute scores by chromosome
plink2 --pfile ~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.chr1 --keep BCX3notDiscovery_IID --extract pPS_BCX3_Inflammation_weight_chr1 --score pPS_BCX3_Inflammation_weight_chr1 --out BCX3notDiscovery_pPS_Inflammation_chr1
for i in $(seq 2 22) X; do plink2 --pfile ~/workspace/vwb-aou-datasets-controlled-v9/v9/wgs/short_read/snpindel/acaf_threshold/pgen/acaf_threshold.chr$i --keep BCX3notDiscovery_IID --extract pPS_BCX3_Inflammation_weight_chr$i --score pPS_BCX3_Inflammation_weight_chr$i --out BCX3notDiscovery_pPS_Inflammation_chr$i; done

# rename chrX to chr23 (easier to process in loop)
mv BCX3notDiscovery_pPS_Inflammation_chrX.sscore BCX3notDiscovery_pPS_Inflammation_chr23.sscore
mv BCX3notDiscovery_pPS_Inflammation_chr* intermediate_files/
