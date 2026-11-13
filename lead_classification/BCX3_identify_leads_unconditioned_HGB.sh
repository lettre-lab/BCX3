
# find leads in unconditional results
# extract genome-wide significant variants, compute log10(pvalue), then sort by position in ascending order
zcat BCX3_HGB_uncond_meta_FE_0411251.tbl.gz | head -n 1 | sed 's/MarkerName/CHR\tPOS\tA1\tA2/;s/HetPVal/HetPVal\tLog10Pvalue/' > BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_forward
zcat BCX3_HGB_uncond_meta_FE_0411251.tbl.gz | tail -n +2 | sed 's/:/\t/g' | awk '{if (tolower($13) ~ /e/) {split(tolower($13), a, "e"); b = a[2] + log(a[1])/log(10)} else {b = log($13)/log(10)}; if (b < -7.30103) print $0 "\t" b;}' | sort -k1,1V -k2,2n >> BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_forward

# also sort these genome-wide significant variants in descending order
head -n 1 BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_forward > BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_reverse
cat BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_forward | tail -n +2 | sort -k1,1V -k2,2nr >> BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_reverse

gzip BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_forward
gzip BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_reverse

ml StdEnv/2023 scipy-stack/2024b
python get_lead_forward.py --raw BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_forward.gz --save BCX3_HGB_uncond_meta_FE_0411251.leads_forward --pcol Log10Pvalue --chr CHR --pos POS --a1 A1 --a2 A2 --gwp -7.30103

# run "get lead" algo in reverse order to identify leads missed by the forward run
python get_lead_reverse.py --raw BCX3_HGB_uncond_meta_FE_0411251.tbl.gws_sorted_reverse.gz --save BCX3_HGB_uncond_meta_FE_0411251.leads_reverse --pcol Log10Pvalue --chr CHR --pos POS --a1 A1 --a2 A2 --gwp -7.30103

# take the union of both lists
head -n 1 BCX3_HGB_uncond_meta_FE_0411251.leads_forward > BCX3_HGB_uncond_meta_FE_0411251.all_leads
cat <(tail -n +2 BCX3_HGB_uncond_meta_FE_0411251.leads_forward) <(tail -n +2 BCX3_HGB_uncond_meta_FE_0411251.leads_reverse) | sort -k1,1V -k2,2n | uniq >> BCX3_HGB_uncond_meta_FE_0411251.all_leads

# fetch conditional p-values for these unconditional leads
ruby align_table.rb -a BCX3_HGB_cond_meta_FE_0411251.tbl.gz -b 1 -d 1 -A BCX3_HGB_uncond_meta_FE_0411251.all_leads -B 1 -D 1,2,3,4 -k ':' --intersection2 -o tmp_HGB
head -n 1 tmp_HGB.table1 | sed 's/MarkerName/CHR\tPOS\tA1\tA2/;s/HetPVal/HetPVal\tLog10Pvalue/' > tmp_HGB.table1.formatted
tail -n +2 tmp_HGB.table1 | sed 's/:/\t/g' | awk '{if (tolower($13) ~ /e/) {split(tolower($13), a, "e"); b = a[2] + log(a[1])/log(10)} else {b = log($13)/log(10)}; print $0 "\t" b;}' >> tmp_HGB.table1.formatted
ruby align_table.rb -a BCX3_HGB_uncond_meta_FE_0411251.all_leads -b 1 -d 1,2,3,4 -A tmp_HGB.table1.formatted -B 1 -D 1,2,3,4 -o BCX3_HGB_uncond_meta_FE_0411251.all_leads.wCondInfo

