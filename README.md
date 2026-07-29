These scripts were used in the analyzes for BCX3.

## Identification and classification of lead (sentinel) variants.

  BCX3_identify_leads_unconditioned_HGB.sh and BCX3_identify_leads_conditioned_HGB.sh

  - Code to identify sentinels in the unconditioned and conditioned association results of HGB.  Replace keyword HGB to run for the other phenotypes.

  BCX3_classify_leads.rb

    for i in BASO EOS HCT HGB LYM MCHC MCH MCV MONO MPV NEU PLT RBC RDW WBC; do ruby BCX3_classify_leads.rb BCX3_$i\_uncond_meta_FE_0411251.all_leads.wCondInfo BCX3_$i\_cond_meta_FE_0411251.all_leads.wUncondInfo <(grep -w $i BCX3.Variants4cond.bed) <(grep -w $i TOPMed_new_loci_20250328.bed) loci_BCX3_$i\_5e9.txt; done
