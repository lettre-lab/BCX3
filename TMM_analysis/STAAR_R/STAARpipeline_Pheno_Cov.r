library(tidyverse)
(Pheno = read_tsv("/path/to/pheno.txt"))

(merged = Pheno %>% 
            select(IID,val_z,BML0SLI1) %>% 
            distinct())
summary(merged)
(cov = read_tsv("/path/to/cov.txt"))
(out = inner_join(merged,cov) %>% 
        filter(age>19) %>% 
        distinct(IID, .keep_all =T)) #46,470
write_tsv(out,"/path/to/pheno_cov.txt")
