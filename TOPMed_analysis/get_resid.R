library(tidyverse)

trait = commandArgs()[4]
short_name = commandArgs()[5]

pheno = read_tsv("pheno_covar.tsv")
pheno = pheno %>% filter(!exclude) %>%
  select(NWDID,study, sex, race, ethnicity, paste0("age_at_",trait), trait) %>%
  mutate(age2 = get(paste0("age_at_",trait))^2)

PC = read_tsv("../PCs.tsv")
reg = inner_join(pheno, PC) %>% drop_na()

fit = lm(get(trait) ~ as.factor(study) + sex + as.factor(race) + as.factor(ethnicity) +  get(paste0("age_at_",trait)) + age2 + pc1 + pc2 + pc3+ pc4 + pc5 + pc6 + pc7+ pc8 + pc9 + pc10 + pc11, data = reg) 
tmp.resid = resid(fit)
resid_invn = qnorm((rank(tmp.resid,na.last="keep")-0.5)/sum(!is.na(tmp.resid)))

out = cbind(reg$NWDID,reg$NWDID,resid_invn) %>% as.data.frame() %>% as_tibble()
colnames(out) = c("FID","IID","resid_invn")
write_tsv(out, paste0(short_name,".txt"))



