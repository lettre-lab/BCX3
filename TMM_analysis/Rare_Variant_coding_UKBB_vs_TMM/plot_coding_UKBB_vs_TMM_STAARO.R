## UKBB vs TMM STAAR-O P (coding aggregates) and replication level by trait
## Input columns: Phenotype, GENE, MASK, TEST, PVALUE, TMM_match_status, TMM_mapped_Category, TMM_nSNV,
##   TMM_primary_P, replication_level
## Output directories must exist: output_MAF0_1per/tables, output_MAF0_1per/figures, tmp/figures_MAF0_1per

## ---- UKBB vs TMM STAAR-O P ----
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(stringr); library(ggplot2); library(scales)})
setwd("/path/to/working_directory")
.libPaths(c("tmp/Rlib", .libPaths()))

d <- read_tsv("/path/to/coding_STAARO_comparison.tsv", col_types = cols(.default="c")) |>
  mutate(UKBB_P = as.numeric(PVALUE), TMM_P = as.numeric(TMM_primary_P))
m <- d |> filter(TMM_match_status == "matched") |>
  mutate(x = -log10(UKBB_P), y = -log10(TMM_P),
         Category = factor(TMM_mapped_Category,
            levels = c("plof","plof_ds","missense","disruptive_missense","synonymous"),
            labels = c("pLoF","pLoF + disruptive missense","Missense","Disruptive missense","Synonymous")))
BONF <- 0.05/nrow(m); UKBB_A <- 1e-8
write_tsv(m |> select(Phenotype, GENE, MASK, TMM_mapped_Category, TMM_nSNV, TEST,
                      UKBB_P, TMM_STAAR_O = TMM_P, neglog10_UKBB_P = x, neglog10_TMM_P = y,
                      replication_level),
          "output_MAF0_1per/tables/coding_UKBB_vs_TMM_STAARO_source_data.tsv")

pow10_lab <- function(name, p) {
  ex <- floor(log10(signif(p, 2))); m <- signif(p, 2) / 10^ex
  m_txt <- if (abs(m - 1) < 1e-9) "1" else format(m, nsmall = 1)
  sprintf('bold("%s (")*bolditalic("P")*bold(" < %s \u00d7 ")*bold("10")^bold("\u2212%d")*bold(")")', name, m_txt, -ex)
}
pal <- c("pLoF"="#1B4F72","pLoF + disruptive missense"="#2E86C1","Missense"="#C0392B",
         "Disruptive missense"="#E67E22","Synonymous"="#7D8A94")
lab <- m |> filter(TMM_P < UKBB_A) |>
  mutate(hj = if_else(x > 60 | GENE == "GP1BB", 1.14, -0.18),
         vj = case_when(GENE == "GMPR" ~ 0.4, TRUE ~ 0.4))
sq <- function(v) v^2
bon_pos <- tibble::tribble(
  ~Phenotype, ~GENE,    ~lx,  ~ly,  ~hj, ~vj,  ~seg,
  "MCH",      "RRM1",   NA,   NA,   0.5, -0.8, FALSE,
  "MCHC",     "CA1",    5.6,  5.40, 1,   0.5,  TRUE,
  "MCV",      "GMPR",   10.0, 6.30, 0.5, 0,    TRUE,
  "PLT",      "GP9",    5.6,  4.50, 1,   0.5,  TRUE,
  "RBC",      "SF3B1",  5.6,  3.15, 1,   0.5,  TRUE,
  "MCHC",     "PIEZO1", 5.6,  2.60, 1,   0.5,  TRUE,
  "MCV",      "RRM1",   20.5, 4.75, 0.5, 0,    TRUE,
  "PLT",      "ITGA2B", NA,   NA,   0.5, 1.7,  FALSE,
  "HGB",      "ACO1",   NA,   NA,   1.14, 0.1, FALSE,
  "HCT",      "ACO1",   NA,   NA,   1.14, 0.9, FALSE)
bon <- m |> filter(TMM_P < BONF, TMM_P >= UKBB_A) |> select(Phenotype, GENE, x, y) |>
  inner_join(bon_pos, by = c("Phenotype", "GENE")) |>
  mutate(lx = if_else(is.na(lx), x, lx), ly = if_else(is.na(ly), y, ly),
         sx = if_else(hj == 1, sq(sqrt(lx) + 0.05), lx), sy = if_else(hj == 1, ly, sq(sqrt(ly) - 0.03)))
stopifnot(nrow(bon) == 10, nrow(bon) == sum(m$TMM_P < BONF & m$TMM_P >= UKBB_A))
cat("### Bonferroni-level labels:", paste(bon$Phenotype, bon$GENE, collapse = ", "), "\n")
brk <- c(0,2,5,10,20,40,80,125)

p2 <- ggplot(m, aes(x, y)) +
  geom_hline(yintercept = -log10(0.05),  linetype = "dotted", colour = "grey35", linewidth = .4) +
  geom_hline(yintercept = -log10(BONF),  linetype = "dashed", colour = "grey20", linewidth = .4) +
  geom_hline(yintercept = -log10(UKBB_A), linetype = "solid",  colour = "#C0392B", linewidth = .4) +
  geom_point(aes(fill = Category, size = as.numeric(TMM_nSNV)), shape = 21, colour = "white", stroke = .35, alpha = .9) +
  geom_text(data = lab, aes(label = GENE, hjust = hj, vjust = vj), family = "Arial",
            fontface = "bold.italic", size = 2.7, colour = "black") +
  geom_segment(data = filter(bon, seg), aes(x = sx, y = sy, xend = x, yend = y), colour = "grey45", linewidth = 0.3) +
  geom_text(data = bon, aes(x = lx, y = ly, label = GENE, hjust = hj, vjust = vj),
            family = "Arial", fontface = "bold.italic", size = 2.5, colour = "black") +
  annotate("text", x = 137, y = -log10(0.05),  label = 'bolditalic("P")*bold(" = 0.05")', parse = TRUE, hjust = 1, vjust = 1.6, size = 2.6, family = "Arial", colour = "grey35") +
  annotate("text", x = 137, y = -log10(BONF),  label = pow10_lab("Bonferroni", BONF), parse = TRUE, hjust = 1, vjust = -0.6, size = 2.6, family = "Arial", colour = "grey20") +
  annotate("text", x = 137, y = -log10(UKBB_A), label = pow10_lab("UKBB significance level", UKBB_A), parse = TRUE, hjust = 1, vjust = -0.6, size = 2.6, family = "Arial", colour = "#C0392B") +
  scale_x_continuous(trans = "sqrt", breaks = brk, limits = c(0, 138), expand = expansion(mult = c(.01,.02))) +
  scale_y_continuous(trans = "sqrt", breaks = local({b <- c(0,1,2,5,10,20,45,80,125); b[b <= max(m$y) * 1.1]}), expand = expansion(mult = c(.02,.08))) +
  scale_fill_manual(values = pal, name = "TMM mask") +
  scale_size_continuous(range = c(1.3, 5.2), name = "Variants in\nTMM aggregate", breaks = c(5,25,50,100)) +
  guides(fill = guide_legend(override.aes = list(size = 3.4), order = 1),
         size = guide_legend(order = 2,
                             override.aes = list(fill = "black", colour = "black", stroke = .35))) +
  labs(x = expression(bold(-log[10]*italic(P)[UKBB])),
       y = expression(bold(-log[10]*italic(P)[TMM]))) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(text = element_text(face="bold", family="Arial"),
        axis.text = element_text(face="bold", colour="black", family="Arial"),
        legend.text = element_text(face="bold", family="Arial"),
        legend.title = element_text(face="bold", family="Arial"),
        legend.key.height = unit(.8,"lines"))

cairo_pdf("output_MAF0_1per/figures/coding_UKBB_vs_TMM_STAARO.pdf", width=7.6, height=5.2, family="Arial"); print(p2); dev.off()
jpeg("output_MAF0_1per/figures/coding_UKBB_vs_TMM_STAARO.jpg", width=7.6, height=5.2, units="in", res=400, quality=95, type="cairo", family="Arial"); print(p2); dev.off()

## ---- Replication level by trait ----
NM   <- nrow(m)
BLAB <- sprintf("Bonferroni (P < 0.05/%d = %s)", NM, format(signif(BONF, 3), scientific = TRUE))
lvl  <- c("UKBB level (P < 1e-8)", BLAB, "Nominal (P < 0.05)", "Not replicated (P >= 0.05)")
f3 <- d |> filter(TMM_match_status == "matched") |>
  mutate(level = case_when(TMM_P < UKBB_A ~ lvl[1], TMM_P < BONF ~ lvl[2], TMM_P < 0.05 ~ lvl[3], TRUE ~ lvl[4]),
         level = factor(level, levels = rev(lvl))) |>
  count(Phenotype, level)
f3 <- bind_rows(f3, f3 |> group_by(level) |> summarise(n = sum(n), .groups = "drop") |>
                      mutate(Phenotype = "ALL")) |>
  group_by(Phenotype) |> mutate(n_matched = sum(n), frac = n/n_matched) |> ungroup()
stopifnot(sum(f3$n[f3$Phenotype == "ALL"]) == NM)
ord <- f3 |> filter(Phenotype != "ALL", level %in% lvl[1:3]) |>
  group_by(Phenotype) |> summarise(r = sum(frac)) |> arrange(r) |> pull(Phenotype)
ord <- c(setdiff(setdiff(unique(f3$Phenotype), "ALL"), ord), ord)
f3 <- f3 |> mutate(Phenotype = factor(Phenotype, levels = c("ALL", ord)))
write_tsv(f3, "output_MAF0_1per/tables/coding_replication_by_trait_source_data.tsv")
nlab <- f3 |> distinct(Phenotype, n_matched)

p3 <- ggplot(f3, aes(frac, Phenotype, fill = level)) +
  geom_col(width = .72) +
  geom_text(data = nlab, aes(x = 1.01, y = Phenotype, label = paste0("n=", n_matched)),
            inherit.aes = FALSE, hjust = 0, size = 2.7, family = "Arial", fontface = "bold") +
  scale_x_continuous(breaks = seq(0, 1, 0.2), labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0,.13))) +
  scale_fill_manual(values = setNames(c("#B71C1C","#E67E22","#5DADE2","#D5DBDB"), lvl),
                    breaks = lvl, name = NULL) +
  labs(x = "Fraction of matched UKBB coding aggregates", y = NULL) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(text = element_text(face="bold", family="Arial"),
        axis.text = element_text(face="bold", colour="black", family="Arial"),
        legend.position = "top", legend.text = element_text(face="bold", family="Arial", size = 8.5),
        legend.key.size = unit(.75,"lines"))

cairo_pdf("output_MAF0_1per/figures/coding_replication_by_trait.pdf", width=7.4, height=4.4, family="Arial"); print(p3); dev.off()
ragg::agg_jpeg("output_MAF0_1per/figures/coding_replication_by_trait.jpg", width=7.4, height=4.4, units="in", res=400, quality=95); print(p3); dev.off()

file.copy(list.files("output_MAF0_1per/figures", full.names=TRUE), "tmp/figures_MAF0_1per/", overwrite=TRUE)
for (f in list.files("output_MAF0_1per/figures", full.names=TRUE))
  cat(sprintf("%-55s size=%d\n", f, file.size(f)))
