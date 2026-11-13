## ============================================================================
## Summary figures, some were rearranged as Figure 1 and Supplementary Figures.
##   overview_manhattan.pdf          locus-collapsed Manhattan, pleiotropy shaded
##   overview_signals_per_trait.pdf  signals per trait, Known vs Novel
##   overview_annotation.pdf         functional annotation, Known vs Novel
##   selection_backtoback_forest.pdf Fst vs aDNA enrichment ORs, per trait
##   ancient_vs_fst_scatter.pdf      aDNA POSTERIOR vs max Fst, per sentinel
##
## Novelty comes from `Updated_Status` in the Aug 6 sentinel list (9,752 Known /
## 412 Novel); the annotation columns ship with that file too, so the separate
## FAVOR annotation table the previous round needed is no longer used.
##
## Palette: the categorical hues are the validated default order (blue, orange,
## aqua, yellow, magenta, green, violet, red) -- the previous Tableau-derived
## set failed the lightness, chroma and normal-vision separation checks. The
## low-contrast slots carry visible percentage labels, as the relief rule
## requires. Significance in the forest is encoded by point fill AND point shape
## (filled = FDR < 0.05, hollow = not), never by colour alone.
## ============================================================================

suppressMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(readr)
})

setwd("Aug2026")

## validated categorical order (see references/palette.md)
CAT <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", yellow = "#eda100",
         magenta = "#e87ba4", green = "#008300", violet = "#4a3aa7", red = "#e34948")
INK_MUTED <- "grey40"
GREY_MARK <- "#8a8a85"

dat <- fread("BCX3_Aug2026_sentinels_selection_Fst_compact.txt", data.table = FALSE)
setnames(dat, "Updated_Status", "Status")

dat <- dat %>%
  mutate(CHR = as.character(CHR),
         chr_num = ifelse(CHR == "X", 23L, suppressWarnings(as.integer(CHR))),
         P = as.numeric(P),
         Status = factor(Status, levels = c("Known", "Novel")))

cat(sprintf("Sentinels: %d rows, %d unique variants, %d traits\n",
            nrow(dat), n_distinct(dat$SNPID), n_distinct(dat$Phenotype)))

clean_gene <- function(x) {
  x <- gsub('"', "", x)
  x <- vapply(strsplit(x, ","), function(v) if (length(v)) v[1] else NA_character_, character(1))
  trimws(sub("\\(.*", "", x))
}

## ══════════════════════════════════════════════════════════════════════════
## locus-collapsed Manhattan (Figure 1d)
## ══════════════════════════════════════════════════════════════════════════
WINDOW <- 1e6
CAP    <- 60

sig <- dat %>% filter(!is.na(chr_num), !is.na(POS), !is.na(P)) %>% arrange(chr_num, POS)

sig <- sig %>%
  group_by(chr_num) %>%
  mutate(new_locus = POS > (lag(as.numeric(cummax(POS)), default = -Inf) + WINDOW),
         locus_id  = cumsum(replace(new_locus, is.na(new_locus), TRUE))) %>%
  ungroup() %>%
  mutate(locus_key = paste(chr_num, locus_id, sep = "_"))

loci <- sig %>%
  group_by(locus_key, chr_num) %>%
  summarise(n_traits    = n_distinct(Phenotype),
            lead_status = Status[which.min(P)],
            minP        = min(P, na.rm = TRUE),
            lead_pos    = POS[which.min(P)],
            lead_gene   = clean_gene(NearbyGenes[which.min(P)]),
            .groups = "drop") %>%
  mutate(neglogP = pmin(-log10(minP), CAP), Status = lead_status)

cat(sprintf("Collapsed %d signals -> %d loci (%.0f kb window); Novel-lead loci: %d\n",
            nrow(sig), nrow(loci), WINDOW / 1e3, sum(loci$Status == "Novel")))

chr_len <- loci %>% group_by(chr_num) %>%
  summarise(chr_max = max(lead_pos), .groups = "drop") %>%
  arrange(chr_num) %>%
  mutate(offset = lag(cumsum(as.numeric(chr_max)), default = 0))

loci <- loci %>% left_join(chr_len, by = "chr_num") %>%
  mutate(xpos = lead_pos + offset) %>%
  arrange(Status)

axis_df <- loci %>% group_by(chr_num) %>%
  summarise(center = mean(range(xpos)), .groups = "drop") %>%
  mutate(lab = ifelse(chr_num == 23, "X", as.character(chr_num)))

pA <- ggplot(loci, aes(x = xpos, y = neglogP)) +
  geom_point(aes(fill = n_traits, shape = Status, size = Status),
             colour = "grey25", stroke = 0.35, alpha = 0.92) +
  scale_fill_gradient(low = "#fcbba1", high = "#67000d", name = "# traits\n(pleiotropy)",
                      breaks = c(1, 5, 10, 15)) +
  scale_shape_manual(values = c(Known = 21, Novel = 24), name = "Status") +
  scale_size_manual(values = c(Known = 1.8, Novel = 3.1), guide = "none") +
  guides(shape = guide_legend(override.aes = list(size = 2.8, fill = "grey70"))) +
  scale_x_continuous(breaks = axis_df$center, labels = axis_df$lab,
                     expand = expansion(mult = 0.01)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Chromosome", y = expression(-log[10](italic(P))),
       title = "BCX3 blood cell trait GWAS loci",
       subtitle = sprintf("%d loci (signals clumped within %.0f kb); triangle = novel-lead locus; shade = pleiotropy; -log10(P) capped at %d",
                          nrow(loci), WINDOW / 1e3, CAP)) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = INK_MUTED, size = 8.5),
        legend.position = "right")

ggsave("overview_manhattan.pdf", pA, width = 13, height = 5)
write_tsv(loci %>% select(locus_key, chr_num, lead_pos, lead_gene, n_traits, Status, minP),
          "overview_manhattan_loci.txt")
message("Saved: overview_manhattan.pdf")

## ══════════════════════════════════════════════════════════════════════════
## signals per trait, Known vs Novel (Figure 1b)
## ══════════════════════════════════════════════════════════════════════════
pal_status <- c(Known = unname(CAT["blue"]), Novel = unname(CAT["red"]))

bar_dat <- dat %>%
  count(Phenotype, Status, .drop = FALSE) %>%
  group_by(Phenotype) %>% mutate(total = sum(n)) %>% ungroup() %>%
  mutate(Phenotype = factor(Phenotype, levels = unique(Phenotype[order(total)])))

## one "Novel | Known" label per bar, placed just past its end
bar_lab <- bar_dat %>%
  group_by(Phenotype, total) %>%
  summarise(lab = sprintf("%d | %d",
                          sum(n[Status == "Novel"]), sum(n[Status == "Known"])),
            .groups = "drop")

pB <- ggplot(bar_dat, aes(x = n, y = Phenotype, fill = Status)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.4) +
  geom_text(data = bar_lab, inherit.aes = FALSE,
            aes(x = total, y = Phenotype, label = lab),
            hjust = -0.12, size = 3, colour = "grey20") +
  scale_fill_manual(values = pal_status, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x = "Number of sentinel signals", y = NULL,
       title = "BCX3 signals per blood cell trait",
       subtitle = "Stacked by discovery status; labels are Novel | Known") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = INK_MUTED),
        panel.grid.major.y = element_blank(),
        legend.position = "top")

ggsave("overview_signals_per_trait.pdf", pB, width = 7, height = 5.5)
write_tsv(bar_dat, "overview_signals_per_trait.txt")
message("Saved: overview_signals_per_trait.pdf")

## ══════════════════════════════════════════════════════════════════════════
## functional annotation, Known vs Novel (Figure 1c)
## ══════════════════════════════════════════════════════════════════════════
collapse_annot <- function(a) {
  a <- ifelse(is.na(a) | a == "NA" | a == "", "other/unknown", a)
  dplyr::case_when(
    a == "exonic"                      ~ "exonic",
    a == "splicing" | grepl("splic", a) ~ "splicing",
    a %in% c("UTR3", "UTR5")           ~ "UTR",
    a %in% c("upstream", "downstream") ~ "up/downstream",
    a == "intronic"                    ~ "intronic",
    grepl("ncRNA", a)                  ~ "ncRNA",
    a == "intergenic"                  ~ "intergenic",
    TRUE                               ~ "other/unknown"
  )
}

annot_levels <- c("exonic", "splicing", "UTR", "up/downstream",
                  "intronic", "ncRNA", "intergenic", "other/unknown")
annot_pal <- setNames(unname(CAT), annot_levels)   # fixed order, never cycled

annot_dat <- dat %>%
  mutate(annot = factor(collapse_annot(VariantAnnotation), levels = annot_levels)) %>%
  count(Status, annot, .drop = FALSE) %>%
  group_by(Status) %>% mutate(pct = n / sum(n) * 100, status_n = sum(n)) %>% ungroup() %>%
  mutate(Status_lab = paste0(Status, "\n(n=", status_n, ")"))

lum <- function(hex) {
  rgb <- col2rgb(hex) / 255
  lin <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  as.numeric(0.2126 * lin[1, ] + 0.7152 * lin[2, ] + 0.0722 * lin[3, ])
}
best_ink <- function(fill) {
  L  <- lum(fill)
  Lw <- lum("#ffffff"); Ld <- lum("#111111")
  ifelse((Lw + 0.05) / (L + 0.05) >= (L + 0.05) / (Ld + 0.05), "#ffffff", "#111111")
}
annot_dat$lab_ink <- best_ink(annot_pal[as.character(annot_dat$annot)])

annot_dat <- annot_dat %>%
  arrange(Status, annot) %>%
  group_by(Status) %>%
  mutate(ypos = sum(pct) - (cumsum(pct) - pct / 2)) %>%
  ungroup()

pC <- ggplot(annot_dat, aes(x = Status_lab, y = pct, fill = annot)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.6) +
  geom_text(aes(y = ypos, label = ifelse(pct >= 4, sprintf("%.0f%%", pct), ""),
                colour = lab_ink),
            size = 3, fontface = "bold", show.legend = FALSE) +
  scale_colour_identity() +
  scale_fill_manual(values = annot_pal, name = "Annotation") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "% of signals",
       title = "Functional annotation of BCX3 signals",
       subtitle = "Known vs Novel (within-group %)") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = INK_MUTED),
        panel.grid.major.x = element_blank())

ggsave("overview_annotation.pdf", pC, width = 5.8, height = 5.5)
write_tsv(annot_dat, "overview_annotation.txt")
message("Saved: overview_annotation.pdf")

## ══════════════════════════════════════════════════════════════════════════
## back-to-back selection forest (Fst | aDNA), per trait (Figure 1e)
## ══════════════════════════════════════════════════════════════════════════
if (file.exists("enrichment_results.txt")) {
  enr <- read_tsv("enrichment_results.txt", show_col_types = FALSE)

  ## A forest needs BOTH statistics from the same arm; draw one per arm that has
  ## them. The two LD forests are the requested with/without buddy-count
  ## correction pair, and the sentinel forest comes along for reference.
  complete_arms <- enr %>%
    filter(scope != "Overall") %>%
    group_by(arm) %>%
    summarise(both = all(c("aDNA_POSTERIOR", "Fst") %in% statistic), .groups = "drop") %>%
    filter(both) %>% pull(arm)

  ARM_SPEC <- list(
    "LD-extended" = list(
      file = "selection_backtoback_forest_LDbuddies_uncorrected.pdf",
      lab  = "LD buddies included, no buddy-count correction — biased, see README"),
    "LD-adjusted" = list(
      file = "selection_backtoback_forest_LDbuddies_corrected.pdf",
      lab  = "LD buddies included, buddy-count corrected (CMH)"),
    "sentinel" = list(
      file = "selection_backtoback_forest_sentinel_only.pdf",
      lab  = "sentinel variants only, no LD buddies")
  )
  cat(sprintf("\nForests drawn for: %s\n", paste(complete_arms, collapse = ", ")))

  OR_CAP <- 30

draw_forest <- function(ARM, ARM_LAB, OUTFILE) {
  wide <- enr %>%
    filter(arm == ARM, scope != "Overall") %>%
    select(statistic, Phenotype = scope, OR, CI_lower, CI_upper, FDR) %>%
    pivot_wider(names_from = statistic,
                values_from = c(OR, CI_lower, CI_upper, FDR)) %>%
    rename(OR_adna = OR_aDNA_POSTERIOR, lo_adna = CI_lower_aDNA_POSTERIOR,
           hi_adna = CI_upper_aDNA_POSTERIOR, FDR_adna = FDR_aDNA_POSTERIOR,
           OR_fst = OR_Fst, lo_fst = CI_lower_Fst,
           hi_fst = CI_upper_Fst, FDR_fst = FDR_Fst) %>%
    mutate(OR_adna_d = pmin(OR_adna, OR_CAP),
           hi_adna_d = pmin(hi_adna, OR_CAP),
           sig_adna  = !is.na(FDR_adna) & FDR_adna < 0.05,
           sig_fst   = !is.na(FDR_fst)  & FDR_fst  < 0.05)

  ord <- wide %>% arrange(OR_adna_d) %>% pull(Phenotype)
  wide <- wide %>% mutate(Phenotype = factor(Phenotype, levels = ord))

  sig_scale  <- scale_colour_manual(values = c("TRUE" = unname(CAT["red"]), "FALSE" = GREY_MARK),
                                    name = NULL, limits = c("FALSE", "TRUE"),
                                    labels = c("TRUE" = "FDR < 0.05", "FALSE" = "FDR ≥ 0.05"),
                                    drop = FALSE)
  shape_scale <- scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                                    limits = c("FALSE", "TRUE"), guide = "none")

  p_left <- ggplot(wide, aes(x = OR_fst, y = Phenotype,
                             colour = as.character(sig_fst), shape = as.character(sig_fst))) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_errorbarh(aes(xmin = lo_fst, xmax = hi_fst), height = 0.28, linewidth = 0.7) +
    geom_point(size = 3) +
    sig_scale + shape_scale +
    labs(x = "Odds ratio (95% CI)", title = "High Fst\n(Fst ≥ 0.2)") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
          axis.title.y = element_blank(), axis.text.y = element_text(size = 10),
          panel.grid.minor = element_blank())

  p_right <- ggplot(wide, aes(x = OR_adna_d, y = Phenotype,
                              colour = as.character(sig_adna), shape = as.character(sig_adna))) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_errorbarh(aes(xmin = lo_adna, xmax = hi_adna_d), height = 0.28, linewidth = 0.7) +
    geom_point(size = 3) +
    sig_scale + shape_scale +
    ## one shared legend: both panels mean the same thing by colour, and their
    ## key glyphs differ (the aDNA panel has no non-significant traits to draw),
    ## so patchwork would otherwise collect two near-identical legends
    guides(colour = "none") +
    labs(x = "Odds ratio (95% CI)", title = "Ancient DNA selection\n(POSTERIOR ≥ 0.99)") +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
          axis.title.y = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), panel.grid.minor = element_blank())

  p_bt <- (p_left | p_right) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = "Two axes of selection across BCX3 blood cell traits",
      subtitle = sprintf("Enrichment vs 10:1 MAF-matched null\n%s", ARM_LAB),
      theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
                    plot.subtitle = element_text(colour = INK_MUTED, hjust = 0.5, size = 9))) &
    theme(legend.position = "bottom")

  ggsave(OUTFILE, p_bt, width = 9.5, height = 5.5, device = cairo_pdf)
  write_tsv(wide, sub("\\.pdf$", "_data.txt", OUTFILE))
  message("Saved: ", OUTFILE)
  invisible(wide)
}

for (a in names(ARM_SPEC)) {
  if (a %in% complete_arms) draw_forest(a, ARM_SPEC[[a]]$lab, ARM_SPEC[[a]]$file)
}
} else {
  message("enrichment_results.txt not found - run 11.enrichment_tests.R first; skipping the forest")
}

## ══════════════════════════════════════════════════════════════════════════
## aDNA selection vs population differentiation, per sentinel (Supp Figure 2)
## ══════════════════════════════════════════════════════════════════════════
plot_dat <- dat %>% filter(!is.na(POSTERIOR), !is.na(max_fst))

p_scatter <- ggplot(plot_dat, aes(x = max_fst, y = POSTERIOR)) +
  geom_point(colour = unname(CAT["blue"]), alpha = 0.35, size = 1.3) +
  labs(title = "Ancient DNA selection vs population differentiation",
       #subtitle = sprintf("%d BCX3 sentinel signals with both statistics", nrow(plot_dat)),
       x = "Max Fst across all measures",
       y = "Posterior probability of selection (ancient DNA)") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = INK_MUTED),
        panel.grid.minor = element_blank())

ggsave("ancient_vs_fst_scatter.pdf", p_scatter, width = 8, height = 6)
message(sprintf("Saved: ancient_vs_fst_scatter.pdf  (n = %d)", nrow(plot_dat)))
