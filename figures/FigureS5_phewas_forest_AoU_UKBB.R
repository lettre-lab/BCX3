# =============================================================================
# PheWAS forest plots (AoU ancestries + UKBB) per bNMF cluster
#
# Disease selection (per cluster x phecode):
#   * EUR nominal p < 0.05, AND
#   * OR direction consistent between EUR and UKBB (same sign of beta)
# For selected diseases, ALL populations are shown (significant or not).
#
# Layout per cluster:
#   [Disease / population] | [forest plot] | [OR (95% CI)]  [Cases / Controls]
#
# Input : AoU_UKBB_forfigure.csv
# Output: plots_AoU_UKBB/forest_<cluster>.pdf/.png
#         plots_AoU_UKBB/forest_all_clusters.pdf/.png
#         plots_AoU_UKBB/selected_diseases.csv  (selection criteria per disease)
# =============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)

# ---- 1. Settings ------------------------------------------------------------
infile <- "AoU_UKBB_forfigure.csv"
outdir <- "plots_AoU_UKBB"
p_thr  <- 0.05

# Order of populations inside each disease block (top to bottom)
pop_levels <- c("EUR", "UKBB", "AFR", "AMR", "EAS", "MID", "SAS", "OTH")
# Fixed colours (Okabe-Ito based; UKBB in black so it stands out next to EUR)
pop_cols <- c(EUR = "#0072B2", UKBB = "#000000", AFR = "#E69F00",
              AMR = "#56B4E9", EAS = "#009E73", MID = "#D55E00",
              SAS = "#CC79A7", OTH = "#999999")

txt_size <- 3.1    # text size in the table columns (mm; ~9 pt)
row_in   <- 0.19   # inches of figure height per row

# ---- 2. Read & clean --------------------------------------------------------
# fileEncoding handles a possible Excel byte-order mark in the header
df <- read.csv(infile, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

# Some rows have an empty phenotype name (e.g. UKBB 496.21): fill it in from
# the other rows with the same cluster + phecode
df <- df %>%
  mutate(phenotype = trimws(phenotype),
         phenotype = ifelse(phenotype == "", NA, phenotype)) %>%
  group_by(bNMF_cluster, phecode) %>%
  mutate(phenotype = ifelse(is.na(phenotype),
                            first(na.omit(phenotype)), phenotype)) %>%
  ungroup()

# ---- 3. Select diseases -----------------------------------------------------
get_pop <- function(x, pop, which) {
  v <- x[pop == which]
  if (length(v)) v[1] else NA_real_
}

selection <- df %>%
  group_by(bNMF_cluster, phecode, phenotype) %>%
  summarise(EUR_beta  = get_pop(beta,    ancestry, "EUR"),
            EUR_p     = get_pop(p_value, ancestry, "EUR"),
            UKBB_beta = get_pop(beta,    ancestry, "UKBB"),
            UKBB_p    = get_pop(p_value, ancestry, "UKBB"),
            .groups = "drop") %>%
  mutate(EUR_signif     = !is.na(EUR_p) & EUR_p < p_thr,
         same_direction = !is.na(EUR_beta) & !is.na(UKBB_beta) &
                          sign(EUR_beta) == sign(UKBB_beta),
         selected       = EUR_signif & same_direction) %>%
  arrange(bNMF_cluster, phecode)

dir.create(outdir, showWarnings = FALSE)
write.csv(selection, file.path(outdir, "selected_diseases.csv"), row.names = FALSE)
cat("Selected diseases:\n")
print(as.data.frame(selection %>% filter(selected) %>%
                      select(bNMF_cluster, phecode, phenotype, EUR_p)))

plot_df <- df %>%
  semi_join(filter(selection, selected), by = c("bNMF_cluster", "phecode")) %>%
  filter(ancestry %in% pop_levels) %>%
  mutate(ancestry = factor(ancestry, levels = pop_levels))

# Shared OR axis across clusters (used in the combined figure)
or_range <- range(c(plot_df$OR_lower, plot_df$OR_upper), na.rm = TRUE)

# ---- 4. Row layout for one cluster ------------------------------------------
# Each disease = 1 header row + 1 row per population; y counts down from top.
make_rows <- function(cl) {
  d <- plot_df %>% filter(bNMF_cluster == cl) %>% arrange(phecode, ancestry)
  blocks <- split(d, factor(d$phecode, levels = unique(d$phecode)))
  rows <- list(); y <- 0; blk <- 0
  for (b in blocks) {
    blk <- blk + 1
    y <- y + 1
    rows[[length(rows) + 1]] <- data.frame(
      y = y, type = "header", block = blk, label = b$phenotype[1],
      ancestry = NA, OR = NA, OR_lower = NA, OR_upper = NA,
      n_cases = NA, n_controls = NA, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(b))) {
      y <- y + 1
      rows[[length(rows) + 1]] <- data.frame(
        y = y, type = "pop", block = blk, label = as.character(b$ancestry[i]),
        ancestry = as.character(b$ancestry[i]), OR = b$OR[i],
        OR_lower = b$OR_lower[i], OR_upper = b$OR_upper[i],
        n_cases = b$n_cases[i], n_controls = b$n_controls[i],
        stringsAsFactors = FALSE)
    }
  }
  r <- bind_rows(rows)
  r$y <- max(r$y) + 1 - r$y                       # first disease on top
  r$ancestry <- factor(r$ancestry, levels = pop_levels)
  r$or_txt <- ifelse(is.na(r$OR),
                     ifelse(r$type == "pop", "not estimated", ""),
                     sprintf("%.2f (%.2f-%.2f)", r$OR, r$OR_lower, r$OR_upper))
  r$n_txt <- ifelse(r$type == "pop",
                    paste0(format(r$n_cases, big.mark = ",", trim = TRUE), " / ",
                           format(r$n_controls, big.mark = ",", trim = TRUE)),
                    "")
  r
}

# ---- 5. Draw one cluster (3 aligned panels) ---------------------------------
plot_cluster <- function(cl, shared_axis = FALSE, show_title = TRUE) {
  r     <- make_rows(cl)
  top   <- max(r$y) + 1                 # extra row for column headings
  ylims <- c(0.4, top + 0.6)
  pops  <- r[r$type == "pop", ]
  hdrs  <- r[r$type == "header", ]

  # light shading of alternate disease blocks (all three panels)
  shade <- r %>% group_by(block) %>%
    summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop") %>%
    filter(block %% 2 == 0)

  y_scale    <- scale_y_continuous(limits = ylims, expand = c(0, 0))
  base_theme <- theme_void(base_size = 10) + theme(plot.margin = margin(2, 2, 2, 2))
  shade_txt  <- geom_rect(data = shade, inherit.aes = FALSE,
                          aes(xmin = 0, xmax = 1, ymin = ymin, ymax = ymax),
                          fill = "grey94")

  # -- Left: disease names (bold) + population labels (coloured, indented)
  p_left <- ggplot() + shade_txt +
    geom_text(data = hdrs, aes(x = 0.01, y = y, label = label),
              hjust = 0, fontface = "bold", size = txt_size) +
    geom_text(data = pops, aes(x = 0.07, y = y, label = label, colour = ancestry),
              hjust = 0, size = txt_size, fontface = "bold") +
    annotate("text", x = 0.01, y = top, label = "Disease / population",
             hjust = 0, fontface = "bold", size = txt_size + 0.2) +
    scale_colour_manual(values = pop_cols, guide = "none") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    y_scale + base_theme
  if (show_title) {
    p_left <- p_left + ggtitle(cl) +
      theme(plot.title = element_text(face = "bold", size = 13))
  }

  # -- Middle: forest plot (segments + points, so CI and point always align)
  x_rng <- if (shared_axis) or_range else
    range(c(pops$OR_lower, pops$OR_upper), na.rm = TRUE)
  x_lim <- exp(log(x_rng) + c(-0.04, 0.04) * diff(log(x_rng)))  # 4% padding
  x_brk <- c(0.25, 0.5, 0.7, 0.85, 1, 1.2, 1.4, 2, 3, 4)
  x_brk <- x_brk[x_brk >= x_lim[1] & x_brk <= x_lim[2]]
  grid_df <- data.frame(x = x_brk, y0 = 0.5, y1 = top - 0.5)

  p_mid <- ggplot(pops[!is.na(pops$OR), ]) +
    # finite x limits: -Inf/Inf don't work on a log scale
    geom_rect(data = shade, inherit.aes = FALSE,
              aes(xmin = x_lim[1], xmax = x_lim[2], ymin = ymin, ymax = ymax),
              fill = "grey94") +
    # light grid + dashed OR = 1 line, stopping below the column heading
    geom_segment(data = grid_df, inherit.aes = FALSE,
                 aes(x = x, xend = x, y = y0, yend = y1),
                 colour = "grey85", linewidth = 0.3) +
    annotate("segment", x = 1, xend = 1, y = 0.5, yend = top - 0.5,
             linetype = "dashed", colour = "grey35") +
    geom_segment(aes(x = OR_lower, xend = OR_upper, y = y, yend = y,
                     colour = ancestry), linewidth = 0.6) +
    geom_point(aes(x = OR, y = y, colour = ancestry), size = 2.2) +
    annotate("text", x = sqrt(prod(x_lim)), y = top, label = "Odds ratio (95% CI)",
             fontface = "bold", size = txt_size + 0.2) +
    scale_colour_manual(values = pop_cols, guide = "none") +
    scale_x_log10(limits = x_lim, breaks = x_brk, labels = format(x_brk, drop0trailing = TRUE), expand = c(0, 0)) +
    y_scale +
    labs(x = "OR (log scale)", y = NULL) +
    theme_classic(base_size = 10) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(), plot.margin = margin(2, 0, 2, 0))

  # -- Right: OR (95% CI) text and cases / controls
  p_right <- ggplot() + shade_txt +
    geom_text(data = pops, aes(x = 0.03, y = y, label = or_txt),
              hjust = 0, size = txt_size,
              colour = ifelse(is.na(pops$OR), "grey55", "black")) +
    geom_text(data = pops, aes(x = 0.52, y = y, label = n_txt),
              hjust = 0, size = txt_size) +
    annotate("text", x = c(0.03, 0.52), y = top,
             label = c("OR (95% CI)", "Cases / Controls"),
             hjust = 0, fontface = "bold", size = txt_size + 0.2) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    y_scale + base_theme

  p_left + p_mid + p_right + plot_layout(widths = c(3.2, 3.6, 3.6))
}

# ---- 6. Save ----------------------------------------------------------------
clusters <- sort(unique(plot_df$bNMF_cluster))
n_rows   <- sapply(clusters, function(cl) nrow(make_rows(cl)) + 1)

for (i in seq_along(clusters)) {
  cl <- clusters[i]
  p  <- plot_cluster(cl)
  h  <- 1.0 + row_in * n_rows[i]
  ggsave(file.path(outdir, paste0("forest_", cl, ".pdf")), p, width = 11, height = h)
  ggsave(file.path(outdir, paste0("forest_", cl, ".png")), p, width = 11, height = h,
         dpi = 300)
}

# Combined figure: clusters stacked, same OR axis for comparability
combined <- wrap_plots(lapply(clusters, plot_cluster, shared_axis = TRUE),
                       ncol = 1, heights = n_rows + 4)
h_all <- 1.0 * length(clusters) + row_in * sum(n_rows)
ggsave(file.path(outdir, "forest_all_clusters.pdf"), combined, width = 11, height = h_all)
ggsave(file.path(outdir, "forest_all_clusters.png"), combined, width = 11, height = h_all,
       dpi = 300)
