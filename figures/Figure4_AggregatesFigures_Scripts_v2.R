#G. Lettre // 7 May 2026
#Script to draw MAF vs GWAS effect sizes

library(ggplot2)
library(ggpubr)
library(dplyr)
library(ggrepel)
library(patchwork)

# ── Input / output ────────────────────────────────────────────────────────────
INPUT_FILE  <- "BCX3_Effect_vs_Variant_newGroupMAF_OMIM.txt"
OUTPUT_FILE <- "BCX3_GWAS_outliers_v2.png"

# ── Colours ───────────────────────────────────────────────────────────────────
COLOR_POS <- "#E8534C"   # red  – positive effects
COLOR_NEG <- "#4C7BE8"   # blue – negative effects

# ── Load & filter data ────────────────────────────────────────────────────────
df <- read.table(INPUT_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

gwas <- df %>% filter(Group %in% c("GWAS cond", "GWAS non-cond"))

# ── Label filter: MAF > 5% and |EffectSize| > 0.5 ────────────────────────────
to_label <- gwas %>% filter(MAF > 0.05, abs(EffectSize) > 0.15)

# ── Plot ──────────────────────────────────────────────────────────────────────
p1 <- ggplot(gwas, aes(x = MAF, y = EffectSize)) +
  
  # Reference line at y = 0
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.5) +
  
  # All data points, coloured by effect direction
  geom_point(
    aes(colour = EffectSize > 0),
    size = 2, alpha = 0.4, stroke = 0
  ) +
  
  # Labels for MAF > 5% and |EffectSize| > 0.5
  geom_text_repel(
    data           = to_label,
    aes(label = Identifier),
    size           = 2.5,
    colour         = "#333333",
    fontface       = "italic",
    box.padding    = 0.5,
    point.padding  = 0.4,
    segment.colour = "#777777",
    segment.size   = 0.3,
    min.segment.length = 0,
    max.overlaps   = Inf,
    force          = 2,
    force_pull     = 0.5,
    seed           = 42
  ) +
  
  # Colour scale
  scale_colour_manual(
    name   = "Effect direction",
    values = c("TRUE" = COLOR_POS, "FALSE" = COLOR_NEG),
    labels = c("TRUE" = "Positive", "FALSE" = "Negative")
  ) +
  
  # X-axis (linear MAF)
  scale_x_continuous(
    limits = c(0, 0.51),
    breaks = seq(0, 0.5, by = 0.1),
    expand = c(0.01, 0)
  ) +
  
  # Labels
  labs(
    title = "",
    x     = "Minor Allele Frequency (MAF)",
    y     = "Effect Size"
  ) +
  
  # Theme
  theme_classic(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", size = 14, margin = margin(b = 10)),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white",  colour = NA),
    panel.grid.major = element_line(colour = "#DDDDDD", linewidth = 0.5),
    panel.grid.minor = element_blank(),
#    legend.position  = "top",
    legend.position="inside",
    legend.position.inside=c(0.85,0.85),
    legend.text      = element_text(size = 10),
    legend.key       = element_blank(),
    axis.text        = element_text(size = 10)
  )

#Saved as a pdf file 6 in X 6 in.

# ── Save ──────────────────────────────────────────────────────────────────────
ggsave(OUTPUT_FILE, plot = p1, width = 11, height = 6.5, dpi = 180)
message("Saved: ", OUTPUT_FILE)

#Script to draw effect size of aggregates vs cMAF, with ribbons (95%CI) for the GWAS variants

# ── Input / output ────────────────────────────────────────────────────────────
INPUT_FILE  <- "BCX3_Effect_vs_Variant_newGroupMAF_OMIM.txt"
OUTPUT_FILE <- "BCX3_MAF_vs_EffectSize_v2.png"

# ── Colours ───────────────────────────────────────────────────────────────────
COLOR_POS      <- "#E8534C"   # red    – positive GWAS effects
COLOR_NEG      <- "#4C7BE8"   # blue   – negative GWAS effects
COLOR_CODING   <- "#2CA05A"   # green  – coding variants
COLOR_PROXIMAL <- "#9B4CE8"   # purple – proximal variants
COLOR_OMIM     <- "#F28E2B"   # orange  - OMIM genes

# ── Load data ─────────────────────────────────────────────────────────────────
df <- read.table(INPUT_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# ── Prepare GWAS ribbon data ──────────────────────────────────────────────────
# Pool GWAS cond + non-cond, split by effect direction, bin in log10(MAF) space
compute_ribbon <- function(data, n_bins = 60) {
  data <- data %>%
    filter(MAF > 0) %>%
    mutate(log_maf = log10(MAF))
  
  breaks <- seq(min(data$log_maf), max(data$log_maf), length.out = n_bins + 1)
  
  data %>%
    mutate(bin = cut(log_maf, breaks = breaks, include.lowest = TRUE)) %>%
    group_by(bin) %>%
    summarise(
      mid   = mean(log_maf),
      mean  = mean(EffectSize),
      se    = sd(EffectSize) / sqrt(n()),
      n     = n(),
      .groups = "drop"
    ) %>%
    filter(n >= 3) %>%                       # require ≥ 3 obs per bin
    mutate(
      lower = mean - 1.96 * se,
      upper = mean + 1.96 * se
    )
}

gwas <- df %>% filter(Group3 %in% c("GWAS cond", "GWAS non-cond"))

ribbon_pos <- compute_ribbon(gwas %>% filter(EffectSize > 0)) %>%
  mutate(direction = "GWAS positive effects (mean \u00b1 95% CI)")

ribbon_neg <- compute_ribbon(gwas %>% filter(EffectSize < 0)) %>%
  mutate(direction = "GWAS negative effects (mean \u00b1 95% CI)")

ribbons <- bind_rows(ribbon_pos, ribbon_neg)

# ── Prepare scatter data ──────────────────────────────────────────────────────
scatter <- df %>%
  filter(Group %in% c("coding", "proximal", "OMIM"), MAF > 0) %>%
  mutate(log_maf = log10(MAF))

# ── Labels for all coding/proximal/OMIM points with |EffectSize| > 1 ──────────────

N_LABELS <- 20
set.seed(42)

scatter_extreme <- scatter %>%
  filter(abs(EffectSize) > 1)

scatter_extreme <- scatter_extreme %>%
  slice_sample(n = min(N_LABELS, nrow(scatter_extreme)))

# ── X-axis tick positions and labels ─────────────────────────────────────────
x_breaks <- c(-5, -4, -3, -2, -1, log10(0.5))
x_labels <- c("1e-5", "1e-4", "1e-3", "1e-2", "0.1", "0.5")

# ── Plot ──────────────────────────────────────────────────────────────────────
p2 <- ggplot() +
  
  # GWAS ribbons
  geom_ribbon(
    data = ribbons,
    aes(x = mid, ymin = lower, ymax = upper, fill = direction),
    alpha = 0.20,
    show.legend = "FALSE"
  ) +
  geom_line(
    data = ribbons,
    aes(x = mid, y = mean, colour = direction),
    linewidth = 0.9, alpha = 0.85,
    show.legend = "FALSE"
  ) +
  
  # Reference line
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#888888", linewidth = 0.5) +
  
  # Coding & proximal & OMIM scatter points
  geom_point(
    data = scatter %>% filter(Group3 == "coding"),
    aes(x = log_maf, y = EffectSize, shape = "Coding"),
    colour = COLOR_CODING, fill = COLOR_CODING,
    size = 2, alpha = 0.85, stroke = 0.3
  ) +
  geom_point(
    data = scatter %>% filter(Group3 == "proximal"),
    aes(x = log_maf, y = EffectSize, shape = "Proximal"),
    colour = COLOR_PROXIMAL, fill = COLOR_PROXIMAL,
    size = 2.5, alpha = 0.90, stroke = 0.3
  ) +
  geom_point(
    data = scatter %>% filter(Group3 == "OMIM"),
    aes(x = log_maf, y = EffectSize, shape = "OMIM"),
    colour = COLOR_OMIM, fill = COLOR_OMIM,
    size = 2.5, alpha = 0.90, stroke = 0.3
  ) +
  
  # Colour / fill scales for ribbons
  scale_colour_manual(
    name   = NULL,
    values = c(
      "GWAS positive effects (mean \u00b1 95% CI)" = COLOR_POS,
      "GWAS negative effects (mean \u00b1 95% CI)" = COLOR_NEG
    )
  ) +
  scale_fill_manual(
    name   = NULL,
    values = c(
      "GWAS positive effects (mean \u00b1 95% CI)" = COLOR_POS,
      "GWAS negative effects (mean \u00b1 95% CI)" = COLOR_NEG
    )
  ) +
  
  # Shape scale for scatter points
  scale_shape_manual(
    name   = "Aggregate",
    values = c("Coding" = 24, "Proximal" = 23, "OMIM" = 16)   # filled triangle / diamond / circle
  ) +
  
  # X-axis (log10 transformed, custom labels)
  scale_x_continuous(
    limits = c(-5.5, log10(0.52)),
    breaks = x_breaks,
    labels = x_labels
  ) +
  
  # Labels
  labs(
    title = "",
    x     = "Cumulative MAF (cMAF)",
    y     = "Effect Size"
  ) +
  
  # Theme
  theme_classic(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", size = 15, margin = margin(b = 10)),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white",  colour = NA),
    panel.grid.major = element_line(colour = "#DDDDDD", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    legend.position  = "inside",
    legend.position.inside=c(0.85,0.85),
    legend.text      = element_text(size = 10),
    legend.key       = element_blank(),
    axis.text        = element_text(size = 10)
  ) +
  
  # Labels for all extreme coding/proximal/OMIM points (|EffectSize| > 1)
  geom_text_repel(
    data           = scatter_extreme,
    aes(x = log_maf, y = EffectSize, label = Identifier),
    size           = 2.5,
    colour         = "#333333",
    fontface       = "italic",
    box.padding    = 0.5,       # space around label box
    point.padding  = 0.4,       # min distance between label and point
    segment.colour = "#777777",
    segment.size   = 0.3,
    segment.min.length = 0,     # always draw segment, even for nearby labels
    force          = 2,         # repulsion strength between labels
    force_pull     = 0.5,       # attraction toward original point
    max.overlaps   = Inf,       # never discard labels due to overlaps
    min.segment.length = 0,     # always draw the connecting line
    seed           = 42
  ) +
  
  # Merge colour + fill into one legend entry per ribbon group
  guides(
    colour = guide_legend(override.aes = list(fill = c(COLOR_POS, COLOR_NEG), alpha = 0.5)),
    fill   = "none"
  )

#Save as pdf 6 in X 6 in

# ── Save ──────────────────────────────────────────────────────────────────────
ggsave(OUTPUT_FILE, plot = p2, width = 10, height = 6.5, dpi = 180)
message("Saved: ", OUTPUT_FILE)

#Plot to compare effect sizes (boxplot plots)

# Read data
df <- read.table(
  "BCX3_Effect_vs_Variant_newGroupMAF.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

# Compute absolute effect size
df$AbsEffectSize <- abs(df$EffectSize)

# Set group order
group_order <- c("Sentinel non-rare", "Sentinel rare", "Coding Aggr", "Proximal Aggr")
df$Group2 <- factor(df$Group2, levels = group_order)

# Define colors per group
group_colors <- c(
  "Sentinel non-rare" = "#4E79A7",
  "Sentinel rare"     = "#F28E2B",
  "Coding Aggr"   = "#E15759",
  "Proximal Aggr" = "#76B7B2"
)

# All pairwise comparisons
comparisons <- combn(group_order, 2, simplify = FALSE)

# Plot
p3 <- ggplot(df, aes(x = Group2, y = AbsEffectSize, fill = Group2)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 1.5, outlier.alpha = 0.5,
               width = 0.6, color = "grey30") +
  scale_fill_manual(values = group_colors) +
  scale_x_discrete(labels = group_order) +
  labs(
    title = "",
    x     = "",
    y     = "|Effect Size|"
  ) +
#  stat_compare_means(
#    comparisons  = comparisons,
#    method       = "t.test",
#    label        = "p.signif",        # shows *, **, ***, ns
#    tip.length   = 0.01,
#    step.increase = 0.08,
#    size         = 3.5
#  ) +
  stat_compare_means(
    comparisons  = comparisons,
    method       = "t.test",
    label        = "p.format",        # numeric p-value below the significance symbol
    tip.length   = 0.01,
    step.increase = 0.08,
    label.y.npc  = "top",
    vjust        = 2.2,
    size         = 2.8,
    color        = "grey40"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position  = "none",
    plot.title       = element_text(hjust = 0.5, face = "bold"),
    axis.text.x      = element_text(angle = 20, hjust = 1),
    panel.grid.minor = element_blank()
  )

# Save — taller to accommodate bracket annotations
ggsave("boxplot_effectsize_v2.png", plot = p3, width = 8, height = 8, dpi = 300)

combined <- (p2 | p1) / (p3 | plot_spacer()) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 24))# adds A, B, C labels

combined

ggsave("BCX3_Figure_Aggregate_v2.pdf", plot=combined, width=10, height=10, units="in")
