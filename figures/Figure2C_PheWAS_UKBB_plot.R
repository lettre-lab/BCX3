# ============================================================
# PheWAS Forest Plot — Odds Ratios with 95% CIs, 4 Panels
# ============================================================

setwd("~/Desktop/bNMF/Boxplots")

# Install ggplot2 if needed:
# install.packages("ggplot2")

library(ggplot2)

# ---- 1. Load data ------------------------------------------
df <- read.csv("PheWAS_Bonferroni.csv", stringsAsFactors = FALSE)

# ---- 2. Define panel order (edit to taste) -----------------
cluster_order <- c("ERY_mature", "ERY_precursor", "Platelet1", "Inflammation")
df$Cluster <- factor(df$Cluster, levels = cluster_order)

# Within each panel, sort phenotypes by OR (largest at top)
df <- df[order(df$Cluster, df$OR), ]
df$phenotype <- factor(df$phenotype, levels = unique(df$phenotype))

# ---- 3. Colour palette (one colour per cluster) ------------
cluster_colours <- c(
  ERY_mature    = "#E64B35",   # red
  ERY_precursor = "#F39B7F",   # salmon
  Platelet1     = "#4DBBD5",   # teal
  Inflammation  = "#3C5488"    # navy
)

# ---- 4. Build the plot -------------------------------------
p <- ggplot(df, aes(x = OR, y = phenotype, colour = Cluster)) +

  # Reference line at OR = 1
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.5) +

  # Confidence interval bars
  geom_errorbarh(
    aes(xmin = low95CI, xmax = high95CI),
    height = 0.25, linewidth = 0.7
  ) +

  # Point estimate
  geom_point(size = 2.5) +

  # One panel per cluster, label shown above
  facet_wrap(
    ~ Cluster,
    ncol   = 1,          # stack panels vertically; change to ncol = 2 for 2×2 layout
    scales = "free_y"    # each panel has its own phenotype list
  ) +

  # Axis labels
  labs(
    x     = "Odds Ratio (95% CI)",
    y     = NULL,
    title = "PheWAS — Bonferroni-significant associations"
  ) +

  # Apply cluster colours
  scale_colour_manual(values = cluster_colours, guide = "none") +

  # Clean theme
  theme_bw(base_size = 12) +
  theme(
    strip.text         = element_text(face = "bold", size = 12),
    strip.background   = element_rect(fill = "grey92", colour = "grey70"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.y        = element_text(size = 10),
    axis.text.x        = element_text(size = 10),
    plot.title         = element_text(face = "bold", size = 13, hjust = 0.5)
  )

# ---- 5. Save -----------------------------------------------
# Adjust height to fit the number of phenotypes per panel
ggsave(
  filename = "PheWAS_Bonferroni_plot.pdf",
  plot     = p,
  width    = 8,
  height   = 10,
  device   = "pdf"
)

# Also save as PNG
ggsave(
  filename = "PheWAS_Bonferroni_plot.png",
  plot     = p,
  width    = 8,
  height   = 10,
  dpi      = 300
)

message("Saved PheWAS_Bonferroni_plot.pdf / .png")
