# =============================================================================
# Circular bar charts reproducing Fig. 1 from:
#   Smith, Deutsch et al. (2024) "Multi-ancestry polygenic mechanisms of
#   type 2 diabetes." Nature Medicine 30, 1065-1074.
#
# Each panel shows the top-weighted loci and traits for one bNMF cluster.
# Bar length = cluster weight; colour encodes type:
#   green  = genetic locus          (bars outward)
#   red    = trait with increased value (bars outward)
#   blue   = trait with decreased value (bars INWARD / negative)
#
# Within each panel items are grouped: loci | trait_up | trait_down
# with small gaps between groups.
#
# Required packages:
#   install.packages(c("ggplot2", "dplyr", "patchwork"))
# =============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)
library(geomtextpath) 

setwd("~/Desktop/bNMF/CircularPlots")

# -----------------------------------------------------------------------------
# 1. Colour palette (matches the paper)
# -----------------------------------------------------------------------------

TYPE_COLOURS <- c(
  locus      = "#3a7d44",   # green
  trait_up   = "#c0392b",   # red
  trait_down = "#2980b9"    # blue
)

# -----------------------------------------------------------------------------
# 2. Load data from CSV
# -----------------------------------------------------------------------------
# Expected columns:
#   Cluster  – cluster identifier (used as list name, e.g. "bNMF1")
#   Name     – human-readable cluster label shown as panel title
#   Group    – one of: loci | traits_up | traits_down
#   Labels   – gene symbol or trait name (bar label)
#   Value    – bNMF weight (bar length, positive)
#
# Adjust the path below to point to your CSV file.

#INPUT_CSV <- "InputData_bNMFweights.csv"   # <-- change path if needed

#Correlation results between pPS and hematological traits (UKBB)
INPUT_CSV <- "pPS_correlation_bloodtraits_new2.csv"

raw <- read.csv(INPUT_CSV, stringsAsFactors = FALSE)

# Rename Group values to match internal type convention
raw <- raw |>
  mutate(
    type  = case_when(
      Group == "loci"        ~ "locus",
      Group == "traits_up"   ~ "trait_up",
      Group == "traits_down" ~ "trait_down",
      TRUE ~ NA_character_
    ),
    label  = Labels,
    weight = Value
  ) |>
  filter(!is.na(type))

# Build a named list: one entry per cluster, named by the Name column
cluster_ids   <- unique(raw$Cluster)
cluster_names <- sapply(cluster_ids, function(id) unique(raw$Name[raw$Cluster == id])[1])

cluster_data <- setNames(
  lapply(cluster_ids, function(id) {
    raw[raw$Cluster == id, c("label", "weight", "type")]
  }),
  cluster_names   # panel titles come from the Name column
)

# -----------------------------------------------------------------------------
# 3. Helper: prepare a cluster data frame for plotting
#
#   - Groups items:  loci | trait_up | trait_down
#   - Within each group, sort by weight ascending (longest bar last)
#   - Flip trait_down weights to negative  →  bars point inward
#   - Insert a one-row NA gap between groups so they appear separated
# -----------------------------------------------------------------------------

prepare_cluster <- function(df, max_items = 30) {
  
  type_order <- c("locus", "trait_up", "trait_down")
  
  df <- df |>
    # keep top max_items by absolute weight
    slice_max(weight, n = max_items, with_ties = FALSE) |>
    mutate(type = factor(type, levels = type_order)) |>
    arrange(type, weight)                        # group, then short→long
  
  # flip trait_down to negative
  df <- df |>
    mutate(bar_height = ifelse(type == "trait_down", -weight, weight))
  
  # insert separator rows between groups
  groups_present <- unique(as.character(df$type))
  groups_present <- intersect(type_order, groups_present)   # keep order
  
  parts <- lapply(groups_present, function(g) {
    sub <- filter(df, type == g)
    gap <- data.frame(label = NA_character_, weight = NA_real_,
                      type  = NA_character_, bar_height = NA_real_,
                      stringsAsFactors = FALSE)
    bind_rows(sub, gap)
  })
  
  out <- bind_rows(parts)
  # remove final trailing gap
  out <- out[seq_len(nrow(out) - 1), ]
  
  # ordered factor for x-axis position
  out$pos <- seq_len(nrow(out))
  out$label_factor <- factor(out$pos, levels = out$pos,
                             labels = ifelse(is.na(out$label), "", out$label))
  out
}

# -----------------------------------------------------------------------------
# 4. Plot function  (tangential labels via geomtextpath::geom_textsegment)
# -----------------------------------------------------------------------------
#
# geom_textsegment() draws a line from (x, y) to (xend, yend) and places
# the label text ALONG that segment. In coord_polar the segment becomes an
# arc, so the text automatically follows the curvature — no manual angle
# arithmetic needed.
#
# Strategy per bar:
#   Outward bars (locus, trait_up):
#     segment runs from y = 0  →  y = bar_height
#     text sits along the outer portion of the segment (hjust ~ 1)
#
#   Inward bars (trait_down):
#     segment runs from y = 0  →  y = bar_height  (bar_height is negative)
#     text sits along the inner portion (hjust ~ 0, towards the tip)
#

plot_cluster <- function(df, title = "", max_items = 30,
                         label_size = 2) {
  
  pd <- prepare_cluster(df, max_items)
  
  # y limits
#  y_min <- min(pd$bar_height, na.rm = TRUE)
#  hole  <- -0.35
#  y_lo  <- min(hole, y_min - 0.05)
#  y_hi  <- max(pd$bar_height, na.rm = TRUE) + 0.35  # headroom for outer labels

#  y_lo <- -30    #For the original clusters
#  y_hi <- 30
  
#For correlation plots
  y_lo <- -0.5
  y_hi <- 0.5
    
  # radius where labels START (inner end of the radial spoke)
  label_r_start <- max(pd$bar_height, na.rm = TRUE) + 0.12
  # radius where labels END (outer end); controls how much space text has
  label_r_end   <- y_hi - 0.02
  
  # only real rows get a label
  pd_labels <- filter(pd, !is.na(label)) |>
    mutate(
      # Ghost segment travels RADIALLY at fixed x (same bar position),
      # from label_r_start outward to label_r_end.
      # In coord_polar, constant-x + varying-y = a radial spoke.
      # geom_textsegment places the text ALONG this spoke, so it reads
      # from the circle outward (inward-to-outward direction).
      seg_y    = label_r_start,
      seg_yend = label_r_end
    )
  
  ggplot(pd, aes(x = label_factor, y = bar_height, fill = type)) +
    geom_col(width = 0.8, na.rm = TRUE, show.legend = FALSE) +
    
    # reference circle at y = 0
    # geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    
    # radial labels: ghost spoke at each bar's angular position,
    # running from label_r_start outward to label_r_end
    geom_textsegment(
      data    = pd_labels,
      mapping = aes(
        x      = label_factor,
        xend   = label_factor,
        y      = seg_y,
        yend   = seg_yend,
        label  = label,
        colour = type
      ),
      hjust        = 0,          # anchor text at the inner end (label_r_start)
      size         = label_size,
      linewidth    = 0,
      linecolour   = NA,
      gap          = FALSE,
      show.legend  = FALSE,
      inherit.aes  = FALSE
    ) +
    
    coord_polar(theta = "x", start = 0) +
    
    scale_fill_manual  (values = TYPE_COLOURS, na.value = NA) +
    scale_colour_manual(values = TYPE_COLOURS, na.value = NA) +
    
    scale_y_continuous(limits = c(y_lo, y_hi), breaks = NULL) +
    
    labs(title = title) +
    
    theme_void() +
    theme(
      plot.title  = element_text(
        hjust  = 0.5,
        size   = 8,
        face   = "bold",
        margin = margin(b = 6)
      ),
      axis.text.x = element_blank(),
     plot.margin = margin(8,8,8,8)
    )
}

# -----------------------------------------------------------------------------
# 5. Build all 12 panels
# -----------------------------------------------------------------------------

panels <- mapply(
  FUN       = plot_cluster,
  df        = cluster_data,
  title     = names(cluster_data),
  max_items = 30,
  SIMPLIFY  = FALSE
)

# -----------------------------------------------------------------------------
# 6. Shared legend strip
# -----------------------------------------------------------------------------

#legend_df <- data.frame(
#  x    = 1:3,
#  y    = 1,
#  type = c("locus", "trait_up", "trait_down"),
#  lab  = c("Genetic locus  (outward)",
#           "Trait: increased  (outward)",
#           "Trait: decreased  (inward)")
#)

#legend_strip <- ggplot(legend_df,
#                       aes(x = x, y = y, colour = type, label = lab)) +
#  geom_point(size = 4, shape = 15) +
#  geom_text(aes(x = x + 0.12), hjust = 0, size = 3, colour = "grey20") +
#  scale_colour_manual(values = TYPE_COLOURS) +
#  scale_x_continuous(limits = c(0.5, 5)) +
#  theme_void() +
#  theme(legend.position = "none",
#        plot.margin     = margin(4, 0, 8, 0))

# -----------------------------------------------------------------------------
# 7. Assemble 4 × 3 grid + legend
# -----------------------------------------------------------------------------

fig1 <- (
  wrap_plots(panels, ncol = 2)
)  
  
#    legend_strip
#) +
#  plot_layout(heights = c(15, 1)) +
#  plot_annotation(
#    title    = "Multi-ancestry T2D genetic clusters",
#    subtitle = paste("Items grouped by category: loci | trait\u2191 | trait\u2193",
#                     "\u2013 decreased traits shown as inward bars"),
#    theme = theme(
#      plot.title    = element_text(size = 14, face = "bold",  hjust = 0.5),
#      plot.subtitle = element_text(size =  9, colour = "grey40", hjust = 0.5,
#                                   margin = margin(b = 8))
#    )
#  )

# -----------------------------------------------------------------------------
# 8. Display and save
# -----------------------------------------------------------------------------

print(fig1)

ggsave("fig1_bnmf_clusters_vertical_new.pdf", plot = fig1,
       width = 7, height = 7.5, units = "in", dpi = 300)

ggsave("fig1_bnmf_correlation_vertical_new.pdf", plot = fig1,
       width = 7, height = 7.5, units = "in", dpi = 300)

