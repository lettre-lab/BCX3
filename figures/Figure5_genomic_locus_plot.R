## ============================================================
##  Genomic Locus Multi-Panel Plot
##  Mirrors the style of the AMPD3 IGV-style figure
##
##  Panels (top → bottom):
##    1. Chromosome ideogram
##    2. LD arcs          (proxy_sentinel.bedpe)  — green
##    3. Proxy SNPs       (proxy.bed)             — blue ticks
##    4. Sentinel SNPs    (sentinel.bed)           — blue ticks
##    5. E2G link arcs    (scE2G.bedpe)            — blue
##    6. Enhancer bars    (enhancer.bed)           — dark blue
##    7. ATAC-seq signal  (bigwig / pre-binned)    — dark red
##    8. Gene models      (Refseq / GTF)           — blue arrows
##
##  Dependencies:
##    install.packages(c("ggplot2","patchwork","dplyr","scales","ggforce"))
##    BiocManager::install(c("GenomicRanges","rtracklayer","AnnotationDbi",
##                           "TxDb.Hsapiens.UCSC.hg38.knownGene","org.Hs.eg.db"))
## ============================================================

setwd("~/Desktop/V2G_BCX3")

  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(scales)
  library(ggforce)   # for geom_arc / bezier arcs
  library(GenomicRanges)
  library(rtracklayer)
  library(AnnotationDbi)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(ggrepel)

## ── 0. GLOBAL SETTINGS ─────────────────────────────────────────────────────

REGION_CHR   <- "chr11"
REGION_START <- 10305000   # adjust to your window
REGION_END   <- 10560000

#RASA2
REGION_CHR   <- "chr3"
REGION_START <- 141375000   # adjust to your window
REGION_END   <- 141525000

gene_body_h  <- 0.12   # half-height of the exon block
arrow_spacing <- 15000  # bp between strand direction arrows

#TET2
REGION_CHR   <- "chr4"
REGION_START <- 105100000   # adjust to your window
REGION_END   <- 105325000

gene_body_h  <- 0.12   # half-height of the exon block
arrow_spacing <- 15000  # bp between strand direction arrows


## Shared x-axis limits (used by every panel)
XLIM <- c(REGION_START, REGION_END)

## Shared ggplot theme — strips axes/grid so panels stack cleanly
theme_track <- function(show_x = FALSE) {
  t <- theme_classic(base_size = 11) +
    theme(
      axis.line.y        = element_blank(),
      axis.ticks.y       = element_blank(),
      axis.text.y        = element_blank(),
      axis.title.y       = element_blank(),
      axis.title.x       = element_blank(),
      panel.grid         = element_blank(),
      plot.margin        = margin(1, 4, 1, 4),
      plot.background    = element_rect(fill = "white", colour = NA),
      panel.background   = element_rect(fill = "white", colour = NA)
    )
  if (!show_x) {
    t <- t + theme(
      axis.line.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x  = element_blank()
    )
  }
  t
}

## Helper: add a track label to the left of panel
label_left <- function(label, x = REGION_START, y = 0.5, ...) {
  annotate("text", x = x, y = y, label = label,
           hjust = 1.05, vjust = 0.5, size = 3, ...)
}


## ── 1. LOAD / DEFINE YOUR DATA ─────────────────────────────────────────────
##
##  Replace each block below with read.table() / read.csv() calls pointing
##  to your actual files.  Column names must match what the plot functions
##  expect (documented per section).

## --- 1a. LD arcs (proxy_sentinel.bedpe) ------------------------------------
##  Required columns: chrom1, start1, end1, chrom2, start2, end2
##  Each row = one arc from midpoint of region1 → midpoint of region2
ld_arcs <- data.frame(
  start1 = c(10351529),
  start2 = c(10541133)
)
# ld_arcs <- read.table("proxy_sentinel.bedpe", header=TRUE, sep="\t")

#RASA2
ld_arcs <- read.csv("RASA2_LDarcs.csv")

#TET2
ld_arcs <- read.csv("TET2_LDarcs.csv")

## --- 1b. Proxy SNPs (proxy.bed) --------------------------------------------
##  Required columns: pos (bp), label
proxy_snps <- data.frame(
  pos   = c(10450945, 10541133),
  label = c("HCT_Erythroid_11:10450945:GC:G\nHGB_Erythroid_11:10450945:GC:G",
            "RBC_Erythroid_11:10541133:G:A")
)
# proxy_snps <- read.table("proxy.bed", header=TRUE, sep="\t")

#RASA2
proxy_snps <- read.csv("RASA2_LDproxies.csv")

#TET2
proxy_snps <- read.csv("TET2_LDproxies.csv")

## --- 1c. Sentinel SNPs (sentinel.bed) ---------------------------------------
##  Required columns: pos, label
sentinel_snps <- data.frame(
  pos   = c(10351529, 10464640),
  label = c("RBC_Erythroid_chr11_10351529",
            "HCT_Erythroid_chr11_10464640\nHGB_Erythroid_chr11_10464640")
)
# sentinel_snps <- read.table("sentinel.bed", header=TRUE, sep="\t")

#RASA2
sentinel_snps <- read.csv("RASA2_sentinels.csv")

#TET2
sentinel_snps <- read.csv("TET2_sentinels.csv")

## --- 1d. E2G / chromatin-loop arcs (scE2G.bedpe) ---------------------------
##  Required columns: start1, start2  (arc endpoints)
e2g_arcs <- data.frame(
  start1 = c(10450400),
  start2 = c(10540477)
)
# e2g_arcs <- read.table("scE2G.bedpe", header=TRUE, sep="\t")

#RASA2
e2g_arcs <- read.csv("RASA2_scE2Gloops.csv")

#TET2
e2g_arcs <- read.csv("TET2_scE2Gloops.csv")

## --- 1e. Enhancer bars (enhancer.bed) ---------------------------------------
##  Required columns: start, end, label
enhancers <- data.frame(
  start = c(10450400, 10540477),
  end   = c(10451529, 10541759),
  label = c("promoter|chr11:10450400-10451529",
            "promoter|chr11:10540477-10541759")
)
# enhancers <- read.table("enhancer.bed", header=TRUE, sep="\t")

#RASA2
enhancers <- read.csv("RASA2_enhancers.csv")

#TET2
enhancers <- read.csv("TET2_enhancers.csv")

## --- 1f. ATAC-seq signal (pre-binned or loaded from bigwig) -----------------
##  Required columns: pos, score
##  To load from bigwig:
##    library(rtracklayer)
##    bw  <- import("Erythro-15.merge.hg38.bw",
##                  which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
##    atac <- data.frame(pos = start(bw), score = bw$score)
##
##  Here we simulate a sparse signal for illustration:

bw  <- import("Erythro-15.merge.hg38.bw",
              which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac <- data.frame(pos = start(bw), score = bw$score)

#RASA2
bw_Bcell <- import("Bcell-13.merge.hg38.bw",
                which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac_Bcell <- data.frame(pos = start(bw_Bcell), score = bw_Bcell$score)

bw_CD4 <- import("CD4-9.merge.hg38.bw",
                   which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac_CD4 <- data.frame(pos = start(bw_CD4), score = bw_CD4$score)

bw_CD8 <- import("CD8-10.merge.hg38.bw",
                   which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac_CD8 <- data.frame(pos = start(bw_CD8), score = bw_CD8$score)

set.seed(42)
atac_bins <- data.frame(
  pos   = seq(REGION_START, REGION_END, by = 200),
  score = 0
)

#TET2
bw_CLP <- import("CLP-14.merge.hg38.bw",
                   which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac_CLP <- data.frame(pos = start(bw_CLP), score = bw_CLP$score)

bw_MEP <- import("MEP-6.merge.hg38.bw",
                 which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac_MEP <- data.frame(pos = start(bw_MEP), score = bw_MEP$score)

bw_Mono <- import("Mono-7.merge.hg38.bw",
                 which = GRanges(REGION_CHR, IRanges(REGION_START, REGION_END)))
atac_Mono <- data.frame(pos = start(bw_Mono), score = bw_Mono$score)

set.seed(42)
atac_bins <- data.frame(
  pos   = seq(REGION_START, REGION_END, by = 200),
  score = 0
)

## ── 2. GENE MODELS FROM TxDb ────────────────────────────────────────────────

txdb      <- TxDb.Hsapiens.UCSC.hg38.knownGene
region_gr <- GRanges(REGION_CHR, IRanges(REGION_START, REGION_END))
tx_gr     <- transcriptsByOverlaps(txdb, region_gr)

## --- 2a. Convert to data.frame ----------------------------------------------
genes_df <- as.data.frame(tx_gr) %>%
  dplyr::rename(
    chrom    = seqnames,
    tx_start = start,
    tx_end   = end
  ) %>%
  dplyr::mutate(
    chrom    = as.character(chrom),
    strand   = as.character(strand),
    tx_start = as.integer(tx_start),
    tx_end   = as.integer(tx_end),
    tx_id    = as.character(tx_id)
  ) %>%
  dplyr::filter(tx_start < REGION_END, tx_end > REGION_START) %>%
  dplyr::mutate(
    tx_start = pmax(tx_start, REGION_START),
    tx_end   = pmin(tx_end,   REGION_END)
  )

## --- 2b. Map tx_id -> GENEID ------------------------------------------------
tx2gene <- suppressMessages(
  AnnotationDbi::select(
    txdb,
    keys    = as.character(genes_df$tx_id),
    columns = c("TXID", "GENEID"),
    keytype = "TXID"
  )
) %>%
  dplyr::mutate(
    TXID   = as.character(TXID),
    GENEID = as.character(GENEID)
  ) %>%
  dplyr::filter(!is.na(GENEID))

## --- 2c. Map GENEID -> SYMBOL -----------------------------------------------
symbol_map <- suppressMessages(
  AnnotationDbi::select(
    org.Hs.eg.db,
    keys    = unique(tx2gene$GENEID),
    columns = "SYMBOL",
    keytype = "ENTREZID"
  )
) %>%
  dplyr::mutate(ENTREZID = as.character(ENTREZID))

## --- 2d. Join symbols onto genes_df -----------------------------------------
genes_df <- genes_df %>%
  dplyr::left_join(
    tx2gene %>% dplyr::select(tx_id = TXID, GENEID),
    by = "tx_id"
  ) %>%
  dplyr::left_join(
    symbol_map,
    by = c("GENEID" = "ENTREZID")
  ) %>%
  dplyr::mutate(
    gene = dplyr::coalesce(SYMBOL, tx_name)
  )

message("Symbols resolved: ", sum(!is.na(genes_df$SYMBOL)),
        " / ", nrow(genes_df))

## --- 2e. Greedy non-overlapping track_row assignment ------------------------
genes_df <- genes_df %>%
  dplyr::arrange(tx_start) %>%
  dplyr::mutate(track_row = 1L)

for (i in seq_len(nrow(genes_df))[-1]) {
  current_start <- genes_df$tx_start[i]
  candidate_row <- 1L
  assigned      <- FALSE
  
  while (!assigned) {
    already_placed <- genes_df$track_row[seq_len(i - 1)] == candidate_row
    max_end        <- if (any(already_placed)) {
      max(genes_df$tx_end[seq_len(i - 1)][already_placed])
    } else {
      -Inf
    }
    if (max_end < current_start) {
      genes_df$track_row[i] <- candidate_row
      assigned <- TRUE
    } else {
      candidate_row <- candidate_row + 1L
    }
  }
}

stopifnot("track_row" %in% colnames(genes_df))
message("Transcripts: ", nrow(genes_df),
        " | Track rows used: ", max(genes_df$track_row))

## --- 2f. Exons --------------------------------------------------------------
exons_by_tx        <- exonsBy(txdb, by = "tx")
tx_ids             <- as.character(genes_df$tx_id)
exons_by_tx_region <- exons_by_tx[names(exons_by_tx) %in% tx_ids]

exons_df <- as.data.frame(exons_by_tx_region) %>%
  dplyr::rename(tx_id = group_name) %>%
  dplyr::mutate(
    tx_id = as.character(tx_id),
    start = as.integer(start),
    end   = as.integer(end)
  ) %>%
  dplyr::filter(start < REGION_END, end > REGION_START) %>%
  dplyr::mutate(
    start = pmax(start, REGION_START),
    end   = pmin(end,   REGION_END)
  ) %>%
  dplyr::left_join(
    genes_df %>%
      dplyr::mutate(tx_id = as.character(tx_id)) %>%
      dplyr::select(tx_id, gene, track_row),
    by = "tx_id"
  )

stopifnot("track_row" %in% colnames(exons_df))
message("Exons loaded: ", nrow(exons_df))

## --- 2g. Strand arrows ------------------------------------------------------
arrow_pts <- do.call(rbind, lapply(seq_len(nrow(genes_df)), function(i) {
  g  <- genes_df[i, ]
  xs <- seq(g$tx_start, g$tx_end, by = arrow_spacing)
  if (length(xs) == 0) xs <- (g$tx_start + g$tx_end) / 2
  data.frame(
    x         = xs,
    track_row = g$track_row,
    dx        = ifelse(as.character(g$strand) == "+", 1, -1)
  )
}))


## ── 2. ARC HELPER ───────────────────────────────────────────────────────────
## Draws a smooth Bezier arc between two genomic positions.
## Returns a data.frame of (x, y) points.

make_arc <- function(x1, x2, height = 1, n = 200, arc_id = 1) {
  mid  <- (x1 + x2) / 2
  t    <- seq(0, 1, length.out = n)
  # Quadratic Bezier: P0=(x1,0), P1=(mid,height), P2=(x2,0)
  x    <- (1-t)^2 * x1 + 2*(1-t)*t * mid + t^2 * x2
  y    <- 2*(1-t)*t * height
  data.frame(x = x, y = y, arc_id = arc_id)
}


## ── 3. BUILD EACH PANEL ─────────────────────────────────────────────────────

## ── Panel A: LD arcs (green) ────────────────────────────────────────────────
ld_arc_pts <- do.call(rbind, lapply(seq_len(nrow(ld_arcs)), function(i) {
  make_arc(ld_arcs$start1[i], ld_arcs$start2[i], height = 1, arc_id = i)
}))

p_ld <- ggplot(ld_arc_pts, aes(x, y, group = arc_id)) +
  geom_path(colour = "#2d6a27", linewidth = 0.8) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.1), expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0.5,
           label = "LD", hjust = 1.05, size = 2.8)

## ── Panel B: Proxy SNPs (blue ticks + labels) ────────────────────────────────
p_proxy <- ggplot(proxy_snps, aes(x = pos)) +
  geom_segment(aes(xend = pos, y = 0, yend = 1),
               colour = "#1f4e99", linewidth = 0.9) +
  ggrepel::geom_text_repel(
    aes(y = 1, label = label),
    colour        = "#1f4e99",
    size          = 2.3,
    direction     = "x",        # only repel horizontally
    nudge_y       = 0.3,        # push labels upward from tick top
    segment.size  = 0.3,        # thin connecting line
    segment.color = "#1f4e99",
    lineheight    = 0.85,
    min.segment.length = 0      # always draw connector
  ) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 2.5), expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 1,
           label = "LD proxies", hjust = 1.05, size = 2.8)

## ── Panel C: Sentinel SNPs ───────────────────────────────────────────────────
p_sentinel <- ggplot(sentinel_snps, aes(x = pos)) +
  geom_segment(aes(xend = pos, y = 0, yend = 1),
               colour = "#1f4e99", linewidth = 0.9) +
  ggrepel::geom_text_repel(
    aes(y = 0, label = label),
    colour        = "#1f4e99",
    size          = 2.3,
    direction     = "x",
    nudge_y       = -0.4,       # push labels downward
    segment.size  = 0.3,
    segment.color = "#1f4e99",
    lineheight    = 0.85,
    min.segment.length = 0
  ) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(limits = c(-1.2, 1.1), expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0,
           label = "Sentinels", hjust = 1.05, size = 2.8)

## ── Panel D: E2G arcs (blue) ─────────────────────────────────────────────────
e2g_arc_pts <- do.call(rbind, lapply(seq_len(nrow(e2g_arcs)), function(i) {
  make_arc(e2g_arcs$start1[i], e2g_arcs$start2[i], height = 1, arc_id = i)
}))

p_e2g <- ggplot(e2g_arc_pts, aes(x, y, group = arc_id)) +
  geom_path(colour = "#1f4e99", linewidth = 0.8) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.1), expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0.5,
           label = "scE2G links", hjust = 1.05, size = 2.8)

## ── Panel E: Enhancer bars ───────────────────────────────────────────────────
enhancers <- enhancers %>%
  dplyr::arrange(start) %>%
  dplyr::mutate(
    label_y = ifelse(dplyr::row_number() %% 2 == 1, -0.15, -0.55)
  )

p_enh <- ggplot(enhancers) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0.2, ymax = 0.8),
            fill = "#1f4e99") +
  ggrepel::geom_text_repel(
    aes(x = (start + end) / 2, y = label_y, label = label),
    colour        = "#1f4e99",
    size          = 2.0,
    direction     = "x",
    nudge_y       = -0.1,
    segment.size  = 0.3,
    segment.color = "#1f4e99",
    min.segment.length = 0,
    angle         = 30          # slight rotation helps with long names
  ) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(limits = c(-1.8, 1), expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0.5,
           label = "Regulatory\nelements", hjust = 1.05, size = 2.8)

## ── Panel F: ATAC-seq signal ─────────────────────────────────────────────────
p_atac_CLP <- ggplot(atac_CLP, aes(x = pos, y = score)) +
  geom_area(fill = "#8b0000", colour = NA, alpha = 0.95) +
  ## y-axis label (max value)
  annotate("text", x = REGION_START, y = max(atac_bins$score),
           label = round(max(atac_bins$score)), hjust = 1.05,
           vjust = 1, size = 2.8) +
  annotate("text", x = REGION_START, y = 0,
           label = "0", hjust = 1.05, vjust = 0, size = 2.8) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0.5,
         label = "CLP ATAC", hjust = 1.2, size = 2.8)

p_atac_MEP <- ggplot(atac_MEP, aes(x = pos, y = score)) +
  geom_area(fill = "#8b0000", colour = NA, alpha = 0.95) +
  ## y-axis label (max value)
  annotate("text", x = REGION_START, y = max(atac_bins$score),
           label = round(max(atac_bins$score)), hjust = 1.05,
           vjust = 1, size = 2.8) +
  annotate("text", x = REGION_START, y = 0,
           label = "0", hjust = 1.05, vjust = 0, size = 2.8) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0.5,
           label = "MEP ATAC", hjust = 1.2, size = 2.8)

p_atac_Mono <- ggplot(atac_Mono, aes(x = pos, y = score)) +
  geom_area(fill = "#8b0000", colour = NA, alpha = 0.95) +
  ## y-axis label (max value)
  annotate("text", x = REGION_START, y = max(atac_bins$score),
           label = round(max(atac_bins$score)), hjust = 1.05,
           vjust = 1, size = 2.8) +
  annotate("text", x = REGION_START, y = 0,
           label = "0", hjust = 1.05, vjust = 0, size = 2.8) +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_track() +
  annotate("text", x = REGION_START, y = 0.5,
           label = "Mono ATAC", hjust = 1.2, size = 2.8)

## ── Panel G: Gene models ─────────────────────────────────────────────────────
## Draw thin line for transcript body, thick rect for exons, arrows for strand.
n_rows <- max(genes_df$track_row)

#gene_body_h  <- 0.12   # half-height of the exon block
#arrow_spacing <- 15000  # bp between strand direction arrows

## Build arrow positions along each transcript
arrow_pts <- do.call(rbind, lapply(seq_len(nrow(genes_df)), function(i) {
  g  <- genes_df[i, ]
  xs <- seq(g$tx_start, g$tx_end, by = arrow_spacing)
  
  ## Guard: if transcript is shorter than arrow_spacing, place one arrow at midpoint
  if (length(xs) == 0) {
    xs <- (g$tx_start + g$tx_end) / 2
  }
  
  data.frame(
    x         = xs,
    track_row = g$track_row,
    dx        = ifelse(as.character(g$strand) == "+", 1, -1)
  )
}))

p_genes <- ggplot() +
  ## Transcript lines
  geom_segment(data = genes_df,
               aes(x = tx_start, xend = tx_end,
                   y = -track_row, yend = -track_row),
               colour = "#1f4e99", linewidth = 0.5) +
  ## Exon blocks
  geom_rect(data = exons_df,
            aes(xmin = start, xmax = end,
                ymin = -track_row - gene_body_h,
                ymax = -track_row + gene_body_h),
            fill = "#1f4e99") +
  ## Strand arrows
  geom_segment(data = arrow_pts,
               aes(x = x, xend = x + dx * 3000,
                   y = -track_row, yend = -track_row),
               arrow = arrow(length = unit(0.08, "cm"), type = "open"),
               colour = "#1f4e99", linewidth = 0.3) +
  ## Gene name labels
  geom_text(data = genes_df %>% distinct(gene, tx_start, tx_end, track_row),
            aes(x = (tx_start + tx_end) / 2, y = -track_row - 0.45,
                label = gene),
            colour = "#1f4e99", size = 2.8, fontface = "italic") +
  coord_cartesian(xlim = XLIM, clip="off") +
  scale_x_continuous(
    limits = XLIM, expand = c(0, 0),
    labels = function(x) paste0(round(x / 1000), " kb"),
    breaks = pretty(XLIM, n = 6)
  ) +
  scale_y_continuous(
    limits = c(-max(genes_df$track_row) - 0.8, -0.5),
    expand = c(0, 0)
  ) +
  theme_track(show_x = TRUE) +
  theme(axis.line.x  = element_line(),
        axis.ticks.x = element_line(),
        axis.text.x  = element_text(size = 9)) +
  annotate("text", x = REGION_START, y = -1,
           label = "", hjust = 1.05, size = 2.8)


## ── 4. ASSEMBLE WITH patchwork ───────────────────────────────────────────────
## Relative heights: LD arc tall, SNP panels short, ATAC medium, genes medium

#RASA2
rasa2_final_plot <- (
  p_ld       +
  p_proxy    +
  p_sentinel +
  p_e2g      +
  p_enh      +
  p_atac_Bcell +
  p_atac_CD4 +
  p_atac_CD8 +
  p_genes
) +
  plot_layout(
    ncol    = 1,
    heights = c(1.5, 2, 2, 1.5, 5, 1.5, 1.5, 1.5, 3)
  ) &
  theme(plot.margin = margin(1, 80, 1, 80))   # left margin for labels

#TET2
tet2_final_plot <- (
    p_ld       +
    p_proxy    +
    p_sentinel +
    p_e2g      +
    p_enh      +
    p_atac_CLP +
    p_atac_MEP +
    p_atac_Mono +
    p_genes
) +
  plot_layout(
    ncol    = 1,
    heights = c(3, 2, 2, 3, 5, 1.5, 1.5, 1.5, 3)
  ) &
  theme(plot.margin = margin(1, 80, 1, 80))   # left margin for labels

## ── 5. SAVE ──────────────────────────────────────────────────────────────────

#RASA2
ggsave(
  filename = "RASA2_locus_plot.pdf",
  plot     = rasa2_final_plot,
  width    = 14,
  height   = 10,
  units    = "in",
)

ggsave(
  filename = "RASA2_locus_plot.png",
  plot     = rasa2_final_plot,
  width    = 14,
  height   = 10,
  units    = "in",
  dpi      = 200
)

#TET2
ggsave(
  filename = "TET2_locus_plot.pdf",
  plot     = tet2_final_plot,
  width    = 14,
  height   = 10,
  units    = "in",
)

ggsave(
  filename = "TET2_locus_plot.png",
  plot     = tet2_final_plot,
  width    = 14,
  height   = 10,
  units    = "in",
  dpi      = 200
)
