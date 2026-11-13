## ============================================================================
## 02.draw_maf_matched_nulls.R
##
## Draw MAF-matched null variants for each trait, 10 nulls per sentinel.
## ============================================================================

suppressMessages({
  library(data.table)
  library(dplyr)
  library(readr)
})

setwd("Aug2026")
set.seed(20260803)

NULL_RATIO <- 10
SEL_FILE   <- "selection_sumstats_hg38.tsv.gz"

## MAF bins: rare end split four ways, common end split seven ways.
MAF_BREAKS <- c(0, 0.0025, 0.005, 0.0075, 0.01, 0.02, 0.05,
                0.1, 0.2, 0.3, 0.4, 0.5)

dir.create("nulls", showWarnings = FALSE)

## ── 1. genome-wide pool ──────────────────────────────────────────────────────
sel <- fread(SEL_FILE, data.table = FALSE)
sel$ID <- gsub("^chr", "", sel$ID)
## drop alt/decoy contigs; keep chr1-22 + X
main_chr <- c(as.character(1:22), "X")
sel <- sel[sub(":.*", "", sel$ID) %in% main_chr, ]
sel$MAF <- pmin(sel$AF, 1 - sel$AF)
cat(sprintf("Genome-wide pool: %d variants on chr1-22,X\n", nrow(sel)))

## ── 2. sentinels + their bin assignment ──────────────────────────────────────
sent <- fread("BCX3_Aug2026_sentinels_selection_Fst.txt", data.table = FALSE)
sent$maf_sel <- pmin(sent$AF, 1 - sent$AF)                      # selection-file AF
sent$maf_bcx <- pmin(sent$Freq.Allele1, 1 - sent$Freq.Allele1)  # BCX3 meta fallback
sent$maf_match <- ifelse(is.na(sent$maf_sel), sent$maf_bcx, sent$maf_sel)
sent$maf_source <- ifelse(is.na(sent$maf_sel), "BCX3_meta", "selection_AF")
cat(sprintf("Sentinels: %d rows; MAF source = selection_AF for %d, BCX3_meta for %d\n",
            nrow(sent), sum(sent$maf_source == "selection_AF"),
            sum(sent$maf_source == "BCX3_meta")))

bin_of <- function(x) cut(x, breaks = MAF_BREAKS, include.lowest = TRUE)
sent$maf_bin <- bin_of(sent$maf_match)
sel$maf_bin  <- bin_of(sel$MAF)

cat("\nPool size per MAF bin:\n"); print(table(sel$maf_bin, useNA = "ifany"))
cat("\nSentinel rows per MAF bin:\n"); print(table(sent$maf_bin, useNA = "ifany"))

## exclude BCX3 sentinels themselves from the null pool
sentinel_ids <- unique(gsub("^chr", "", sent$SNPID))
pool <- sel[!sel$ID %in% sentinel_ids & !is.na(sel$maf_bin), ]
cat(sprintf("\nNull pool after removing %d sentinel variants: %d\n",
            length(sentinel_ids), nrow(pool)))

pool_by_bin <- split(seq_len(nrow(pool)), pool$maf_bin)

## ── 3. per-trait draw ────────────────────────────────────────────────────────
traits <- sort(unique(sent$Phenotype))
all_ids <- list()
summ    <- list()

for (trait in traits) {
  st <- sent %>% filter(Phenotype == trait)
  need <- table(factor(st$maf_bin, levels = levels(sent$maf_bin))) * NULL_RATIO

  idx <- unlist(lapply(names(need), function(b) {
    k <- need[[b]]
    if (k == 0) return(integer(0))
    avail <- pool_by_bin[[b]]
    if (is.null(avail) || length(avail) == 0) {
      warning(sprintf("%s: MAF bin %s has %d needed but empty pool", trait, b, k))
      return(integer(0))
    }
    if (length(avail) <= k) avail else sample(avail, k)
  }))

  nl <- pool[idx, ]
  write_tsv(nl, file.path("nulls", paste0("null_vars_", trait, ".txt")))

  all_ids[[trait]] <- data.frame(Trait = trait, ID = nl$ID, MAF = nl$MAF,
                                 maf_bin = as.character(nl$maf_bin),
                                 stringsAsFactors = FALSE)

  summ[[trait]] <- data.frame(
    Phenotype  = trait,
    maf_bin    = names(need),
    n_signal   = as.integer(need) / NULL_RATIO,
    n_null_req = as.integer(need),
    n_null_got = as.integer(table(factor(nl$maf_bin, levels = names(need)))),
    stringsAsFactors = FALSE
  )
  message(sprintf("%s: %d signals -> %d nulls", trait, nrow(st), nrow(nl)))
}

ids <- bind_rows(all_ids)
write_tsv(ids, "all_null_variant_ids.txt")
writeLines(sort(unique(gsub(":", "-", ids$ID))), "all_null_unique_ids.txt")

summary_tab <- bind_rows(summ)
write_tsv(summary_tab, "null_maf_matching_summary.txt")

cat(sprintf("\nTotal null trait x variant rows: %d\n", nrow(ids)))
cat(sprintf("Unique null variants: %d\n", length(unique(ids$ID))))
short <- summary_tab %>% filter(n_null_got < n_null_req)
if (nrow(short)) { cat("\nBins where the pool could not supply the full 10:1 draw:\n"); print(short) }

## sanity check: signal vs null MAF distribution, overall
cat("\nMAF distribution check (all traits pooled):\n")
print(rbind(signal = summary(sent$maf_match), null = summary(ids$MAF)))

message("Saved: nulls/null_vars_<TRAIT>.txt, all_null_variant_ids.txt, all_null_unique_ids.txt")
