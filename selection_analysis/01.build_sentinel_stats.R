## ============================================================================
## 01.build_sentinel_stats.R
##
## Build the Aug-2026 sentinel-level file carrying aDNA selection statistics and
## population Fst for the NEW BCX3 sentinel list.
## ============================================================================

suppressMessages({
  library(data.table)
  library(dplyr)
  library(readr)
})

setwd("Aug2026")

NEW_FILE  <- "BCX3_FINAL_sentinel_list_Aug6.txt"
OLD_COMB  <- "../BCX3_FINAL_lead_vars_selection_Fst.txt"
REFETCH   <- "../fst_refetch/leads_fst_results.tsv"

## ── 1. new sentinel list ─────────────────────────────────────────────────────
new <- fread(NEW_FILE, sep = "\t", quote = "\"", data.table = FALSE)
n_raw <- nrow(new)
new <- new[!is.na(new$Phenotype) & new$Phenotype != "", ]
cat(sprintf("New sentinel file: %d raw rows -> %d real rows (%d blank filler rows dropped)\n",
            n_raw, nrow(new), n_raw - nrow(new)))
cat(sprintf("  unique variants: %d ; traits: %d\n",
            length(unique(new$SNPID)), length(unique(new$Phenotype))))
stopifnot(!any(duplicated(new$UniqueID)))

## ── 2. carry over selection + AGV + FAVOR Fst from the previous combined file ─
old <- fread(OLD_COMB, sep = "\t", data.table = FALSE)

## everything from column CHROM onwards is the annotation appended previously;
## columns 1:28 are the old sentinel table, which the new file supersedes.
sel_start <- which(names(old) == "CHROM")
carry     <- old[, c(which(names(old) == "UniqueID"), sel_start:ncol(old))]

## disambiguate the FAVOR AF/Fst block before joining the v4.1 block, otherwise
## the two blocks collide on identical column names (Fst_Nei, afafrfloat64, ...)
favor_cols <- grep("^(af.*float64|ntotal|nami|noth|nafr|nsas|nasj|nfin|namr|neur|neas|Fst_.*|H_T|H_S|N_total)$",
                   names(carry), value = TRUE)
stopifnot(length(favor_cols) > 40)
names(carry)[match(favor_cols, names(carry))] <- paste0(favor_cols, "_favor")

m <- match(new$UniqueID, carry$UniqueID)
cat(sprintf("Matched to previous combined file: %d / %d\n", sum(!is.na(m)), nrow(new)))
stopifnot(all(!is.na(m)))
comb <- bind_cols(new, carry[m, setdiff(names(carry), "UniqueID"), drop = FALSE])

## ── 3. join the gnomAD v4.1 refetched Fst (primary) ──────────────────────────
ref <- fread(REFETCH, data.table = FALSE)
comb$variant_id <- gsub(":", "-", comb$SNPID)
m2 <- match(comb$variant_id, ref$variant_id)
cat(sprintf("Matched to gnomAD v4.1 refetch: %d / %d\n", sum(!is.na(m2)), nrow(comb)))
comb <- bind_cols(comb, ref[m2, setdiff(names(ref), "variant_id"), drop = FALSE])

## ── 4. max_fst for both Fst versions ─────────────────────────────────────────
max_over <- function(df, cols) {
  M <- as.matrix(df[, cols, drop = FALSE])
  storage.mode(M) <- "double"
  out <- suppressWarnings(apply(M, 1, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)))
  out
}

fst_cols_favor <- grep("^Fst_.*_favor$", names(comb), value = TRUE)
fst_cols_v41   <- grep("^Fst_", names(comb), value = TRUE)
fst_cols_v41   <- setdiff(fst_cols_v41, fst_cols_favor)
stopifnot(length(fst_cols_v41) == 38, length(fst_cols_favor) == 38)

cat(sprintf("Fst columns: v4.1 = %d, FAVOR = %d\n",
            length(fst_cols_v41), length(fst_cols_favor)))

comb$max_fst       <- max_over(comb, fst_cols_v41)
comb$max_fst_favor <- max_over(comb, fst_cols_favor)

## ── 5. summary + write ───────────────────────────────────────────────────────
cat(sprintf("\nCoverage of the %d sentinel x trait rows:\n", nrow(comb)))
cat(sprintf("  aDNA POSTERIOR      : %d (%.1f%%)\n",
            sum(!is.na(comb$POSTERIOR)), 100 * mean(!is.na(comb$POSTERIOR))))
cat(sprintf("  Fst  (gnomAD v4.1)  : %d (%.1f%%)\n",
            sum(!is.na(comb$max_fst)), 100 * mean(!is.na(comb$max_fst))))
cat(sprintf("  Fst  (FAVOR v3.0)   : %d (%.1f%%)\n",
            sum(!is.na(comb$max_fst_favor)), 100 * mean(!is.na(comb$max_fst_favor))))
cat(sprintf("  POSTERIOR >= 0.99   : %d\n", sum(comb$POSTERIOR >= 0.99, na.rm = TRUE)))
cat(sprintf("  max_fst   >= 0.2    : %d\n", sum(comb$max_fst   >= 0.2,  na.rm = TRUE)))

cat("\nUpdated_Status:\n"); print(table(comb$Updated_Status, useNA = "ifany"))
cat("\nSignals per trait:\n"); print(table(comb$Phenotype))

write_tsv(comb, "BCX3_Aug2026_sentinels_selection_Fst.txt")
message("Saved: BCX3_Aug2026_sentinels_selection_Fst.txt")

comb %>% filter(!is.na(POSTERIOR), POSTERIOR >= 0.99) %>%
  write_tsv("BCX3_Aug2026_sentinels_selection_Fst_Post0.99.txt")
message("Saved: BCX3_Aug2026_sentinels_selection_Fst_Post0.99.txt")

## compact companion table for downstream scripts / sharing
comb %>%
  transmute(Phenotype, LocusID2, SNPID, UniqueID, rsid,
            CHR = `CHR(hg38)`, POS = `POS(hg38)`, Allele1, Allele2,
            Freq.Allele1, MinFreq, MaxFreq, P = `P-value.uncond`,
            Updated_Status, Class, VariantAnnotation, NearbyGenes,
            ExonCategory, variant_id,
            AF_selection = AF, POSTERIOR, FDR_selection = FDR, X, P_X, S,
            AGV_rsID,
            Fst_Nei, Fst_WC84, max_fst,
            Fst_Nei_favor = Fst_Nei_favor, Fst_WC84_favor = Fst_WC84_favor,
            max_fst_favor,
            high_aDNA = !is.na(POSTERIOR) & POSTERIOR >= 0.99,
            high_Fst  = !is.na(max_fst)   & max_fst   >= 0.2) %>%
  write_tsv("BCX3_Aug2026_sentinels_selection_Fst_compact.txt")
message("Saved: BCX3_Aug2026_sentinels_selection_Fst_compact.txt")
