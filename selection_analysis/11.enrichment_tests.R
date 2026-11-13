## ============================================================================
## 11.enrichment_tests.R
##
## Per-trait enrichment of BCX3 sentinels over MAF-matched nulls, for
##   aDNA selection : POSTERIOR >= 0.99
##   population Fst : max Fst >= 0.2   (Nei global + WC84 + 36 pairwise, gnomAD v4.1)
##
## Three arms, run for both statistics:
##   "sentinel"     the index variant's own statistic
##   "LD-extended"  the index variant OR any TOP-LD buddy (R2 >= 0.8 in ANY of
##                  AFR/EUR/EAS/SAS, within 1 Mb) passes the threshold
##   "LD-adjusted"  the same, stratified by buddy count (CMH) -- THE ARM TO
##                  INTERPRET, see the buddy-count note further down
## ============================================================================

suppressMessages({
  library(data.table)
  library(dplyr)
  library(readr)
})

setwd("Aug2026")

POST_THR <- 0.99
FST_THR  <- 0.2

## ── inputs ──────────────────────────────────────────────────────────────────
ann <- fread("ld_extended_index_annotation.txt", data.table = FALSE)
setDT(ann); setkey(ann, ID)

sent <- fread("BCX3_Aug2026_sentinels_selection_Fst_compact.txt", data.table = TRUE)
sent[, ID := sub("^chr", "", SNPID)]
nullids <- fread("all_null_variant_ids.txt", data.table = TRUE)
nullids[, ID := sub("^chr", "", ID)]

## long table: one row per (trait, index variant, group)
long <- rbind(
  sent[, .(Phenotype, ID, grp = "BCX3")],
  nullids[, .(Phenotype = Trait, ID, grp = "Null")]
)
long <- merge(long, ann, by = "ID", all.x = TRUE, sort = FALSE)

traits <- sort(unique(sent$Phenotype))
cat(sprintf("Signals: %d trait x variant rows | Nulls: %d\n",
            sum(long$grp == "BCX3"), sum(long$grp == "Null")))

## ── one Fisher test ─────────────────────────────────────────────────────────
run_fisher <- function(d, hit_col, assay_col, arm, stat, scope) {
  d <- d[!is.na(d[[assay_col]]) & d[[assay_col]], ]
  bx <- d[d$grp == "BCX3", ][[hit_col]]
  nl <- d[d$grp == "Null", ][[hit_col]]
  if (length(bx) < 1 || length(nl) < 1) return(NULL)

  bx_hi <- sum(bx); bx_lo <- length(bx) - bx_hi
  nl_hi <- sum(nl); nl_lo <- length(nl) - nl_hi
  mat <- matrix(c(bx_hi, bx_lo, nl_hi, nl_lo), nrow = 2,
                dimnames = list(c("BCX3", "Null"), c("High", "Low")))
  ft <- tryCatch(fisher.test(mat), error = function(e) NULL)
  if (is.null(ft)) return(NULL)

  data.frame(
    arm = arm, statistic = stat, scope = scope,
    n_signal = length(bx), n_signal_high = bx_hi,
    pct_signal = 100 * bx_hi / length(bx),
    n_null = length(nl), n_null_high = nl_hi,
    pct_null = 100 * nl_hi / length(nl),
    OR = as.numeric(ft$estimate),
    CI_lower = ft$conf.int[1], CI_upper = ft$conf.int[2],
    p_value = ft$p.value,
    stringsAsFactors = FALSE
  )
}

## ── buddy-count strata ──────────────────────────────────────────────────────
## The "LD-adjusted" arm is stratified by buddy count (Cochran-Mantel-Haenszel),
## so signals and nulls are only ever contrasted within a shared buddy-count band.
## "LD-extended" arm is retained only to show the size of the bias.

BUDDY_BREAKS <- c(-1, 0, 4, 9, 19, 49, 99, Inf)
long$buddy_bin <- cut(long$n_buddies, breaks = BUDDY_BREAKS,
                      labels = c("0", "1-4", "5-9", "10-19", "20-49", "50-99", "100+"))

cat("\n── Buddy-count balance (the reason the adjusted arm exists) ──\n")
print(long %>% group_by(grp) %>%
        summarise(n = n(), mean_buddies = mean(n_buddies), median_buddies = median(n_buddies),
                  pct_with_buddy = 100 * mean(n_buddies > 0), .groups = "drop") %>%
        as.data.frame(), digits = 3)
cat("\nIndex variants per buddy-count stratum:\n")
print(table(long$buddy_bin, long$grp))

run_cmh <- function(d, hit_col, assay_col, arm, stat, scope) {
  d <- d[!is.na(d[[assay_col]]) & d[[assay_col]], ]
  d <- d[!is.na(d$buddy_bin), ]
  if (!nrow(d)) return(NULL)

  tab <- table(factor(d$grp, levels = c("BCX3", "Null")),
               factor(d[[hit_col]], levels = c(TRUE, FALSE)),
               d$buddy_bin)
  ## keep only strata that carry both groups and both outcomes
  keep <- apply(tab, 3, function(m) all(rowSums(m) > 0) && all(colSums(m) > 0))
  if (!any(keep)) return(NULL)
  tab <- tab[, , keep, drop = FALSE]
  ## as double: the Robins-Breslow-Greenland variance multiplies three cell
  ## counts, which silently overflows R's 32-bit integers at this sample size
  ## and returns an NA confidence interval.
  tab <- array(as.double(tab), dim = dim(tab), dimnames = dimnames(tab))

  ct <- tryCatch(mantelhaen.test(tab, exact = FALSE, correct = FALSE),
                 error = function(e) NULL)
  if (is.null(ct)) return(NULL)

  bx <- d[d$grp == "BCX3", ][[hit_col]]
  nl <- d[d$grp == "Null", ][[hit_col]]
  data.frame(
    arm = arm, statistic = stat, scope = scope,
    n_signal = length(bx), n_signal_high = sum(bx),
    pct_signal = 100 * mean(bx),
    n_null = length(nl), n_null_high = sum(nl),
    pct_null = 100 * mean(nl),
    OR = as.numeric(ct$estimate),
    CI_lower = ct$conf.int[1], CI_upper = ct$conf.int[2],
    p_value = ct$p.value,
    n_strata = dim(tab)[3],
    stringsAsFactors = FALSE
  )
}

## ── all arms x statistics x scopes ──────────────────────────────────────────
specs <- list(
  list(arm = "sentinel",    stat = "aDNA_POSTERIOR", hit = "high_post_self", assay = "post_assayed_self", test = "fisher"),
  list(arm = "LD-extended", stat = "aDNA_POSTERIOR", hit = "high_post_ld",   assay = "post_assayed_ld",   test = "fisher"),
  list(arm = "LD-adjusted", stat = "aDNA_POSTERIOR", hit = "high_post_ld",   assay = "post_assayed_ld",   test = "cmh"),
  list(arm = "sentinel",    stat = "Fst",            hit = "high_fst_self",  assay = "fst_assayed_self",  test = "fisher"),
  list(arm = "LD-extended", stat = "Fst",            hit = "high_fst_ld",    assay = "fst_assayed_ld",    test = "fisher"),
  list(arm = "LD-adjusted", stat = "Fst",            hit = "high_fst_ld",    assay = "fst_assayed_ld",    test = "cmh")
)

rows <- list()
for (s in specs) {
  f <- if (s$test == "cmh") run_cmh else run_fisher
  d_all <- as.data.frame(long)
  rows[[length(rows) + 1]] <- f(d_all, s$hit, s$assay, s$arm, s$stat, "Overall")
  for (tr in traits) {
    rows[[length(rows) + 1]] <- f(d_all[d_all$Phenotype == tr, ],
                                  s$hit, s$assay, s$arm, s$stat, tr)
  }
}

res <- bind_rows(rows) %>%
  group_by(arm, statistic) %>%
  mutate(FDR = {
    p <- p_value; p[scope == "Overall"] <- NA_real_
    out <- rep(NA_real_, length(p)); idx <- !is.na(p)
    out[idx] <- p.adjust(p[idx], method = "BH"); out
  }) %>%
  ungroup() %>%
  mutate(threshold = ifelse(statistic == "aDNA_POSTERIOR", POST_THR, FST_THR))

cat("\n====== Overall enrichment ======\n")
print(as.data.frame(res %>% filter(scope == "Overall") %>%
        select(arm, statistic, n_signal, pct_signal, n_null, pct_null,
               OR, CI_lower, CI_upper, p_value)), digits = 3)

cat("\n====== Per-trait enrichment ======\n")
print(as.data.frame(res %>% filter(scope != "Overall") %>%
        select(arm, statistic, scope, n_signal, pct_signal, pct_null, OR, p_value, FDR)),
      digits = 3)

write_tsv(res, "enrichment_results.txt")
message("Saved: enrichment_results.txt")

## raw 2x2 counts, so every reported OR can be traced back
res %>%
  transmute(arm, statistic, scope,
            signal_high = n_signal_high, signal_low = n_signal - n_signal_high,
            null_high = n_null_high,     null_low = n_null - n_null_high,
            OR, p_value, FDR) %>%
  write_tsv("enrichment_2x2_tables.txt")
message("Saved: enrichment_2x2_tables.txt")

## ── Fst distribution comparison (Wilcoxon, one-sided BCX3 > null) ───────────
dist_one <- function(d, val_col, arm, scope) {
  bx <- d[d$grp == "BCX3", ][[val_col]]; bx <- bx[!is.na(bx)]
  nl <- d[d$grp == "Null", ][[val_col]]; nl <- nl[!is.na(nl)]
  if (length(bx) < 2 || length(nl) < 2) return(NULL)
  wt <- wilcox.test(bx, nl, alternative = "greater")
  data.frame(arm = arm, scope = scope,
             n_signal = length(bx), n_null = length(nl),
             median_signal = median(bx), median_null = median(nl),
             mean_signal = mean(bx), mean_null = mean(nl),
             q90_signal = quantile(bx, 0.9), q90_null = quantile(nl, 0.9),
             p_greater = wt$p.value, stringsAsFactors = FALSE)
}

drows <- list()
for (a in c("sentinel", "LD-extended")) {
  vc <- if (a == "sentinel") "max_fst_self" else "max_fst_ld"
  d_all <- as.data.frame(long)
  drows[[length(drows) + 1]] <- dist_one(d_all, vc, a, "Overall")
  for (tr in traits) {
    drows[[length(drows) + 1]] <- dist_one(d_all[d_all$Phenotype == tr, ], vc, a, tr)
  }
}

dist_res <- bind_rows(drows) %>%
  group_by(arm) %>%
  mutate(FDR = {
    p <- p_greater; p[scope == "Overall"] <- NA_real_
    out <- rep(NA_real_, length(p)); idx <- !is.na(p)
    out[idx] <- p.adjust(p[idx], method = "BH"); out
  }) %>% ungroup()

cat("\n====== Fst distribution (Wilcoxon, BCX3 > null) ======\n")
print(as.data.frame(dist_res %>% select(arm, scope, median_signal, median_null,
                                        mean_signal, mean_null, p_greater, FDR)),
      digits = 3)

write_tsv(dist_res, "fst_distribution_comparison.txt")
message("Saved: fst_distribution_comparison.txt")
