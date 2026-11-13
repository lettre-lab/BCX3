## ============================================================================
## 09.build_ld_extended_annotation.R
##
## Collapse LD buddies onto their index variant.
##
## The unit of analysis stays ONE INDEPENDENT SIGNAL.
## An index variant, a BCX3 sentinel or a MAF-matched null us called
## selected if IT or ANY of its LD buddies passes the threshold.
## Signals and nulls are treated identically, so the Fisher tests keep a valid n
## instead of being inflated by thousands of correlated buddy variants.
##
## LD buddies: TOP-LD R2 >= 0.8 in ANY of AFR / EUR / EAS / SAS, within 1 Mb,
## restricted to variants that also appear in the aDNA selection sumstats so the
## POSTERIOR and Fst arms cover the same variants.
## ============================================================================

suppressMessages({
  library(data.table)
})

setwd("Aug2026")
SEL_FILE <- "selection_sumstats_hg38.tsv.gz"
POST_THR <- 0.99
FST_THR  <- 0.2

## ── 1. genome-wide aDNA posterior, keyed by chr:pos:ref:alt ─────────────────
sel <- fread(SEL_FILE, select = c("ID", "POSTERIOR"), data.table = TRUE)
sel[, ID := sub("^chr", "", ID)]
setnames(sel, "POSTERIOR", "post")
setkey(sel, ID)
cat(sprintf("Selection sumstats: %d variants\n", nrow(sel)))

## ── 2. Fst for every variant we may need ────────────────────────────────────
fst_cols_of <- function(x) grep("^(Fst_Nei|Fst_WC84)", names(x), value = TRUE)

max_fst_of <- function(path) {
  d <- fread(path, data.table = FALSE)
  ## fst_fast.R writes a ready-made max_fst; the older run_fst.R output does not
  if ("max_fst" %in% names(d)) {
    mx <- as.numeric(d$max_fst)
  } else {
    M <- as.matrix(d[, fst_cols_of(d), drop = FALSE]); storage.mode(M) <- "double"
    mx <- matrixStats_rowMax(M)
  }
  data.table(ID = gsub("-", ":", d$variant_id), fst = mx)
}
## rowMax that returns NA (not -Inf) for all-NA rows, without a matrixStats dep
matrixStats_rowMax <- function(M) {
  allna <- rowSums(!is.na(M)) == 0
  M[is.na(M)] <- -Inf
  out <- do.call(pmax, c(lapply(seq_len(ncol(M)), function(j) M[, j]), list(na.rm = TRUE)))
  out[allna] <- NA_real_
  out
}

## The buddy Fst table is the long pole (a ~2.7M-variant gnomAD fetch). Until it
## exists the LD-extended Fst arm CANNOT be computed: falling back to self-only
## Fst would produce an "LD-extended" column identical to the sentinel one and
## silently understate the arm. BUDDY_FST_OK gates it explicitly.
BUDDY_FST <- "gnomad/buddies/fst_results.tsv"
BUDDY_FST_OK <- file.exists(BUDDY_FST)
if (!BUDDY_FST_OK) {
  message("NOTE: ", BUDDY_FST, " not found — the LD-extended Fst arm will be left NA. ",
          "The LD-extended aDNA arm is unaffected (POSTERIOR comes from the selection sumstats).")
}

fst_parts <- list()
for (p in c("../fst_refetch/leads_fst_results.tsv",
            "gnomad/nulls/fst_results.tsv",
            if (BUDDY_FST_OK) BUDDY_FST)) {
  fst_parts[[p]] <- max_fst_of(p)
  cat(sprintf("Fst source %s: %d variants\n", p, nrow(fst_parts[[p]])))
}
fst <- unique(rbindlist(fst_parts), by = "ID")
setkey(fst, ID)
cat(sprintf("Fst table: %d unique variants\n", nrow(fst)))

## ── 3. index set and its LD pairs ───────────────────────────────────────────
sent <- fread("BCX3_Aug2026_sentinels_selection_Fst_compact.txt", data.table = TRUE)
sent[, ID := sub("^chr", "", SNPID)]
nullids <- fread("all_null_variant_ids.txt", data.table = TRUE)
nullids[, ID := sub("^chr", "", ID)]

index <- unique(c(sent$ID, nullids$ID))
cat(sprintf("Index variants: %d (%d sentinel, %d null)\n",
            length(index), uniqueN(sent$ID), uniqueN(nullids$ID)))

keep_buddies <- fread("topld/buddies_in_selection.txt", header = FALSE,
                      col.names = "ID", data.table = TRUE)
setkey(keep_buddies, ID)

pairs <- fread("topld/all_pairs_r08.txt", header = FALSE,
               col.names = c("index_id", "buddy_id", "r2"), data.table = TRUE)
cat(sprintf("LD pairs (R2>=0.8, any population): %d\n", nrow(pairs)))
pairs <- pairs[buddy_id %in% keep_buddies$ID]
cat(sprintf("  after restricting buddies to the selection sumstats: %d\n", nrow(pairs)))

## ── 4. attach per-buddy statistics and collapse to the index variant ────────
## Explicit match() lookups rather than data.table's `.()` join syntax: inside a
## `[ , := ]` j-expression the join key resolves against the wrong frame and
## silently returns the whole right-hand table.
pairs[, post := sel$post[match(buddy_id, sel$ID)]]
pairs[, fst  := fst$fst[match(buddy_id, fst$ID)]]

buddy_agg <- pairs[, .(
  n_buddies       = .N,
  n_buddies_post  = sum(!is.na(post)),
  n_buddies_fst   = sum(!is.na(fst)),
  max_post_buddy  = if (all(is.na(post))) NA_real_ else max(post, na.rm = TRUE),
  max_fst_buddy   = if (all(is.na(fst)))  NA_real_ else max(fst,  na.rm = TRUE)
), by = index_id]
setkey(buddy_agg, index_id)

## ── 5. index-level table ────────────────────────────────────────────────────
ann <- data.table(ID = index)
ann[, max_post_self := sel$post[match(ID, sel$ID)]]
ann[, max_fst_self  := fst$fst[match(ID, fst$ID)]]

ba <- match(ann$ID, buddy_agg$index_id)
ann[, `:=`(
  n_buddies      = buddy_agg$n_buddies[ba],
  n_buddies_post = buddy_agg$n_buddies_post[ba],
  n_buddies_fst  = buddy_agg$n_buddies_fst[ba],
  max_post_buddy = buddy_agg$max_post_buddy[ba],
  max_fst_buddy  = buddy_agg$max_fst_buddy[ba]
)]
ann[is.na(n_buddies),      n_buddies := 0L]
ann[is.na(n_buddies_post), n_buddies_post := 0L]
ann[is.na(n_buddies_fst),  n_buddies_fst := 0L]

pmax_na <- function(a, b) {
  out <- pmax(a, b, na.rm = TRUE)
  out[is.na(a) & is.na(b)] <- NA_real_
  out
}
ann[, max_post_ld := pmax_na(max_post_self, max_post_buddy)]
ann[, max_fst_ld  := if (BUDDY_FST_OK) pmax_na(max_fst_self, max_fst_buddy) else NA_real_]

ann[, `:=`(
  post_assayed_self = !is.na(max_post_self),
  fst_assayed_self  = !is.na(max_fst_self),
  post_assayed_ld   = !is.na(max_post_ld),
  fst_assayed_ld    = !is.na(max_fst_ld),
  high_post_self    = !is.na(max_post_self) & max_post_self >= POST_THR,
  high_fst_self     = !is.na(max_fst_self)  & max_fst_self  >= FST_THR,
  high_post_ld      = !is.na(max_post_ld)   & max_post_ld   >= POST_THR,
  high_fst_ld       = !is.na(max_fst_ld)    & max_fst_ld    >= FST_THR
)]

ann[, is_sentinel := ID %in% sent$ID]

cat("\n── Coverage of the index set ──\n")
cat(sprintf("index variants with >=1 buddy      : %d (%.1f%%)\n",
            sum(ann$n_buddies > 0), 100 * mean(ann$n_buddies > 0)))
cat(sprintf("median buddies per index variant   : %.0f\n", median(ann$n_buddies)))
cat(sprintf("POSTERIOR assayed  self / self+LD  : %d / %d\n",
            sum(ann$post_assayed_self), sum(ann$post_assayed_ld)))
cat(sprintf("Fst assayed        self / self+LD  : %d / %d\n",
            sum(ann$fst_assayed_self), sum(ann$fst_assayed_ld)))
cat(sprintf("high POSTERIOR     self / self+LD  : %d / %d\n",
            sum(ann$high_post_self), sum(ann$high_post_ld)))
cat(sprintf("high Fst           self / self+LD  : %d / %d\n",
            sum(ann$high_fst_self), sum(ann$high_fst_ld)))

fwrite(ann, "ld_extended_index_annotation.txt", sep = "\t")
message("Saved: ld_extended_index_annotation.txt")

fwrite(buddy_agg, "ld_buddy_summary.txt", sep = "\t")
message("Saved: ld_buddy_summary.txt")
