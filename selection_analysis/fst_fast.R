## ============================================================================
## Usage: Rscript fst_fast.R <in_allele_freqs.tsv> <out_fst.tsv>
##
## Calculate fst from gnomAD allele frequencies.
##
## A population enters a variant's calculation only when its allele frequency 
## is finite and its sample size is > 0.
## A variant with fewer than two usable populations yields NA.
## ============================================================================

suppressMessages({library(data.table)})

args    <- commandArgs(trailingOnly = TRUE)
infile  <- args[1]
outfile <- args[2]

pop  <- c("AMI","OTH","AFR","SAS","ASJ","FIN","AMR","NFE","EAS")
pcol <- c("afamifloat64","afothfloat64","afafrfloat64","afsasfloat64",
          "afasjfloat64","affinfloat64","afamrfloat64","afnfefloat64",
          "afeasfloat64")
ncol_ <- c("nami","noth","nafr","nsas","nasj","nfin","namr","neur","neas")

df <- fread(infile, data.table = FALSE)
for (cn in c(pcol, ncol_)) if (cn %in% names(df)) df[[cn]] <- suppressWarnings(as.numeric(df[[cn]]))

P <- as.matrix(df[, pcol, drop = FALSE])   # allele frequencies, nvar x 9
N <- as.matrix(df[, ncol_, drop = FALSE])  # sample sizes,      nvar x 9

## usable = finite frequency AND a positive sample size (the original's filter)
M  <- is.finite(P) & is.finite(N) & N > 0
Pz <- P; Pz[!M] <- 0                       # zeroed copies so sums ignore drop-outs
Nz <- N; Nz[!M] <- 0

k    <- rowSums(M)
Ntot <- rowSums(Nz)
ok   <- k >= 2 & Ntot > 0

## ── Nei (1973) global Fst, weighted by sample size ──────────────────────────
pbar <- rowSums(Nz * Pz) / Ntot
H_T  <- 2 * pbar * (1 - pbar)
H_S  <- rowSums(Nz * (2 * Pz * (1 - Pz))) / Ntot
Fst_Nei <- ifelse(H_T > 0, (H_T - H_S) / H_T, NA_real_)

df$Fst_Nei <- ifelse(ok, Fst_Nei, NA_real_)
df$H_T     <- ifelse(ok, H_T,     NA_real_)
df$H_S     <- ifelse(ok, H_S,     NA_real_)
df$N_total <- ifelse(ok, Ntot,    0)

## ── pairwise Nei Fst for all 36 population pairs ────────────────────────────
for (i in 1:(length(pop) - 1)) {
  for (j in (i + 1):length(pop)) {
    keep <- M[, i] & M[, j]
    n1 <- N[, i]; n2 <- N[, j]; p1 <- P[, i]; p2 <- P[, j]
    pb <- (n1 * p1 + n2 * p2) / (n1 + n2)
    ht <- 2 * pb * (1 - pb)
    hs <- (n1 * (2 * p1 * (1 - p1)) + n2 * (2 * p2 * (1 - p2))) / (n1 + n2)
    v  <- (ht - hs) / ht
    v[!keep | !is.finite(ht) | ht <= 0 | !is.finite(hs)] <- NA_real_
    df[[paste0("Fst_Nei_", pop[i], "_", pop[j])]] <- v
  }
}

## ── Weir & Cockerham (1984) theta ───────────────────────────────────────────
nbar <- Ntot / k
s2   <- rowSums(Nz * (Pz - pbar)^2 * M) / ((k - 1) * nbar)
nc   <- (Ntot - rowSums(Nz^2) / Ntot) / (k - 1)
hbar <- rowSums(Nz * (2 * Pz * (1 - Pz))) / (k * nbar)

common <- pbar * (1 - pbar) - ((k - 1) / k) * s2
a <- (nbar / nc) * (s2 - (1 / (nbar - 1)) * (common - hbar / 4))
b <- (nbar / (nbar - 1)) * (common - ((2 * nbar - 1) / (4 * nbar)) * hbar)
cc <- hbar / 2

denom <- a + b + cc
theta <- a / denom
theta[!ok | !is.finite(denom) | denom <= 0] <- NA_real_
df$Fst_WC84 <- theta

## ── project-standard summary: max over global Nei, WC84 and all 36 pairwise ──
fst_cols <- grep("^(Fst_Nei|Fst_WC84)", names(df), value = TRUE)
FM <- as.matrix(df[, fst_cols, drop = FALSE]); storage.mode(FM) <- "double"
allna <- rowSums(!is.na(FM)) == 0
FM[is.na(FM)] <- -Inf
mx <- do.call(pmax, lapply(seq_len(ncol(FM)), function(j) FM[, j]))
mx[allna] <- NA_real_
df$max_fst <- mx
rm(FM); invisible(gc())

## `slim` keeps only the columns downstream scripts read -- the full 38-column
## table is ~1.3 GB for the 2.7M LD buddies and nothing consumes it.
if (length(args) >= 3 && args[3] == "slim") {
  df <- df[, c("variant_id", "Fst_Nei", "Fst_WC84", "max_fst")]
}

fwrite(df, outfile, sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("%s: %d variants, %d with Fst_Nei (mean %.4f), %d with WC84 (mean %.4f)\n",
            outfile, nrow(df), sum(!is.na(df$Fst_Nei)), mean(df$Fst_Nei, na.rm = TRUE),
            sum(!is.na(df$Fst_WC84)), mean(df$Fst_WC84, na.rm = TRUE)))
