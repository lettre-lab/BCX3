#!/bin/bash
#SBATCH --job-name=fst_valid
#SBATCH --output=logs/fst_valid_%j.out
#SBATCH --error=logs/fst_valid_%j.err
#SBATCH --time=1:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
## ============================================================================
## 08.validate_fst_fast.sh
## Check that the vectorised fst_fast.R reproduces the row-wise run_fst.R by
## re-running it on the previous round's null allele-frequency table and
## comparing against the stored ../fst_refetch/nulls_fst_results.tsv.
## ============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
module add r/4.5.0 2>/dev/null || true

Rscript fst_fast.R ../fst_refetch/nulls_allele_freqs_with_sizes.tsv \
                   logs/validate_nulls_fst_fast.tsv

Rscript -e '
suppressMessages(library(data.table))
new <- fread("logs/validate_nulls_fst_fast.tsv", data.table = FALSE)
old <- fread("../fst_refetch/nulls_fst_results.tsv", data.table = FALSE)
stopifnot(nrow(new) == nrow(old), identical(new$variant_id, old$variant_id))
cols <- grep("^(Fst_|H_T|H_S|N_total)", names(old), value = TRUE)
cat(sprintf("Comparing %d Fst/heterozygosity columns over %d variants\n", length(cols), nrow(old)))
worst <- 0; bad <- character(0)
for (cn in cols) {
  a <- as.numeric(old[[cn]]); b <- as.numeric(new[[cn]])
  if (!identical(is.na(a), is.na(b))) bad <- c(bad, paste0(cn, " (NA pattern)"))
  d <- max(abs(a - b), na.rm = TRUE)
  if (!is.finite(d)) d <- 0
  worst <- max(worst, d)
  if (d > 1e-9) bad <- c(bad, sprintf("%s (max diff %.3g)", cn, d))
}
cat(sprintf("Worst absolute difference across all columns: %.3g\n", worst))
if (length(bad)) { cat("MISMATCHES:\n"); print(bad); quit(status = 1) }
cat("PASS: fst_fast.R reproduces run_fst.R to within 1e-9\n")
'
