#!/bin/bash
#SBATCH --job-name=assemble_fst
#SBATCH --output=logs/assemble_%j.out
#SBATCH --error=logs/assemble_%j.err
#SBATCH --time=6:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
## ============================================================================
## 10.assemble_fst.sh <tag> [slim]
##
## Turn one completed gnomAD fetch (gnomad/<tag>/out/*.tsv) into an Fst table.
##   1. build_af_tsv.py  -> gnomad/<tag>/allele_freqs_with_sizes.tsv
##   2. fst_fast.R       -> gnomad/<tag>/fst_results.tsv
##
## Pass "slim" for the LD-buddy set so only variant_id + Fst_Nei + Fst_WC84 +
## max_fst are written (the full 38-column table is ~1.3 GB and unused).
##
## Refuses to run unless every chunk has its .done marker, so a partially
## finished array cannot silently produce an incomplete Fst table.
## ============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
module add r/4.5.0 2>/dev/null || true

TAG=${1:?usage: 10.assemble_fst.sh <tag> [slim]}
SLIM=${2:-}
DIR="gnomad/${TAG}"

want=$(wc -l < "$DIR/chunklist.txt")
have=$(ls "$DIR"/out/*.done 2>/dev/null | wc -l)
echo "chunks complete: ${have}/${want}"
if [[ "$have" -ne "$want" ]]; then
  echo "[ABORT] ${TAG}: $(( want - have )) chunks still missing; resubmit 06.fetch_gnomad.sh" >&2
  exit 1
fi

echo "[1/2] assembling allele-frequency table"
python3 build_af_tsv.py "$DIR/ids.txt" "$DIR/out" "$DIR/allele_freqs_with_sizes.tsv"

echo "[2/2] computing Fst"
Rscript fst_fast.R "$DIR/allele_freqs_with_sizes.tsv" "$DIR/fst_results.tsv" $SLIM

echo "[done] $DIR/fst_results.tsv"
