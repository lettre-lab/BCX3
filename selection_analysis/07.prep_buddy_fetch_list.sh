#!/bin/bash
#SBATCH --job-name=prep_buddy
#SBATCH --output=logs/prep_buddy_%j.out
#SBATCH --error=logs/prep_buddy_%j.err
#SBATCH --time=3:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
## ============================================================================
## 07.prep_buddy_fetch_list.sh
##
## Work out which LD buddies still need gnomAD v4.1 allele frequencies.
## ============================================================================
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"

SEL=/proj/yunligrp/users/quansun/BCX3/selection_phyloP/introgression/selection_sumstats_hg38.tsv.gz
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
export LC_ALL=C

echo "[1/4] variant ids in the selection sumstats"
zcat "$SEL" | grep -v '^##' | awk -F'\t' 'NR>1 {sub(/^chr/,"",$3); print $3}' \
  | sort -u -S 4G --parallel=4 > "$TMP/sel_ids.txt"
echo "      $(wc -l < "$TMP/sel_ids.txt") variants"

echo "[2/4] buddies restricted to the selection sumstats"
comm -12 topld/unique_buddies.txt "$TMP/sel_ids.txt" > topld/buddies_in_selection.txt
echo "      $(wc -l < topld/unique_buddies.txt) buddies -> $(wc -l < topld/buddies_in_selection.txt) kept"

echo "[3/4] variants whose AFs we already have"
sed 's/-/:/g' gnomad/nulls/ids.txt | sort -u -S 2G > "$TMP/have.txt"
awk -F'\t' 'NR>1 {sub(/^chr/,"",$4); print $4}' BCX3_Aug2026_sentinels_selection_Fst.txt \
  | sort -u >> "$TMP/have.txt"
sort -u -S 2G -o "$TMP/have.txt" "$TMP/have.txt"
echo "      $(wc -l < "$TMP/have.txt") already covered"

echo "[4/4] buddies still to fetch"
comm -23 topld/buddies_in_selection.txt "$TMP/have.txt" > topld/buddies_to_fetch.txt
echo "      $(wc -l < topld/buddies_to_fetch.txt) to fetch"
