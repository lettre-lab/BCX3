#!/bin/bash
## ============================================================================
## 03.prep_index_ids.sh
## Build the per-chromosome "index variant" lists that the TOP-LD scan looks up.
## ============================================================================
set -euo pipefail
cd "$(dirname "$0")"

mkdir -p topld

SENT=BCX3_Aug2026_sentinels_selection_Fst.txt
NULLS=all_null_variant_ids.txt

# sentinel SNPID and null ID are both "chr:pos:ref:alt" without a "chr" prefix
awk -F'\t' 'NR>1{print $4}' "$SENT"  | sed 's/^chr//' >  topld/.all_index_ids.tmp
awk -F'\t' 'NR>1{print $2}' "$NULLS" | sed 's/^chr//' >> topld/.all_index_ids.tmp

sort -u topld/.all_index_ids.tmp > topld/all_index_ids.txt
rm -f topld/.all_index_ids.tmp
echo "Total unique index variants: $(wc -l < topld/all_index_ids.txt)"

for chr in {1..22} X; do
  awk -F':' -v c="$chr" '$1 == c { print $2":"$3":"$4 }' topld/all_index_ids.txt \
    | sort -u > "topld/index_chr${chr}.txt"
  echo "chr${chr}: $(wc -l < "topld/index_chr${chr}.txt")"
done
