#!/bin/bash
## ============================================================================
## 05.prep_gnomad_chunks.sh <id_list> <tag> [chunk_size]
##
## Split a variant list into per-chromosome position chunks for the remote
## gnomAD v4.1 genome fetch. Each chunk becomes one array task in
## 06.fetch_gnomad.sh.
## ============================================================================
set -euo pipefail
cd "$(dirname "$0")"

IDLIST=$1
TAG=$2
CHUNK=${3:-2000}

DIR="gnomad/${TAG}"
mkdir -p "$DIR/regions" "$DIR/out"
rm -f "$DIR"/regions/chunk.*

# normalise to chr-pos-ref-alt without a "chr" prefix
tr ':' '-' < "$IDLIST" | sed 's/^chr//' | sort -u > "$DIR/ids.txt"
echo "$TAG: $(wc -l < "$DIR/ids.txt") unique variants"

total=0
for chr in {1..22} X; do
  awk -F'-' -v c="$chr" '$1 == c {print "chr"c"\t"$2}' "$DIR/ids.txt" \
    | sort -u -k2,2n > "$DIR/regions/.pos.${chr}"
  n=$(wc -l < "$DIR/regions/.pos.${chr}")
  [[ "$n" -eq 0 ]] && { rm -f "$DIR/regions/.pos.${chr}"; continue; }
  split -d -a 4 -l "$CHUNK" "$DIR/regions/.pos.${chr}" "$DIR/regions/chunk.${chr}."
  rm -f "$DIR/regions/.pos.${chr}"
  total=$(( total + n ))
  echo "  chr${chr}: ${n} positions"
done

ls "$DIR"/regions/chunk.* | sort > "$DIR/chunklist.txt"
echo "$TAG: ${total} unique positions in $(wc -l < "$DIR/chunklist.txt") chunks of up to ${CHUNK}"
