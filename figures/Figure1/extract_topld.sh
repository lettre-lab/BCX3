#!/bin/bash
## ============================================================================
## Extract per-locus EUR LD (from TOP-LD, hg38) for the highlight loci and write
## a LocusZoom user --ld file:  columns  "snp1 snp2 dprime rsquare"
##
## Markers are named chrN:POS so LocusZoom's parse1000G() resolves them directly
## (no rsID lookup needed) and they match the chrN:POS metal MarkerNames.
##
## TOP-LD LD file columns (per chromosome, pairs within <=1Mb):
##   1 SNP1(pos)  2 SNP2(pos)  3 Uniq_ID_1(pos:ref:alt)  4 Uniq_ID_2
##   5 R2         6 Dprime     7 +/-corr
## ============================================================================

set -eu

TOPLD=TOP_LD/LDscore
OUTDIR=highlight_loci/ld
FLANK=${FLANK:-250000}          # +/- bp around lead variant (<=500kb: within TOP-LD 1Mb window)
mkdir -p "$OUTDIR"

## locus_id  chr  pos  uniqID(pos:ref:alt)
LOCI=(
  "carmil2 16 67646903 67646903:G:A"
  "slc39a8 4  102267552 102267552:C:T"
  "mtarc1  1  220796686 220796686:A:G"
)

for rec in "${LOCI[@]}"; do
  read -r locus chr pos uid <<< "$rec"
  out="$OUTDIR/ld_${locus}_chr${chr}_${pos}_EUR.txt"
  if [[ -s "$out" ]]; then
    echo "[skip] $out already exists ($(wc -l < "$out") lines)"; continue
  fi
  ldgz="$TOPLD/EUR_chr${chr}_MAC6_no_filter_0.001_1000000_results/EUR_chr${chr}_MAC6_no_filter_0.001_1000000_LD.txt.gz"
  if [[ ! -s "$ldgz" ]]; then echo "[ERROR] missing $ldgz" >&2; exit 1; fi

  lo=$(( pos - FLANK )); hi=$(( pos + FLANK ))
  echo "[run] $locus chr${chr}:${pos}  window ${lo}-${hi}  from $(basename "$ldgz")"

  echo "snp1 snp2 dprime rsquare" > "$out"
  zcat "$ldgz" | awk -v uid="$uid" -v pos="$pos" -v chr="$chr" -v lo="$lo" -v hi="$hi" '
    NR==1 { next }                       # header: SNP1 SNP2 Uniq_ID_1 Uniq_ID_2 R2 Dprime corr
    $1 > pos { exit }                    # sorted by SNP1; no lead-containing pair beyond this
    {
      partner = ""
      if ($3 == uid)      partner = $2   # lead is SNP1 -> partner is SNP2
      else if ($4 == uid) partner = $1   # lead is SNP2 -> partner is SNP1
      if (partner == "") next
      if (partner < lo || partner > hi) next
      # snp1=lead, snp2=partner ; dprime=col6, rsquare=col5
      printf "chr%s:%s chr%s:%s %s %s\n", chr, pos, chr, partner, $6, $5
    }
  ' >> "$out"

  n=$(( $(wc -l < "$out") - 1 ))
  echo "[done] $out : $n LD partners"
done
echo "All LD files written to $OUTDIR/"
