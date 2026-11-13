#!/bin/bash
## ============================================================================
## LocusZoom (hg38) regional plots for the highlight loci, one per trait,
## with LD coloring from TOP-LD EUR (Figure 1h). Example loci:
##
##   CARMIL2/RLTPR  rs117556162  chr16:67646903   trait LYM
##   SLC39A8        rs13107325   chr4:102267552   traits HCT HGB RBC
##   MTARC1/MARC1   rs2642438    chr1:220796686   trait PLT
##
## Steps per (trait, locus):
##   1. Extract the region [pos +/- FLANK] from the GWAS .tbl and reformat the
##      MarkerName (CHR:POS:REF:ALT) to chrN:POS, keeping the min p-value per
##      position. This is the LocusZoom "metal" input.
##   2. Run locuszoom with --build hg38 and the TOP-LD user --ld file.
##
## Prereq:  module load locuszoom/1.4   and   run extract_topld.sh first.
## ============================================================================
set -euo pipefail

module load locuszoom/1.4 2>/dev/null || true

GWASDIR=unconditional/meta_2025
LDDIR=highlight_loci/ld
OUTDIR=highlight_loci/locuszoom
FLANK=${FLANK:-250000}          # must match (or be <=) the flank used in extract_topld.sh
mkdir -p "$OUTDIR/metal"

## locus_id  gene  chr  pos  refsnp_rsid  "trait1 trait2 ..."
LOCI=(
  "carmil2 CARMIL2-RLTPR 16 67646903 rs117556162 LYM"
  "slc39a8 SLC39A8       4  102267552 rs13107325 HCT HGB RBC"
  "mtarc1  MTARC1-MARC1  1  220796686 rs2642438  PLT"
)

flank_kb=$(( FLANK / 1000 ))

for rec in "${LOCI[@]}"; do
  arr=($rec)
  locus="${arr[0]}"; gene="${arr[1]}"; chr="${arr[2]}"; pos="${arr[3]}"; rsid="${arr[4]}"
  traits=("${arr[@]:5}")
  lo=$(( pos - FLANK )); hi=$(( pos + FLANK ))
  refmarker="chr${chr}:${pos}"
  ldfile="$LDDIR/ld_${locus}_chr${chr}_${pos}_EUR.txt"

  if [[ ! -s "$ldfile" ]]; then
    echo "[SKIP LOCUS] LD file $ldfile not found. Run 11.extract_topld.sh first (locuszoom needs an LD source)." >&2
    continue
  fi
  ld_abs="$(realpath "$ldfile")"

  for trait in "${traits[@]}"; do
    tbl="$GWASDIR/BCX3_${trait}_uncond_meta_FE_0411251.tbl"
    if [[ ! -s "$tbl" ]]; then echo "[ERROR] missing $tbl" >&2; continue; fi

    metal="$OUTDIR/metal/${trait}_${locus}_chr${chr}_${pos}.metal"
    if [[ ! -s "$metal" ]]; then
      echo "[extract] $trait $locus  region chr${chr}:${lo}-${hi}  from $(basename "$tbl")"
      printf "MarkerName\tP-value\n" > "$metal"
      # MarkerName = CHR:POS:REF:ALT (col1); P-value = col10. Keep min p per chrN:POS.
      grep "^${chr}:" "$tbl" | awk -F'\t' -v chr="$chr" -v lo="$lo" -v hi="$hi" '
        { n=split($1,a,":"); p=a[2]+0
          if (p<lo || p>hi) next
          m="chr" chr ":" p
          pv=$10+0
          if (!(m in best) || pv<best[m]) best[m]=pv
        }
        END{ for (m in best) printf "%s\t%g\n", m, best[m] }
      ' >> "$metal"
      echo "[extract] $(( $(wc -l < "$metal") - 1 )) markers -> $metal"
    else
      echo "[skip extract] $metal exists"
    fi

    # ---- run locuszoom ----
    # Resolve absolute paths BEFORE the subshell cd (realpath is relative to cwd).
    metal_abs="$(realpath "$metal")"
    prefix="${trait}_${gene}_${rsid}"
    echo "[locuszoom] $prefix  ref=$refmarker  flank=${flank_kb}kb"
    ( cd "$OUTDIR" && \
      locuszoom \
        --metal "$metal_abs" \
        --markercol MarkerName --pvalcol P-value --delim tab \
        --refsnp "$refmarker" \
        --flank "${flank_kb}kb" \
        --build hg38 \
        --ld "$ld_abs" --ld-measure rsquare \
        --prefix "$prefix" \
        --plotonly --no-date \
        title="${gene}  ${trait}  (${rsid}, chr${chr}:${pos})" \
        signifLine="7.30103" signifLineColor="grey50" \
      2>&1 | sed 's/^/    /' ) || echo "[WARN] locuszoom failed for $prefix" >&2
  done
done

echo "Done. PDFs are in $OUTDIR/ (prefixed *_${flank_kb}kb or refsnp-named)."
