#!/bin/bash
#SBATCH --job-name=topld_bud
#SBATCH --output=logs/topld_%A_%a.out
#SBATCH --error=logs/topld_%A_%a.err
#SBATCH --time=4:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --array=1-92
## ============================================================================
## 04.extract_topld_buddies.sh
## Pull every TOP-LD partner with R2 >= 0.8 for the pooled index set
## (BCX3 sentinels + MAF-matched nulls), one array task per (population,
## chromosome). All four TOP-LD populations are queried; a variant counts as an
## LD buddy if it reaches R2 >= 0.8 in ANY population, so the per-population
## outputs are unioned downstream.
## ============================================================================
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"

TOPLD=TOP_LD
POPS=(AFR EUR EAS SAS)
CHRS=({1..22} X)

mkdir -p topld/pairs logs

i=$(( SLURM_ARRAY_TASK_ID - 1 ))
pop=${POPS[$(( i / 23 ))]}
chr=${CHRS[$(( i % 23 ))]}

out="topld/pairs/${pop}_chr${chr}.txt"
idx="topld/index_chr${chr}.txt"
ldgz="${TOPLD}/${pop}/${pop}_chr${chr}_no_filter_0.2_1000000_results/${pop}_chr${chr}_no_filter_0.2_1000000_LD.txt.gz"

if [[ -s "$out.done" ]]; then echo "[skip] $out already complete"; exit 0; fi
if [[ ! -s "$ldgz" ]]; then echo "[ERROR] missing $ldgz" >&2; exit 1; fi
if [[ ! -s "$idx" ]]; then echo "[ERROR] missing $idx" >&2; exit 1; fi

echo "[run] $pop chr$chr  ($(wc -l < "$idx") index variants)"

# Emit both orientations so an index variant is found whether TOP-LD stored it
# as SNP1 or SNP2. A pair where both sides are index variants yields two rows,
# which is correct: each is the other's buddy.
zcat "$ldgz" | awk -v idxf="$idx" '
  BEGIN { while ((getline l < idxf) > 0) idx[l] = 1 }
  FNR == 1 { next }
  ($5 + 0) < 0.8 { next }
  {
    if ($3 in idx) print $3 "\t" $4 "\t" $5
    if ($4 in idx) print $4 "\t" $3 "\t" $5
  }' > "$out"

echo "[done] $out : $(wc -l < "$out") pairs"
touch "$out.done"
