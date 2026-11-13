#!/bin/bash
#SBATCH --job-name=gnomad_af
#SBATCH --output=logs/gnomad_%A_%a.out
#SBATCH --error=logs/gnomad_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=3G
#SBATCH --cpus-per-task=1
## ============================================================================
## 06.fetch_gnomad.sh   (submit with --array and TAG in the environment)
##
## Fetch per-population AC/AN from the gnomAD v4.1 genome sites VCFs for one
## chunk of positions. Resumable: a chunk that already produced a .done marker
## is skipped, so the array can be resubmitted after partial failures.
## ============================================================================
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"

: "${TAG:?set TAG (e.g. TAG=nulls)}"
DIR="gnomad/${TAG}"
module load bcftools 2>/dev/null || true

BASE="https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/vcf/genomes"
FMT='%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC_ami\t%INFO/AN_ami\t%INFO/AC_remaining\t%INFO/AN_remaining\t%INFO/AC_afr\t%INFO/AN_afr\t%INFO/AC_sas\t%INFO/AN_sas\t%INFO/AC_asj\t%INFO/AN_asj\t%INFO/AC_fin\t%INFO/AN_fin\t%INFO/AC_amr\t%INFO/AN_amr\t%INFO/AC_nfe\t%INFO/AN_nfe\t%INFO/AC_eas\t%INFO/AN_eas\t%INFO/AC\t%INFO/AN\n'

chunk=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$DIR/chunklist.txt")
[[ -z "$chunk" ]] && { echo "no chunk for task $SLURM_ARRAY_TASK_ID"; exit 0; }

name=$(basename "$chunk")           # chunk.<CHR>.NNNN
chr=$(echo "$name" | cut -d. -f2)
out="$DIR/out/${name}.tsv"

if [[ -f "${out}.done" ]]; then echo "[skip] $out"; exit 0; fi

URL="$BASE/gnomad.genomes.v4.1.sites.chr${chr}.vcf.bgz"
echo "[run] $name  ($(wc -l < "$chunk") positions) from chr${chr}"

# Remote seeks over S3 fail intermittently; retry with a growing backoff.
ok=0
for t in 1 2 3 4 5 6; do
  if bcftools query -R "$chunk" -f "$FMT" "$URL" > "$out" 2> "${out}.err"; then
    ok=1; break
  fi
  echo "[retry $t] $name"; sleep $(( t * 20 ))
done

if [[ "$ok" -eq 1 ]]; then
  touch "${out}.done"
  echo "[done] $out : $(wc -l < "$out") records"
else
  echo "[FAILED] $name" >&2; exit 1
fi
