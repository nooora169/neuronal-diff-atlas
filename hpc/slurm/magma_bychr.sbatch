#!/bin/bash
#SBATCH --job-name=magma_chr
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
# MAGMA gene analysis (SNP-wise mean, per-SNP N) for one trait and one chromosome per
# array task: task i -> trait (i-1)/22 + 1 of TRAITS_LIST, chromosome (i-1)%22 + 1.
# Submit with --array=1-<22 x n traits>. Needs magma_prep.sbatch first.
# One job per trait was too slow for the largest GWAS (height did not finish in 2 h),
# so every trait runs by chromosome; magma_merge.sbatch combines the 22 parts.
# Output: $WORK/magma/<trait>.batch<chr>_chr.genes.out
#
#   sbatch --account=... --partition=... --array=1-<22*n> --export=ALL,CONFIG=... magma_bychr.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${REPO:?}" "${MAGMA:?}" "${GENE_LOC:?}" "${REF:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
M=$WORK/magma
export MAGMA GENE_LOC REF
export ANNOT_PREFIX=${ANNOT_PREFIX:-$M/annot/$(basename "$REF")_$(basename "$GENE_LOC" .gene.loc)_w10_10}
i=$(( ${SLURM_ARRAY_TASK_ID:?run as an array job} - 1 ))
TRAIT=$(item $(( i / 22 + 1 )) "$TRAITS_LIST")
export CHR=$(( i % 22 + 1 ))
[ -n "$TRAIT" ] || { echo "task $SLURM_ARRAY_TASK_ID: no trait" >&2; exit 1; }
OUT=$M/$TRAIT
if [ -s "$OUT.genes.out" ] || [ -s "$OUT.batch${CHR}_chr.genes.out" ]; then echo "$TRAIT chr $CHR: already done"; exit 0; fi
[ -s "$ANNOT_PREFIX.genes.annot" ] || { echo "no annotation $ANNOT_PREFIX.genes.annot: run magma_prep.sbatch" >&2; exit 1; }
[ -s "$OUT.pval.txt" ] || { echo "no input $OUT.pval.txt: run magma_prep.sbatch" >&2; exit 1; }
echo "$TRAIT chr $CHR ($(date))"
bash "$REPO/genetics/magma/run_magma.sh" "$OUT.pval.txt" "$OUT"
echo "done $TRAIT chr $CHR ($(date))"
