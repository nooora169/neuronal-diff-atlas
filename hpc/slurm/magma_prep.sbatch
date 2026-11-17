#!/bin/bash
#SBATCH --job-name=magma_prep
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
# Run once before magma_bychr.sbatch, so the per-chromosome tasks do not race to build
# shared files:
#   1. the SNP -> gene annotation (1000G EUR SNPs on NCBI37.3 genes, +-10 kb)
#   2. the MAGMA --pval input (SNP P N) of every trait in TRAITS_LIST, from its munged
#      sumstats ($WORK/sumstats/<trait>.sumstats.gz)
# Output: $WORK/magma/annot/*.genes.annot, $WORK/magma/<trait>.pval.txt
#
#   sbatch --account=... --partition=... --export=ALL,CONFIG=... magma_prep.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }

: "${WORK:?}" "${REPO:?}" "${PY:?}" "${MAGMA:?}" "${GENE_LOC:?}" "${REF:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
M=$WORK/magma
ANNOT_PREFIX=${ANNOT_PREFIX:-$M/annot/$(basename "$REF")_$(basename "$GENE_LOC" .gene.loc)_w10_10}
mkdir -p "$M/annot"

if [ -s "$ANNOT_PREFIX.genes.annot" ]; then
  echo "annotation exists: $ANNOT_PREFIX.genes.annot"
else
  "$MAGMA" --annotate window=10,10 --snp-loc "$REF.bim" --gene-loc "$GENE_LOC" --out "$ANNOT_PREFIX"
fi

for t in $(items "$TRAITS_LIST"); do
  if [ -s "$M/$t.genes.out" ] || [ -s "$M/$t.pval.txt" ]; then echo "$t: input exists or already merged"; continue; fi
  "$PY" "$REPO/genetics/magma/prepare_pval_input.py" --sumstats "$WORK/sumstats/$t.sumstats.gz" --format ldsc \
    --out "$M/$t.pval.txt"
done
