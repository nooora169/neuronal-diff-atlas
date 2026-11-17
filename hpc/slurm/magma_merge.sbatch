#!/bin/bash
#SBATCH --job-name=magma_merge
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
# Merge the 22 chromosome outputs of every trait into <trait>.genes.out, then build the
# scDRS gene sets (top 1,000 genes by MAGMA z, weight = z). Traits with missing
# chromosomes are listed and skipped; resubmit magma_bychr.sbatch for them (finished
# tasks exit at once) and run this again.
# Optional RARE_GS: a .gs file (genetics/magma/rare_variant_gene_sets.py) appended to the
# combined <prefix>_all.gs.
# Output: $WORK/magma/<trait>.genes.out, $WORK/gs/magma10kb.zscore.tsv,
#         $WORK/gs/magma10kb_top1000.gs (and magma10kb_all.gs with RARE_GS)
#
#   sbatch --account=... --partition=... --export=ALL,CONFIG=... magma_merge.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }

: "${WORK:?}" "${REPO:?}" "${PY:?}" "${SCDRS:?}" "${MAGMA:?}" "${GENE_LOC:?}" "${REF:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
M=$WORK/magma
export MAGMA GENE_LOC REF
bad=0
for t in $(items "$TRAITS_LIST"); do
  [ -s "$M/$t.genes.out" ] && { echo "$t: already merged"; continue; }
  if MERGE=1 bash "$REPO/genetics/magma/run_magma.sh" "$M/$t.pval.txt" "$M/$t"; then
    echo "$t: merged"
  else
    bad=$((bad + 1))
  fi
done
[ "$bad" -eq 0 ] || { echo "$bad trait(s) not merged; gene sets not built" >&2; exit 1; }

GENES_OUT=()
for t in $(items "$TRAITS_LIST"); do GENES_OUT+=("$M/$t.genes.out"); done
APPEND=(); [ -n "${RARE_GS:-}" ] && APPEND=(--append-gs "$RARE_GS")
mkdir -p "$WORK/gs"
"$PY" "$REPO/genetics/magma/build_gene_sets.py" --genes-out "${GENES_OUT[@]}" --gene-loc "$GENE_LOC" \
  --out-prefix "$WORK/gs/magma10kb" --n-max 1000 --scdrs-bin "$SCDRS" ${APPEND[@]+"${APPEND[@]}"}
