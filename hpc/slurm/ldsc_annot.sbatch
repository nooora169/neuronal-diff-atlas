#!/bin/bash
#SBATCH --job-name=ldsc_annot
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
# Binary annotation and LD scores (genetics/ldsc/annot_l2.sh, chromosomes 1-22) for one gene list
# per array task (task i = line i of GENE_LISTS). Each line is the path of a gene list
# from genetics/ldsc/select_markers.py; the annotation is named after the file (bin3.txt -> bin3).
# Include the background list (markers.txt) as one of the lines.
# Output: $ANNOT_DIR/<name>_<chr>.{annot.gz,l2.ldscore.gz,l2.M,l2.M_5_50}
# Then: bash genetics/ldsc/make_ldcts.sh $ANNOT_DIR markers > <set>.ldcts
#
#   sbatch --account=... --partition=... --array=1-<n lists> \
#     --export=ALL,CONFIG=...,GENE_LISTS=...,ANNOT_DIR=... ldsc_annot.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${REPO:?}" "${LDSC_PY2_BIN:?}" "${LDSC_REPO:?}" "${GENE_COORD:?}" "${PLINK:?}" "${HM3:?}"
GENE_LISTS=${GENE_LISTS:-$WORK/lists/gene_lists.txt}
ANNOT_DIR=${ANNOT_DIR:-$WORK/ldsc/annots}
F=$(item "${SLURM_ARRAY_TASK_ID:?run as an array job}" "$GENE_LISTS")
[ -n "$F" ] || { echo "no line $SLURM_ARRAY_TASK_ID in $GENE_LISTS" >&2; exit 1; }
NAME=$(basename "$F" .txt)
[ -s "$ANNOT_DIR/${NAME}_22.l2.ldscore.gz" ] && { echo "$NAME: already done"; exit 0; }

site_setup
export PYTHONNOUSERSITE=1 PATH="$LDSC_PY2_BIN:$PATH"
export LDSC_REPO GENE_COORD PLINK HM3
echo "$NAME ($(date))"
bash "$REPO/genetics/ldsc/annot_l2.sh" "$F" "$NAME" "$ANNOT_DIR"     # skips chromosomes already done
echo "done $NAME ($(date))"
