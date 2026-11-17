#!/bin/bash
#SBATCH --job-name=ldsc_h2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
# LDSC --h2 for one munged trait per array task (task i = line i of TRAITS_LIST), with the
# same baseline model, weights and frequencies as the --h2-cts step. Used as a QC gate
# (h2 z, intercept) before the enrichment runs.
# Output: $WORK/ldsc/h2/<trait>.h2.log
#
#   sbatch --account=... --partition=... --array=1-<n traits> --export=ALL,CONFIG=... ldsc_h2.sbatch
set -euo pipefail
source "${CONFIG:?set CONFIG to the path of your config.sh}"
items() { grep -v -e '^[[:space:]]*#' -e '^[[:space:]]*$' "$1"; }
item() { items "$2" | sed -n "${1}p"; }

: "${WORK:?}" "${LDSC_REPO:?}" "${LDSC_PY2_BIN:?}" "${BASELINE:?}" "${WEIGHTS:?}" "${FRQ:?}"
TRAITS_LIST=${TRAITS_LIST:-$WORK/lists/traits.txt}
TRAIT=$(item "${SLURM_ARRAY_TASK_ID:?run as an array job}" "$TRAITS_LIST")
[ -n "$TRAIT" ] || { echo "no line $SLURM_ARRAY_TASK_ID in $TRAITS_LIST" >&2; exit 1; }
OUT=$WORK/ldsc/h2/$TRAIT.h2
[ -s "$OUT.log" ] && grep -q 'Total time elapsed' "$OUT.log" && { echo "$TRAIT: already done"; exit 0; }
mkdir -p "$(dirname "$OUT")"

site_setup
export PYTHONNOUSERSITE=1 PATH="$LDSC_PY2_BIN:$PATH"
python "$LDSC_REPO/ldsc.py" --h2 "$WORK/sumstats/$TRAIT.sumstats.gz" \
  --ref-ld-chr "$BASELINE" --w-ld-chr "$WEIGHTS" --overlap-annot --frqfile-chr "$FRQ" --out "$OUT"
